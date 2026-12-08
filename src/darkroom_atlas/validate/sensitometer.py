"""Virtual sensitometer (spec D1 section 6.1, 6.2).

:func:`sensitometric_strip` exposes a step wedge (log H equally spaced by 0.15, plus a
zero-exposure patch) to the sensitometric illuminant for ``Condition.exposure_time_s``, one
depth column per step (:func:`~darkroom_atlas.optics.expose.uniform_exposure`, halation as
its untruncated fraction ``f_H``), develops all columns in one tank-coupled run
(:func:`~darkroom_atlas.develop.step.develop_strip`, 1 cm2 of film per step), takes a
snapshot at every development time, applies the registered stop, fix and wash steps of the
``bw-mechanistic`` model to each snapshot and reads the mean diffuse visual and Type 2
densities (no grain, ``aperture_um = None``).

:class:`StripResult` holds the densities read off one step wedge at a series of development
times: ``log_h`` (J,) in log10(lux*s), ``times_s`` (T,), visual and Type 2 densities (T, J),
and the densities of the unexposed patch (T,). All arrays are float64 and read-only.
Densities may be non-finite (a failed strip); the metrics then return NaN with a reason
(spec 8.2) instead of raising.

Choices the spec leaves open: the post-development steps are those of every Kodak process
file (:data:`POST_STEPS`, ``data/processes/kodak/README.md``), because CI(t) conditions have
no process file; the illuminant ``A`` (spec 6.1, T-Max MTF) is used without the lens factor;
:func:`exposure_for_net_density` reads the net density at the last development time of the
condition; its four secant iterations (spec 6.6 step 1, 7.4) start from the strip's PCHIP
crossing and take their first step with the strip's slope there.
"""

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

from darkroom_atlas._frozen import readonly_array
from darkroom_atlas.data.models import Material, ProcessStep, StepKind, Tank
from darkroom_atlas.develop import step as dstep
from darkroom_atlas.develop.ensemble import Lateral, Members, TankSpec, run_ensemble
from darkroom_atlas.develop.grid import PROFILE_LEVELS
from darkroom_atlas.develop.post import fix_bw, stop_bw, wash_bw
from darkroom_atlas.emulsion.classes import size_classes
from darkroom_atlas.models.bw import PROFILE_CLASSES, check_material
from darkroom_atlas.optics.expose import uniform_exposure
from darkroom_atlas.optics.kubelka import DepthResponse, depth_response
from darkroom_atlas.optics.stack import OpticalStack, optical_stack
from darkroom_atlas.pipeline import RunContext, StepContext
from darkroom_atlas.readout.densitometer import density_frame
from darkroom_atlas.readout.products import type2_product, visual_product
from darkroom_atlas.spectral import SpectralGrid, cmf_xyz, illuminant
from darkroom_atlas.state import EmulsionState, FrameGeometry
from darkroom_atlas.units import K_M, photon_energy_j
from darkroom_atlas.validate.conditions import Condition

__all__ = [
    "POST_STEPS",
    "SECANT_ITERATIONS",
    "STEP_AREA_CM2",
    "WEDGE_STEP",
    "StripResult",
    "exposure_for_net_density",
    "lens_transmittance",
    "photons_per_lux_s",
    "sensitometric_batch",
    "sensitometric_spectrum",
    "sensitometric_strip",
    "solve_net_density",
    "wedge_log_h",
]

WEDGE_STEP = 0.15
"""log H spacing of the step wedge (spec 6.1, CAL 1.6)."""
WEDGE_MARGIN = 0.30  # spec 6.1: the wedge spans the reference curve +- 0.30 log H
WEDGE_DEFAULT = (-4.0, 1.0)  # spec 6.1: log H range without a reference curve
WEDGE_LONG = (-4.0, 3.0)  # only where the default wedge does not reach a density (6.6)
STEP_AREA_CM2 = 1.0
"""Film area of one wedge step, cm2 (spec 6.1, assumed)."""
SECANT_ITERATIONS = 4
"""Fixed secant iterations of the exposure solve, no tolerance stop (spec 6.6 step 1, 7.4)."""

POST_STEPS: tuple[tuple[StepKind, str, float], ...] = (
    (StepKind.STOP, "stop-acetic", 30.0),
    (StepKind.FIX, "fixer-thiosulfate", 300.0),
    (StepKind.WASH, "water", 600.0),
)
"""Stop, fix and wash after development: kind, bath, time (s). The values of every Kodak
process file (spec 5.8 example, ``assumed``; ``data/processes/kodak/README.md``)."""

# ISO 7589:1984 Table 1 anchors of the camera-lens transmittance (spec 6.1, CAL 1.5;
# ``assumed``, an approximation of the full ISO table): nm -> tau_lens. 460-640 nm is flat.
_TAU_LENS_ANCHORS = (
    (350.0, 0.00),
    (380.0, 0.42),
    (400.0, 0.74),
    (440.0, 0.94),
    (460.0, 0.97),
    (640.0, 0.97),
    (690.0, 0.94),
)
_UM2_PER_M2 = 1e12  # J/um^2 -> J/m^2 (spec 6.1: k_j = 1e-12 H_j / 683)

Develop = Callable[[np.ndarray, np.ndarray, "Lateral | None", float], np.ndarray]
"""``develop(e_V, e_S, lateral, film_area_cm2) -> visual density (M,)`` at the last time."""


@dataclass(frozen=True, eq=False)
class StripResult:
    """Densities of a sensitometric strip over a development series (spec D1 6.1)."""

    condition: Condition
    log_h: np.ndarray
    times_s: np.ndarray
    visual: np.ndarray
    type2: np.ndarray
    base_fog_visual: np.ndarray
    base_fog_type2: np.ndarray

    def __post_init__(self) -> None:
        for name in ("log_h", "times_s", "visual", "type2", "base_fog_visual", "base_fog_type2"):
            object.__setattr__(self, name, readonly_array(getattr(self, name), np.float64))
        if self.log_h.ndim != 1 or self.log_h.size < 2:
            raise ValueError(
                f"StripResult.log_h must be 1-D with >= 2 steps, got {self.log_h.shape}"
            )
        if not (np.all(np.isfinite(self.log_h)) and np.all(np.diff(self.log_h) > 0.0)):
            raise ValueError("StripResult.log_h must be finite and strictly increasing")
        if self.times_s.ndim != 1 or self.times_s.size < 1:
            raise ValueError(
                f"StripResult.times_s must be 1-D, non-empty, got {self.times_s.shape}"
            )
        if not (np.all(np.isfinite(self.times_s)) and np.all(np.diff(self.times_s) > 0.0)):
            raise ValueError("StripResult.times_s must be finite and strictly increasing")
        n_t, n_j = self.times_s.size, self.log_h.size
        for name in ("visual", "type2"):
            if getattr(self, name).shape != (n_t, n_j):
                raise ValueError(
                    f"StripResult.{name} must have shape {(n_t, n_j)}, "
                    f"got {getattr(self, name).shape}"
                )
        for name in ("base_fog_visual", "base_fog_type2"):
            if getattr(self, name).shape != (n_t,):
                raise ValueError(
                    f"StripResult.{name} must have shape {(n_t,)}, got {getattr(self, name).shape}"
                )


# ---------------------------------------------------------------------------------------
# Wedge and illuminant
# ---------------------------------------------------------------------------------------


def wedge_log_h(x_ref: np.ndarray | None = None) -> np.ndarray:
    """Step wedge of spec 6.1: log H from ``min(x_ref) - 0.30`` in steps of 0.15 until it
    covers ``max(x_ref) + 0.30``; without ``x_ref`` the range is [-4.0, +1.0] (35 steps)."""
    if x_ref is None:
        lo, hi = WEDGE_DEFAULT
    else:
        x = np.asarray(x_ref, dtype=np.float64)
        if x.ndim != 1 or x.size < 1 or not np.all(np.isfinite(x)):
            raise ValueError("x_ref must be a finite, non-empty 1-D array")
        lo, hi = float(x.min()) - WEDGE_MARGIN, float(x.max()) + WEDGE_MARGIN
    n = math.ceil((hi - lo) / WEDGE_STEP - 1e-9) + 1
    return readonly_array(lo + WEDGE_STEP * np.arange(n), np.float64)


def lens_transmittance(wavelengths_nm: np.ndarray) -> np.ndarray:
    """``tau_lens``: monotone PCHIP through the ISO 7589 anchors of spec 6.1, 0 below 350 nm
    and 0.94 above 690 nm."""
    wl = np.asarray(wavelengths_nm, dtype=np.float64)
    x, y = (np.array(v) for v in zip(*_TAU_LENS_ANCHORS, strict=True))
    out = PchipInterpolator(x, y, extrapolate=False)(np.clip(wl, x[0], x[-1]))
    return np.where(wl < x[0], 0.0, out)


def sensitometric_spectrum(name: str, grid: SpectralGrid) -> np.ndarray:
    """Relative band energy ``S_b`` of the sensitometric light, ``sum S ybar = 1`` (spec 6.1).

    ``iso_daylight``: CIE D55 times ``tau_lens``; ``A``: CIE illuminant A.
    """
    if name == "iso_daylight":
        s = illuminant("D55", grid) * lens_transmittance(grid.wavelengths)
    elif name == "A":
        s = illuminant("A", grid)
    else:
        raise ValueError(f"illuminant must be 'iso_daylight' or 'A', got {name!r}")
    return s / float(np.sum(s * cmf_xyz(grid)[:, 1]))


def photons_per_lux_s(name: str, grid: SpectralGrid) -> np.ndarray:
    """``N_b`` (photons um^-2 per band) of 1 lux*s: ``1e-12 / 683 * S_b / E_b`` (spec 6.1)."""
    return (
        sensitometric_spectrum(name, grid) / (_UM2_PER_M2 * K_M) / photon_energy_j(grid.wavelengths)
    )


# ---------------------------------------------------------------------------------------
# Columns: exposure, development, stop-fix-wash, readout
# ---------------------------------------------------------------------------------------


@dataclass(frozen=True, eq=False)
class _Film:
    material: Material
    film_format: str
    stack: OpticalStack
    response: DepthResponse


def _check(condition: Condition, ctx: RunContext) -> None:
    if not isinstance(condition, Condition):
        raise TypeError(f"condition must be a Condition, got {type(condition).__name__}")
    if not isinstance(ctx, RunContext):
        raise TypeError(f"ctx must be a RunContext, got {type(ctx).__name__}")


def _film(condition: Condition, ctx: RunContext) -> _Film:
    material = ctx.library.material(condition.material_id)
    check_material(material, ctx)
    if condition.film_format not in material.formats:
        raise ValueError(
            f"material {material.id!r} has no film format {condition.film_format!r}; "
            f"available: {', '.join(material.formats)}"
        )
    (layer,) = material.emulsion_layers
    classes = size_classes(layer, PROFILE_CLASSES[ctx.profile])
    stack = optical_stack(material, condition.film_format, classes, ctx.grid)
    return _Film(material, condition.film_format, stack, depth_response(stack, _n_z(ctx)))


def _n_z(ctx: RunContext) -> int:
    return PROFILE_LEVELS[ctx.profile][0]


def _develop_step(condition: Condition, time_s: float, film_area_cm2: float) -> ProcessStep:
    tank = Tank(
        volume_ml=condition.tank.volume_ml,
        film_area_cm2=film_area_cm2,
        image_area_fraction={"value": 1.0, "unit": "1", "source": "assumed"},
    )
    return ProcessStep(
        kind=StepKind.DEVELOP,
        bath=condition.developer,
        dilution=condition.dilution,
        time=float(time_s),
        temperature={"value": float(condition.temperature_c), "unit": "C", "source": "assumed"},
        agitation=condition.agitation,
        tank=tank,
    )


def _state(film: _Film, res, ctx: RunContext) -> EmulsionState:
    m = res.silver.shape[0]
    one = np.ones((1, 1))
    one.flags.writeable = False
    fields = {
        "emulsion/silver": res.silver[None],
        "emulsion/initiated": res.initiated[None],
        "emulsion/silver_m2": res.silver_m2[None],
        "emulsion/silver_physical": res.silver_physical[None],
        "emulsion/halide": res.halide[None],
        "emulsion/growth_rate": res.growth_rate[None],
        "emulsion/residual_dye": np.broadcast_to(one, (1, m)),
    }
    return EmulsionState(
        film.material,
        FrameGeometry((1, m), 1e4),  # 1 cm pixels: one wedge step each (spec 6.1)
        ctx.grid,
        ctx.seed,
        fields=fields,
        meta={"exposure": {"film_format": film.film_format, "profile": ctx.profile}},
    )


def _post(state: EmulsionState, ctx: RunContext) -> EmulsionState:
    """The registered stop, fix and wash steps of the bw-mechanistic model (spec 2.6)."""
    handlers = {StepKind.STOP: stop_bw, StepKind.FIX: fix_bw, StepKind.WASH: wash_bw}
    for i, (kind, bath, time_s) in enumerate(POST_STEPS, start=1):
        step = ProcessStep(kind=kind, bath=bath, time=time_s)
        state = handlers[kind](state, step, StepContext(ctx, i, ctx.library.bath(bath)))
    return state


def _developed(
    film: _Film,
    condition: Condition,
    ctx: RunContext,
    ev: np.ndarray,
    es: np.ndarray,
    times_s: Sequence[float],
    *,
    lateral: Lateral | None = None,
    film_area_cm2: float | None = None,
) -> list[EmulsionState]:
    """Develop columns ``(e_V, e_S)`` ``(M, n_z)`` and stop-fix-wash a snapshot per time.

    Without ``lateral``: :func:`develop_strip` with ``film_area_cm2`` (default 1 cm2 per
    column). With it: the same conditions through ``run_ensemble`` with that coupling and
    equal cell weights (MTF strips and pairs, spec 6.7).
    """
    m = ev.shape[0]
    area = STEP_AREA_CM2 * m if film_area_cm2 is None else float(film_area_cm2)
    times = tuple(float(t) for t in times_s)
    step = _develop_step(condition, times[-1], area)
    exposure_time_s = condition.exposure_time_s
    if lateral is None:
        res = dstep.develop_strip(
            film.material, film.film_format, (ev, es), exposure_time_s, step, ctx, record_s=times
        )
    else:
        bath = ctx.library.bath(condition.developer)
        cond = dstep._conditions(
            film.material,
            film.film_format,
            exposure_time_s,
            ctx.profile,
            step,
            bath,
            ctx.library,
            times,
        )
        res = run_ensemble(
            cond.film,
            cond.solution,
            cond.kin,
            cond.schedule,
            Members(ev, es, "columns"),
            n_cells=m,
            cell_weights=np.full(m, 1.0 / m),
            lateral=lateral,
            tank=TankSpec(cond.tank.volume_l, area * 1e8),
            method=cond.method,  # type: ignore[arg-type]
        )
    out = []
    for t in times:
        snap = res.snapshots.get(t, res if t == times[-1] else None)
        if snap is None:
            raise RuntimeError(f"no development snapshot at {t} s")
        out.append(_post(_state(film, snap, ctx), ctx))
    return out


def _read(state: EmulsionState) -> tuple[np.ndarray, np.ndarray]:
    visual, _ = density_frame(state, visual_product(state.grid))
    type2, _ = density_frame(state, type2_product(state.grid))
    return visual[0], type2[0]


def _column_exposures(
    film: _Film, unit_photons: np.ndarray, log_scale: np.ndarray, *, zero: bool
) -> tuple[np.ndarray, np.ndarray]:
    """Descriptors of columns exposed to ``10^log_scale * unit_photons`` (+ a zero column)."""
    photons = (10.0 ** np.asarray(log_scale, dtype=np.float64))[:, None] * unit_photons[None, :]
    if zero:
        photons = np.concatenate([photons, np.zeros((1, photons.shape[1]))])
    return uniform_exposure(photons, film.stack, film.response)


def _default_develop(film: _Film, condition: Condition, ctx: RunContext) -> Develop:
    def develop(ev, es, lateral, film_area_cm2):
        (state,) = _developed(
            film,
            condition,
            ctx,
            ev,
            es,
            (condition.times_s[-1],),
            lateral=lateral,
            film_area_cm2=film_area_cm2,
        )
        return _read(state)[0]

    return develop


# ---------------------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------------------


def sensitometric_strip(
    condition: Condition, ctx: RunContext, *, log_h: np.ndarray | None = None
) -> StripResult:
    """Expose, develop and read a step wedge at every ``condition.times_s`` (spec 6.1).

    ``log_h`` (log10 lux*s, strictly increasing, >= 2 steps) defaults to
    :func:`wedge_log_h` without a reference curve. Deterministic for a given ``ctx``.
    """
    _check(condition, ctx)
    x = wedge_log_h() if log_h is None else np.asarray(log_h, dtype=np.float64)
    if x.ndim != 1 or x.size < 2 or not np.all(np.isfinite(x)) or np.any(np.diff(x) <= 0.0):
        raise ValueError("log_h must be finite, strictly increasing, 1-D with >= 2 steps")
    film = _film(condition, ctx)
    unit = photons_per_lux_s(condition.illuminant, ctx.grid)
    ev, es = _column_exposures(film, unit, x, zero=True)
    states = _developed(film, condition, ctx, ev, es, condition.times_s)
    vis, t2 = (np.array(a) for a in zip(*(_read(s) for s in states), strict=True))
    return StripResult(
        condition=condition,
        log_h=x,
        times_s=np.array(condition.times_s),
        visual=vis[:, :-1],
        type2=t2[:, :-1],
        base_fog_visual=vis[:, -1],
        base_fog_type2=t2[:, -1],
    )


def sensitometric_batch(conditions: Sequence[Condition], ctx: RunContext) -> list[StripResult]:
    """:func:`sensitometric_strip` of each condition with the default wedge, in order."""
    return [sensitometric_strip(c, ctx) for c in conditions]


def _crossing(x: np.ndarray, net: np.ndarray, target: float) -> tuple[float, float]:
    """First crossing of ``net(x) = target`` on the PCHIP strip and the slope there."""
    if not np.all(np.isfinite(net)):
        return math.nan, math.nan
    curve = PchipInterpolator(x, net - target)
    above = np.flatnonzero(curve(x) >= 0.0)
    if above.size == 0 or above[0] == 0:
        return math.nan, math.nan
    j = int(above[0])
    root = brentq(curve, x[j - 1], x[j], xtol=1e-13)
    return float(root), float(curve.derivative()(root))


def _solve_log_scale(
    develop: Develop,
    film: _Film,
    unit_photons: np.ndarray,
    wedge: np.ndarray,
    targets: Sequence[float],
) -> np.ndarray:
    """log10 of the exposure scale giving each net visual density in ``targets``.

    ``unit_photons`` is one light ``(B,)`` (result ``(C,)``) or ``U`` lights ``(U, B)``
    (result ``(U, C)``). A strip over ``wedge`` (plus a zero patch) gives the PCHIP crossing
    and its slope; then exactly :data:`SECANT_ITERATIONS` secant updates on one column plus
    a zero patch (spec 6.6 step 1, 7.4). Each light and each target is solved in its own
    development runs (1 cm2 per column), so a result does not depend on the other lights or
    targets requested. NaN where the strip does not bracket a target.
    """
    tg = np.asarray(targets, dtype=np.float64)
    units = np.asarray(unit_photons, dtype=np.float64)
    if units.ndim == 2:
        return np.array([_solve_log_scale(develop, film, u, wedge, tg) for u in units])
    ev, es = _exposures(film, (10.0**wedge)[:, None] * units[None, :])
    d = develop(ev, es, None, STEP_AREA_CM2 * ev.shape[0])
    net = d[:-1] - d[-1]
    out = np.full(tg.shape, math.nan)
    for i, t in enumerate(tg):
        x, slope = _crossing(wedge, net, float(t))
        if not (math.isfinite(x) and math.isfinite(slope) and slope > 0.0):
            continue
        x_prev = f_prev = math.nan
        for k in range(SECANT_ITERATIONS):
            ev, es = _exposures(film, 10.0**x * units[None, :])
            d = develop(ev, es, None, 2.0 * STEP_AREA_CM2)
            f = float(d[0] - d[1]) - float(t)
            if k == 0:
                step = f / slope
            else:
                df = f - f_prev
                step = f * (x - x_prev) / df if math.isfinite(df) and df != 0.0 else 0.0
            step = step if math.isfinite(step) else 0.0
            x_prev, f_prev = x, f
            x = x - step
        out[i] = x
    return out


def solve_net_density(
    develop: Develop, film: _Film, unit_photons: np.ndarray, targets: Sequence[float]
) -> np.ndarray:
    """log10 of the exposure scale of one light ``(B,)`` giving each net visual density.

    :func:`_solve_log_scale` on the default wedge of spec 6.1. A target that this wedge does
    not bracket (a slow film reaches net density 2.0 only above its top, log H +1.1) is solved
    once more on the wedge of :data:`WEDGE_LONG`; a target the default wedge brackets is not
    affected by that. NaN where neither wedge brackets the target.
    """
    tg = np.asarray(targets, dtype=np.float64)
    x = _solve_log_scale(develop, film, unit_photons, wedge_log_h(), tg)
    missing = ~np.isfinite(x)
    if np.any(missing):
        long = wedge_log_h(np.array(WEDGE_LONG) + [WEDGE_MARGIN, -WEDGE_MARGIN])
        x[missing] = _solve_log_scale(develop, film, unit_photons, long, tg[missing])
    return x


def _exposures(film: _Film, photons: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Descriptors of columns exposed to ``photons`` ``(M, B)`` plus a zero column."""
    photons = np.concatenate([photons, np.zeros((1, photons.shape[1]))])
    return uniform_exposure(photons, film.stack, film.response)


def exposure_for_net_density(condition: Condition, net_density: float, ctx: RunContext) -> float:
    """Exposure (lux*s) giving ``net_density`` above the zero patch at the last development
    time (spec 6.6 step 1, 6.7 step 2): strip interpolation then 4 fixed secant iterations.

    NaN when ``net_density`` is not reached (:func:`solve_net_density`).
    """
    _check(condition, ctx)
    if isinstance(net_density, bool) or not math.isfinite(float(net_density)):
        raise ValueError(f"net_density must be a finite number, got {net_density!r}")
    if not float(net_density) > 0.0:
        raise ValueError(f"net_density must be positive, got {net_density!r}")
    film = _film(condition, ctx)
    unit = photons_per_lux_s(condition.illuminant, ctx.grid)
    develop = _default_develop(film, condition, ctx)
    (x,) = solve_net_density(develop, film, unit, (float(net_density),))
    return float(10.0**x) if math.isfinite(x) else math.nan
