"""Sensitometric metrics (spec D1 sections 6.3-6.10).

The pure curve metrics (6.3-6.5, 6.10) work on characteristic curves; the simulation metrics
(:func:`rms_granularity` 6.6, :func:`mtf_effective_exposure` 6.7, :func:`reciprocity` 6.8,
:func:`spectral_sensitivity` 6.9) expose and develop through the virtual sensitometer.

Curves are ``density(log_h)`` with ``log_h`` in log10(lux*s), strictly increasing; every
metric interpolates them with one monotone PCHIP (spec 6.3 step 1).

Undefined values (spec 6.3 step 5, 6.5, 8.2). Malformed input (shapes, unsorted or
non-finite ``log_h``) raises ``ValueError``. A metric that cannot be computed from
well-formed input (curve too short or too flat, no bracket, non-finite densities from a
failed strip, a non-finite ``d_min``) returns NaN and never raises, so callers can count it
as a failed metric. The ``*_detail`` variants return the same value with the reason as a
:class:`MetricValue`; :func:`iso_speed` carries it in :attr:`SpeedResult.reason`.

Base plus fog (spec 6.3 step 2, 6.5): every comparison with a Kodak characteristic curve uses
the same operator on both sides, ``D_min* = D_ref(x_left)`` with ``x_left`` the reference
curve's leftmost log H (:func:`d_min_star`). Comparisons with Kodak CI(t) curves and time
tables, and prediction-only conditions, use the unexposed patch of the strip.
"""

import dataclasses
import math
import warnings
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Literal

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

from darkroom_atlas._frozen import readonly_array
from darkroom_atlas.develop.ensemble import Lateral
from darkroom_atlas.grain.statistical import grain_meta, grain_statistics
from darkroom_atlas.optics.expose import depth_weights
from darkroom_atlas.optics.halation import halation_fraction, halation_otf
from darkroom_atlas.optics.psf import scatter_otf
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.readout.densitometer import density_frame
from darkroom_atlas.readout.products import visual_product
from darkroom_atlas.state import EmulsionState, FrameGeometry
from darkroom_atlas.units import photon_energy_j
from darkroom_atlas.validate import sensitometer as _sen
from darkroom_atlas.validate.conditions import Condition
from darkroom_atlas.validate.sensitometer import StripResult

__all__ = [
    "GranularityResult",
    "MetricValue",
    "ReciprocityResult",
    "SpeedResult",
    "average_gradient",
    "average_gradient_detail",
    "chord_contrast_index",
    "chord_contrast_index_detail",
    "ci_at_times",
    "contrast_index",
    "contrast_index_detail",
    "d_min_star",
    "energy_exposure_erg_cm2",
    "iso_bin",
    "iso_speed",
    "mtf_effective_exposure",
    "reciprocity",
    "rms_granularity",
    "spectral_sensitivity",
    "speed_point",
    "time_to_ci",
    "time_to_ci_detail",
]

# ISO 6:1993 5.6 (spec 6.3): the speed point lies 0.10 above base plus fog, the gradient is
# taken over 1.30 log H from it, and development is chosen so that the density rise is 0.80.
ISO_SPEED_POINT_RISE = 0.10
ISO_LOG_H_RANGE = 1.30
ISO_DELTA_D = 0.80
# Kodak H-740 contrast index (spec 6.5): the marks lie 0.2 and 2.2 from the centre.
CI_INNER = 0.2
CI_OUTER = 2.2
# Spec 6.5: the centre is searched on [x_lo - 1, x_hi]; crossings are bracketed on a
# Delta x = 0.002 sampling of the PCHIP curve and refined with brentq.
CI_CENTRE_MARGIN = 1.0
CI_SAMPLE_DX = 0.002
# Step of the scan that brackets the collinear centre before brentq (implementation choice).
_CENTRE_SCAN_DX = 0.01
# Chord cross-check (spec 6.5, CAL 1.3.2): 0.10 above D_min, then 2.0 log H further on.
CHORD_RISE = 0.10
CHORD_LENGTH = 2.0
_XTOL = 1e-13
# Spec 6.9 step 3: E_b [erg/cm2] = N_b [photons/um2] * (h c / lambda_b) [J] * 1e7 * 1e8.
_ERG_PER_J = 1e7  # spec 6.9 step 3
_UM2_PER_CM2 = 1e8  # spec 6.9 step 3

# ISO 6:1993 Table 1 (spec 6.3 step 6): bins 0.10 wide in log H_m, the ISO 400 bin is
# -2.75 ... -2.66 (two-decimal values); one bin per third of a stop.
_ISO_SERIES = (
    0.8, 1, 1.2, 1.6, 2, 2.5, 3, 4, 5, 6, 8, 10, 12, 16, 20, 25, 32, 40, 50, 64, 80, 100, 125,
    160, 200, 250, 320, 400, 500, 640, 800, 1000, 1250, 1600, 2000, 2500, 3200, 4000, 5000,
    6400, 8000, 10000,
)  # fmt: skip
_ISO_400_INDEX = _ISO_SERIES.index(400)
_ISO_400_LOW_CENTI = -275  # lower end of the ISO 400 bin, in hundredths of log H_m


@dataclass(frozen=True)
class MetricValue:
    """A metric value and, when it is NaN, the reason (spec 6.5, 8.2)."""

    value: float
    reason: str = ""


@dataclass(frozen=True)
class SpeedResult:
    """ISO 6 speed of a development series (spec 6.3).

    ``log_h_m`` (log10 lux*s) and ``delta_d`` are interpolated to the development time at
    which the density rise over 1.30 log H is 0.80, so ``delta_d`` is 0.80 when defined.
    ``speed = 0.80 / H_m``, ``speed_degrees = 1 + 10 log10(0.80 / H_m)``; ``iso_bin`` is the
    ISO 6 Table 1 arithmetic speed (``"400"``) or ``None``. All NaN with ``reason`` set when
    the speed cannot be determined.
    """

    log_h_m: float
    delta_d: float
    speed: float
    speed_degrees: float
    iso_bin: str | None
    reason: str = ""


def _nodes(log_h: np.ndarray, density: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Check a curve's shape and abscissa; raise ``ValueError`` on malformed input."""
    x = np.asarray(log_h, dtype=np.float64)
    y = np.asarray(density, dtype=np.float64)
    if x.ndim != 1 or y.ndim != 1 or x.shape != y.shape:
        raise ValueError(
            f"log_h and density must be 1-D of the same length, got {x.shape} and {y.shape}"
        )
    if x.size < 2:
        raise ValueError(f"a curve needs at least 2 points, got {x.size}")
    if not np.all(np.isfinite(x)):
        raise ValueError("log_h must be finite")
    if not np.all(np.diff(x) > 0.0):
        raise ValueError("log_h must be strictly increasing")
    return x, y


def _curve(log_h: np.ndarray, density: np.ndarray) -> tuple[PchipInterpolator | None, str]:
    """Monotone PCHIP of a curve, or ``(None, reason)`` when its densities are not finite."""
    x, y = _nodes(log_h, density)
    bad = int(np.count_nonzero(~np.isfinite(y)))
    if bad:
        return None, f"the density has {bad} non-finite value(s)"
    return PchipInterpolator(x, y, extrapolate=False), ""


def _level_reason(value: float, what: str) -> str:
    return "" if math.isfinite(value) else f"{what} is not finite ({value})"


def _first_rise(g: Callable[[np.ndarray], np.ndarray], xs: np.ndarray) -> float | None:
    """First x in [xs[0], xs[-1]] where g passes from below 0 to at least 0, else None.

    ``xs`` are increasing sample points; the bracket is refined with brentq. ``None`` also when
    g is already >= 0 at the first sample (the crossing is not inside the range).
    """
    values = g(xs)
    if not values[0] < 0.0:
        return None
    hits = np.flatnonzero((values[:-1] < 0.0) & (values[1:] >= 0.0))
    if hits.size == 0:
        return None
    i = int(hits[0])
    if values[i + 1] == 0.0:
        return float(xs[i + 1])
    return float(brentq(lambda t: float(g(np.array([t]))[0]), xs[i], xs[i + 1], xtol=_XTOL))


def _level_crossing(curve: PchipInterpolator, level: float) -> float | None:
    """First log H where the curve reaches ``level`` from below (PCHIP is monotone per
    interval, so the nodes bracket every crossing)."""
    return _first_rise(lambda x: curve(x) - level, curve.x)


def d_min_star(
    log_h_ref: np.ndarray,
    density_ref: np.ndarray,
    log_h_sim: np.ndarray,
    density_sim: np.ndarray,
) -> tuple[float, float]:
    """``(reference, simulated)`` D_min*, both read at ``x_left = log_h_ref[0]`` (spec 6.3).

    The reference side is ``density_ref[0]``; the simulated side is the PCHIP of the simulated
    curve at the same ``x_left``. The simulated value is NaN when ``x_left`` lies outside the
    simulated log H range or the simulated densities are not finite. The reference curve must
    be finite.
    """
    x_ref, y_ref = _nodes(log_h_ref, density_ref)
    if not np.all(np.isfinite(y_ref)):
        raise ValueError("density_ref must be finite")
    x_left = float(x_ref[0])
    curve, _ = _curve(log_h_sim, density_sim)
    sim = math.nan if curve is None else float(curve(x_left))
    return float(y_ref[0]), sim


def _speed_point_detail(
    log_h: np.ndarray, density: np.ndarray, base_fog: float
) -> tuple[float, float, str]:
    curve, reason = _curve(log_h, density)
    base_fog = float(base_fog)
    reason = reason or _level_reason(base_fog, "base_fog")
    if curve is None or reason:
        return math.nan, math.nan, reason
    target = base_fog + ISO_SPEED_POINT_RISE
    x_m = _level_crossing(curve, target)
    if x_m is None:
        return math.nan, math.nan, f"the curve does not rise through base_fog + 0.10 = {target:.3f}"
    x_far = x_m + ISO_LOG_H_RANGE
    if x_far > curve.x[-1]:
        return x_m, math.nan, "the curve ends before log H_m + 1.30"
    return x_m, float(curve(x_far)) - target, ""


def speed_point(log_h: np.ndarray, density: np.ndarray, base_fog: float) -> tuple[float, float]:
    """``(log H_m, delta_d)`` of one curve (spec 6.3 steps 3-4); NaN where undefined.

    ``log H_m`` is where the density first reaches ``base_fog + 0.10``; ``delta_d`` is
    ``D(log H_m + 1.30) - D(log H_m)``, NaN when the curve ends before ``log H_m + 1.30``.
    """
    x_m, delta_d, _ = _speed_point_detail(log_h, density, base_fog)
    return x_m, delta_d


def average_gradient_detail(log_h: np.ndarray, density: np.ndarray, base_fog: float) -> MetricValue:
    """:func:`average_gradient` with the reason when it is NaN."""
    _, delta_d, reason = _speed_point_detail(log_h, density, base_fog)
    return MetricValue(delta_d / ISO_LOG_H_RANGE, reason)


def average_gradient(log_h: np.ndarray, density: np.ndarray, base_fog: float) -> float:
    """ISO average gradient ``G_ISO = delta_d / 1.30`` (spec 6.4); NaN when undefined."""
    return average_gradient_detail(log_h, density, base_fog).value


def iso_bin(log_h_m: float) -> str | None:
    """ISO 6 Table 1 arithmetic speed for ``log_h_m``, or ``None`` outside the table."""
    if not math.isfinite(log_h_m):
        return None
    centi = round(round(log_h_m, 2) * 100.0)
    steps = (centi - _ISO_400_LOW_CENTI) // 10  # positive: more exposure, slower
    index = _ISO_400_INDEX - steps
    if not 0 <= index < len(_ISO_SERIES):
        return None
    return f"{_ISO_SERIES[index]:g}"


def _nan_speed(reason: str) -> SpeedResult:
    return SpeedResult(math.nan, math.nan, math.nan, math.nan, None, reason)


def iso_speed(
    strip: StripResult,
    *,
    density: Literal["type2", "visual"] = "type2",
    base_fog: float | np.ndarray | None = None,
) -> SpeedResult:
    """ISO 6:1993 speed of a development series (spec 6.3).

    By default it uses Type 2 densities and the unexposed patch as base plus fog (6.3 steps
    1-2). ``base_fog`` overrides it with a scalar or one value per development time; pass
    ``D_min*`` (:func:`d_min_star`) when comparing with Kodak curves, which gives log H_m*.
    The series is interpolated linearly in time to ``delta_d = 0.80`` (step 5, ISO 6 Annex
    A). A non-finite ``base_fog`` entry makes that development time undefined.
    """
    if density not in ("type2", "visual"):
        raise ValueError(f"density must be 'type2' or 'visual', got {density!r}")
    curves = strip.type2 if density == "type2" else strip.visual
    n_t = strip.times_s.size
    if base_fog is None:
        fog = np.asarray(strip.base_fog_type2 if density == "type2" else strip.base_fog_visual)
    else:
        fog = np.asarray(base_fog, dtype=np.float64)
        if fog.ndim == 0:
            fog = np.full(n_t, float(fog))
    if fog.shape != (n_t,):
        raise ValueError(f"base_fog must have shape () or ({n_t},), got {fog.shape}")

    points = [_speed_point_detail(strip.log_h, curves[i], float(fog[i])) for i in range(n_t)]
    log_h_m = np.array([p[0] for p in points])
    delta_d = np.array([p[1] for p in points])
    times = np.asarray(strip.times_s)

    found: tuple[float, float] | None = None
    for i in range(n_t):
        if delta_d[i] == ISO_DELTA_D:
            found = (float(log_h_m[i]), float(delta_d[i]))
            break
        if i + 1 < n_t and np.all(np.isfinite(delta_d[i : i + 2])):
            a, b = delta_d[i] - ISO_DELTA_D, delta_d[i + 1] - ISO_DELTA_D
            if a * b < 0.0:
                w = a / (a - b)
                t_star = times[i] + w * (times[i + 1] - times[i])
                x_star = float(np.interp(t_star, times[i : i + 2], log_h_m[i : i + 2]))
                found = (x_star, ISO_DELTA_D)
                break
    if found is None:
        finite = delta_d[np.isfinite(delta_d)]
        if finite.size == 0:
            causes = sorted({p[2] for p in points if p[2]})
            return _nan_speed(
                "no development time has a speed point and a point 1.30 log H beyond it"
                + (f" ({'; '.join(causes)})" if causes else "")
            )
        return _nan_speed(
            f"the density rise over 1.30 log H ({finite.min():.3f} ... {finite.max():.3f}) "
            f"does not bracket {ISO_DELTA_D} between adjacent development times"
        )
    x_m, d_d = found
    h_m = 10.0**x_m
    return SpeedResult(
        log_h_m=x_m,
        delta_d=d_d,
        speed=ISO_DELTA_D / h_m,
        speed_degrees=1.0 + 10.0 * math.log10(ISO_DELTA_D / h_m),
        iso_bin=iso_bin(x_m),
    )


def _mark(curve: PchipInterpolator, x_c: float, d_min: float, r: float) -> float | None:
    """First log H > x_c where the curve's distance from (x_c, d_min) reaches r from below."""
    lo, hi = max(x_c, float(curve.x[0])), float(curve.x[-1])
    if not lo < hi:
        return None
    xs = np.union1d(np.append(np.arange(lo, hi, CI_SAMPLE_DX), hi), curve.x[curve.x > lo])
    return _first_rise(lambda x: np.hypot(x - x_c, curve(x) - d_min) - r, xs)


def _ci_marks(
    curve: PchipInterpolator, x_c: float, d_min: float
) -> tuple[float, float, float] | None:
    """(misalignment angle, x1, x2) for centre x_c, or None when a mark is missing."""
    x1 = _mark(curve, x_c, d_min, CI_INNER)
    x2 = _mark(curve, x_c, d_min, CI_OUTER)
    if x1 is None or x2 is None:
        return None
    a1 = math.atan2(float(curve(x1)) - d_min, x1 - x_c)
    a2 = math.atan2(float(curve(x2)) - d_min, x2 - x_c)
    return a1 - a2, x1, x2


_NO_CENTRE = "no collinear 0.2/2.2 construction exists (curve too short or too flat)"


def contrast_index_detail(log_h: np.ndarray, density: np.ndarray, d_min: float) -> MetricValue:
    """:func:`contrast_index` with the reason when it is NaN."""
    curve, reason = _curve(log_h, density)
    d_min = float(d_min)
    reason = reason or _level_reason(d_min, "d_min")
    if curve is None or reason:
        return MetricValue(math.nan, reason)
    x_lo, x_hi = float(curve.x[0]), float(curve.x[-1])
    centres = np.append(np.arange(x_lo - CI_CENTRE_MARGIN, x_hi, _CENTRE_SCAN_DX), x_hi)
    previous: tuple[float, float] | None = None
    for c in centres:
        marks = _ci_marks(curve, float(c), d_min)
        if marks is None:
            previous = None
            continue
        if marks[0] == 0.0 and _slope(curve, marks[1], marks[2]) > 0.0:
            return MetricValue(_slope(curve, marks[1], marks[2]))
        if previous is not None and previous[1] * marks[0] < 0.0:
            return _solve_centre(curve, d_min, previous[0], float(c))
        previous = (float(c), marks[0])
    return MetricValue(math.nan, _NO_CENTRE)


def contrast_index(log_h: np.ndarray, density: np.ndarray, d_min: float) -> float:
    """Kodak H-740 contrast index by the collinear 0.2/2.2 construction (spec 6.5).

    The centre C = (x_C, d_min) slides along the fog line until C and the marks P1, P2 at
    distances 0.2 and 2.2 lie on one line; CI is the slope P1 P2. ``d_min`` is ``D_min*``
    (:func:`d_min_star`) when the result is compared with a CI read off a Kodak
    characteristic curve, and the unexposed patch otherwise (spec 6.5). NaN when no centre
    works (curve too short or too flat); a non-positive slope is also NaN, since a curve
    lying on the fog line makes every centre trivially collinear.
    """
    return contrast_index_detail(log_h, density, d_min).value


def _misalignment(curve: PchipInterpolator, d_min: float, x_c: float) -> float:
    marks = _ci_marks(curve, x_c, d_min)
    if marks is None:
        raise _UndefinedMark
    return marks[0]


class _UndefinedMark(Exception):
    pass


def _solve_centre(curve: PchipInterpolator, d_min: float, lo: float, hi: float) -> MetricValue:
    try:
        x_c = brentq(lambda c: _misalignment(curve, d_min, c), lo, hi, xtol=_XTOL)
    except _UndefinedMark:
        return MetricValue(math.nan, _NO_CENTRE)
    marks = _ci_marks(curve, float(x_c), d_min)
    if marks is None:
        return MetricValue(math.nan, _NO_CENTRE)
    slope = _slope(curve, marks[1], marks[2])
    if not slope > 0.0:
        return MetricValue(math.nan, "the collinear construction gives a non-positive slope")
    return MetricValue(slope)


def _slope(curve: PchipInterpolator, x1: float, x2: float) -> float:
    return (float(curve(x2)) - float(curve(x1))) / (x2 - x1)


def chord_contrast_index_detail(
    log_h: np.ndarray, density: np.ndarray, d_min: float
) -> MetricValue:
    """:func:`chord_contrast_index` with the reason when it is NaN."""
    curve, reason = _curve(log_h, density)
    d_min = float(d_min)
    reason = reason or _level_reason(d_min, "d_min")
    if curve is None or reason:
        return MetricValue(math.nan, reason)
    level = d_min + CHORD_RISE
    x_a = _level_crossing(curve, level)
    if x_a is None:
        return MetricValue(math.nan, f"the curve does not rise through d_min + 0.10 = {level:.3f}")
    if x_a + CHORD_LENGTH > curve.x[-1]:
        return MetricValue(math.nan, "the curve ends less than 2.0 log H after d_min + 0.10")
    return MetricValue((float(curve(x_a + CHORD_LENGTH)) - level) / CHORD_LENGTH)


def chord_contrast_index(log_h: np.ndarray, density: np.ndarray, d_min: float) -> float:
    """Chord cross-check of the contrast index (spec 6.5, CAL 1.3.2).

    Slope from the point 0.10 above ``d_min`` to the point 2.0 log H further on; NaN when the
    curve never rises 0.10 or ends too soon. Not used for fitting or decisions.
    """
    return chord_contrast_index_detail(log_h, density, d_min).value


def _series(times_s: np.ndarray, ci: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    t = np.asarray(times_s, dtype=np.float64)
    c = np.asarray(ci, dtype=np.float64)
    if t.ndim != 1 or c.shape != t.shape:
        raise ValueError(f"times_s and ci must be 1-D of the same length, got {t.shape}, {c.shape}")
    if t.size < 1:
        raise ValueError("times_s must not be empty")
    if not (np.all(np.isfinite(t)) and np.all(np.diff(t) > 0.0)):
        raise ValueError("times_s must be finite and strictly increasing")
    return t, c


def _finite_runs(c: np.ndarray) -> list[tuple[int, int]]:
    """Maximal runs ``[start, stop)`` of consecutive finite values of ``c``."""
    finite = np.concatenate(([False], np.isfinite(c), [False]))
    edges = np.flatnonzero(np.diff(finite.astype(np.int8)))
    return [(int(a), int(b)) for a, b in zip(edges[::2], edges[1::2], strict=True)]


def time_to_ci_detail(times_s: np.ndarray, ci: np.ndarray, target: float) -> MetricValue:
    """:func:`time_to_ci` with the reason when it is NaN."""
    t, c = _series(times_s, ci)
    target = float(target)
    if not math.isfinite(target):
        raise ValueError(f"target must be finite, got {target}")
    runs = _finite_runs(c)
    if not runs:
        return MetricValue(math.nan, "CI(t) has no finite value")
    below_before_gap = False
    for a, b in runs:
        if c[a] == target:
            return MetricValue(float(t[a]))
        if c[a] > target:
            if below_before_gap:
                return MetricValue(
                    math.nan, f"CI(t) reaches {target} inside a run of undefined CI values"
                )
            return MetricValue(math.nan, f"CI(t) is above {target} at the first defined time")
        if b - a >= 2:
            curve = PchipInterpolator(t[a:b], c[a:b], extrapolate=False)
            hit = _first_rise(lambda x, curve=curve: curve(x) - target, t[a:b])
            if hit is not None:
                return MetricValue(hit)
        below_before_gap = True
    return MetricValue(math.nan, f"CI(t) does not reach {target} within the series")


def time_to_ci(times_s: np.ndarray, ci: np.ndarray, target: float) -> float:
    """Development time (s) at which CI(t) first reaches ``target`` (spec 6.10).

    Report only, and for the "developed to CI 0.56" conditions of spec 6.6-6.9; it is not a
    fitting residual or a threshold (table cells use :func:`ci_at_times`). CI(t) is
    interpolated with monotone PCHIP over each run of consecutive finite values; NaN when the
    target is not reached inside the series or is crossed where CI is undefined. Extending the
    series (6.10) is the caller's job.
    """
    return time_to_ci_detail(times_s, ci, target).value


def ci_at_times(times_s: np.ndarray, ci: np.ndarray, at_s: np.ndarray) -> np.ndarray:
    """CI at the times ``at_s`` (s) by monotone PCHIP through CI(t) (spec 6.10, 7.2).

    Used to score table cells: ``CI_sim(t_cell) - CI_aim``. The result has the shape of
    ``at_s`` and is NaN where ``at_s`` lies outside ``[times_s[0], times_s[-1]]`` or in an
    interval touching an undefined (non-finite) CI value; undefined values are never bridged.
    Read-only float64.
    """
    t, c = _series(times_s, ci)
    at = np.asarray(at_s, dtype=np.float64)
    if not np.all(np.isfinite(at)):
        raise ValueError("at_s must be finite")
    out = np.full(at.shape, math.nan)
    for a, b in _finite_runs(c):
        inside = (at >= t[a]) & (at <= t[b - 1])
        if not np.any(inside):
            continue
        if b - a == 1:
            out[inside] = c[a]
        else:
            out[inside] = PchipInterpolator(t[a:b], c[a:b], extrapolate=False)(at[inside])
    return readonly_array(out, np.float64)


def energy_exposure_erg_cm2(photons_um2: float | np.ndarray, wavelength_nm: float | np.ndarray):
    """Energy exposure (erg/cm2) of ``photons_um2`` photons per um2 at ``wavelength_nm``.

    Spec 6.9 step 3: ``E_b = N_b * (h c / lambda_b) * 1e7 * 1e8`` with the photon energy in J
    from D0's :func:`~darkroom_atlas.units.photon_energy_j` (not the eV-valued E_ph,b of
    spec 2.1.2). At 550 nm, 1 erg/cm2 is about 2769 photons/um2 (LAT 3.3).
    """
    n = np.asarray(photons_um2, dtype=np.float64)
    energy = n * photon_energy_j(wavelength_nm) * _ERG_PER_J * _UM2_PER_CM2
    return float(energy) if np.ndim(energy) == 0 else np.asarray(energy, dtype=np.float64)


# ---------------------------------------------------------------------------------------
# Simulation metrics (spec 6.6-6.9)
# ---------------------------------------------------------------------------------------

# Spec 6.6 step 2: the Siedentopf/delta-method factor log10(e) = 0.4343 turns sigma_T / T
# into sigma_D; granularity is reported as 1000 sigma_D (OPT 5.2).
_LOG10_E = math.log10(math.e)
_GRANULARITY_SCALE = 1000.0  # spec 6.6 step 4: G = 1000 std(D_ap)
TRUNCATION_WARNING = 1e-3
"""Truncated-pixel fraction above which the sampled granularity is biased (spec 6.6)."""
_COVERAGE_SUPERSAMPLE = 16  # midpoint samples per pixel axis for aperture coverage (choice)

MTF_EPSILON = 1e-3
"""Small-signal modulation of the column pairs (spec 6.7)."""
MTF_PERIOD_COLUMNS = 32
"""Columns per spatial period of the periodic strip (spec 6.7 step 1)."""
# Implementation choice: the large-area curve that inverts the periodic strip spans the
# strip's exposure range plus this margin (log H) on each side, in steps of _MTF_CURVE_STEP.
_MTF_CURVE_MARGIN = 0.1
_MTF_CURVE_STEP = 0.025

RECIPROCITY_REFERENCE_S = 0.01
"""Reference exposure time t_ref (spec 6.8)."""
# Spec 6.10: CI(t) from snapshots every 15 s up to 1.5 times the development time.
_CI_SNAPSHOT_S = 15.0
_CI_SERIES_FACTOR = 1.5

# Implementation choice: the narrow-band search wedge of spec 6.9, log10 photons/um^2 from
# -4 to 6 in steps of 0.25. 1 lux*s of the sensitometric light is about 1.4e4 photons/um^2
# in total and at most about 220 in one 5 nm band, so the default lux wedge [-4, 1.1] maps to
# about [-1.7, 3.4] per band; this wedge brackets it by about 2.3 decades below and 2.6 above.
SPECTRAL_WEDGE = (-4.0, 6.0, 0.25)


@dataclass(frozen=True)
class GranularityResult:
    """RMS granularity of a uniform patch (spec 6.6).

    ``rms`` is the sampled ``1000 std(D_ap)`` (report only) with its ``standard_error``;
    ``expected_rms`` is the delta-method ``G_exp`` (the calibration residual);
    ``net_density`` is the patch's mean net visual density above the zero patch.
    ``b_ap`` and ``truncated_fraction`` are reported with ``rms`` (NaN when not sampled).
    """

    rms: float
    standard_error: float
    expected_rms: float
    net_density: float
    n_apertures: int
    b_ap: float = math.nan
    truncated_fraction: float = math.nan


@dataclass(frozen=True, eq=False)
class ReciprocityResult:
    """Reciprocity of a condition (spec 6.8); arrays are read-only.

    ``stops`` ``(n_times, n_criteria)`` is ``log2(H(t) / H(t_ref))``;
    ``adjusted_time_ratio`` ``(n_times, n_criteria)`` is ``log10(t_adj_sim / t_adj_kodak)``
    (NaN without a Kodak adjusted time); ``development_change_percent`` ``(n_times,)`` the
    development-time change that restores the reference CI.
    """

    times_s: np.ndarray
    stops: np.ndarray
    adjusted_time_ratio: np.ndarray
    development_change_percent: np.ndarray

    def __post_init__(self) -> None:
        for name in ("times_s", "stops", "adjusted_time_ratio", "development_change_percent"):
            object.__setattr__(self, name, readonly_array(getattr(self, name), np.float64))


def _positive_number(name: str, value: object) -> float:
    if isinstance(value, bool) or not isinstance(value, int | float | np.floating):
        raise ValueError(f"{name} must be a positive number, got {value!r}")  # noqa: TRY004
    v = float(value)
    if not (math.isfinite(v) and v > 0.0):
        raise ValueError(f"{name} must be positive and finite, got {value!r}")
    return v


def _positive_vector(name: str, values: object) -> np.ndarray:
    try:
        v = np.asarray(values, dtype=np.float64)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a sequence of positive numbers") from None
    if v.ndim != 1 or v.size < 1 or not np.all(np.isfinite(v)) or np.any(v <= 0.0):
        raise ValueError(f"{name} must be a non-empty 1-D sequence of positive numbers")
    return v


def _setup(condition: Condition, ctx: RunContext):
    _sen._check(condition, ctx)
    film = _sen._film(condition, ctx)
    return film, _sen._default_develop(film, condition, ctx)


# --- 6.6 RMS granularity -----------------------------------------------------------------


def _coverage(cy: float, cx: float, radius: float, pitch: float, n: int):
    """Pixel window and area-coverage weights of a circle centred at ``(cy, cx)`` um."""
    r0, r1 = max(0, math.floor((cy - radius) / pitch)), min(n, math.ceil((cy + radius) / pitch))
    c0, c1 = max(0, math.floor((cx - radius) / pitch)), min(n, math.ceil((cx + radius) / pitch))
    s = _COVERAGE_SUPERSAMPLE
    sub = (np.arange(s) + 0.5) / s
    ys = ((np.arange(r0, r1)[:, None] + sub[None, :]) * pitch - cy).ravel()
    xs = ((np.arange(c0, c1)[:, None] + sub[None, :]) * pitch - cx).ravel()
    inside = (ys[:, None] ** 2 + xs[None, :] ** 2 <= radius * radius).astype(np.float64)
    w = inside.reshape(r1 - r0, s, c1 - c0, s).mean(axis=(1, 3))
    return slice(r0, r1), slice(c0, c1), w


def _uniform_patch(state: EmulsionState, n: int, pitch: float) -> EmulsionState:
    """Column 0 of a developed strip state laid over an ``n x n`` frame of ``pitch`` um."""
    fields = {}
    for key, arr in state.fields.items():
        one = np.array(arr[:1, :1], dtype=arr.dtype)
        one.flags.writeable = False
        fields[key] = np.broadcast_to(one, (n, n, *arr.shape[2:]))
    return EmulsionState(
        state.material,
        FrameGeometry((n, n), pitch),
        state.grid,
        state.seed,
        fields=fields,
        meta=state.meta,
    )


def rms_granularity(
    condition: Condition,
    ctx: RunContext,
    *,
    net_density: float = 1.0,
    aperture_um: float = 48.0,
    patch_um: float = 3200.0,
    pitch_um: float = 4.0,
    sample: bool = True,
) -> GranularityResult:
    """RMS granularity ``1000 sigma_D`` of a uniform patch at ``net_density`` (spec 6.6).

    The exposure comes from the strip and 4 fixed secant iterations; one developed column
    (stop, fix, wash applied) fills a ``patch_um`` square at ``pitch_um``. Statistical grain
    mode, ``aperture_um`` circular apertures on a non-overlapping square grid of the same
    pitch, area-coverage weights, visual density. ``sample=False`` skips the sampled
    readout (``rms``, ``standard_error`` NaN). NaN values when the film does not reach
    ``net_density`` (:func:`~darkroom_atlas.validate.sensitometer.solve_net_density`).
    Deterministic for a given ``ctx.seed``.
    """
    net_density = _positive_number("net_density", net_density)
    aperture_um = _positive_number("aperture_um", aperture_um)
    patch_um = _positive_number("patch_um", patch_um)
    pitch_um = _positive_number("pitch_um", pitch_um)
    if not isinstance(sample, bool):
        raise TypeError(f"sample must be True or False, got {sample!r}")
    if aperture_um > patch_um:
        raise ValueError(f"aperture_um {aperture_um} exceeds patch_um {patch_um}")
    if aperture_um < 2.0 * pitch_um:
        raise ValueError(f"aperture_um {aperture_um} must span at least two pixels of {pitch_um}")
    film, develop = _setup(condition, ctx)
    n = math.floor(patch_um / pitch_um + 1e-9)
    n_side = math.floor(n * pitch_um / aperture_um + 1e-9)
    n_ap = n_side * n_side
    unit = _sen.photons_per_lux_s(condition.illuminant, ctx.grid)
    (x,) = _sen.solve_net_density(develop, film, unit, (net_density,))
    if not math.isfinite(x):
        return GranularityResult(math.nan, math.nan, math.nan, math.nan, n_ap)
    ev, es = _sen._exposures(film, (10.0**x * unit)[None, :])
    (strip,) = _sen._developed(film, condition, ctx, ev, es, (condition.times_s[-1],))
    vis, _ = _sen._read(strip)
    net = float(vis[0] - vis[1])
    patch = _uniform_patch(strip, n, pitch_um)

    centres = (np.arange(n_side) + 0.5) * aperture_um
    windows = [
        _coverage(cy, cx, 0.5 * aperture_um, pitch_um, n) for cy in centres for cx in centres
    ]
    stats = grain_statistics(patch, slice(0, 1), slice(0, 1))
    t_mean = float(stats.mean_t[0, 0])
    var_pix = float(stats.var_pixel[0, 0])
    ratio = np.array([math.sqrt(float(np.sum(w * w))) / float(np.sum(w)) for *_, w in windows])
    expected = (
        _GRANULARITY_SCALE * _LOG10_E * math.sqrt(var_pix) * float(np.mean(ratio)) / t_mean
        if t_mean > 0.0
        else math.nan
    )
    if not sample:
        return GranularityResult(math.nan, math.nan, expected, net, n_ap)

    density, block = density_frame(patch, visual_product(ctx.grid), grain=True)
    t_pix = 10.0**-density
    t_ap = np.array([float(np.sum(w * t_pix[r, c])) / float(np.sum(w)) for r, c, w in windows])
    with np.errstate(divide="ignore"):
        d_ap = -np.log10(t_ap)
    rms = _GRANULARITY_SCALE * float(np.std(d_ap))
    meta = grain_meta(block, aperture_um)  # warns when b_ap > 0.05 (spec 6.6)
    if meta["truncated_fraction"] > TRUNCATION_WARNING:
        warnings.warn(
            f"rms_granularity: truncated pixel fraction {meta['truncated_fraction']:.2e} > "
            f"{TRUNCATION_WARNING}; G_rms is biased (spec 6.6)",
            stacklevel=2,
        )
    return GranularityResult(
        rms=rms,
        standard_error=rms / math.sqrt(2.0 * (n_ap - 1)) if n_ap > 1 else math.nan,
        expected_rms=expected,
        net_density=net,
        n_apertures=n_ap,
        b_ap=float(meta["b_ap"]),
        truncated_fraction=float(meta["truncated_fraction"]),
    )


# --- 6.7 MTF -----------------------------------------------------------------------------


def optical_transfer(film, photons: np.ndarray, nu_per_um: np.ndarray):
    """``(M, e0)``: the descriptor modulation ``M_X,z(nu)`` ``(F, 2 n_z)`` of spec 2.1.4
    (``(W+ N P^ + W- N H^) / (W+ N + W- N f_H)``) and the uniform descriptors ``e0``
    ``(2 n_z,)`` of light ``photons`` ``(B,)``; columns ``z`` are ``X = V``, ``n_z + z``
    ``X = S``."""
    plus, minus = depth_weights(film.stack, film.response)
    a = np.einsum("b,bm->m", photons, plus, optimize=False)
    r = np.einsum("b,bm->m", photons, minus, optimize=False)
    stack = film.stack
    p_hat = scatter_otf(nu_per_um, stack.psf_weight, stack.psf_length_um)
    h_hat = halation_otf(nu_per_um, stack.base)
    e0 = a + halation_fraction(stack.base) * r
    e_nu = a[None, :] * p_hat[:, None] + r[None, :] * h_hat[:, None]
    safe = np.where(e0 > 0.0, e0, 1.0)
    return np.where(e0 > 0.0, e_nu / safe, 1.0), e0


def _mtf(
    film,
    develop: "_sen.Develop",
    photons: np.ndarray,
    frequencies_c_mm: np.ndarray,
    *,
    method: str,
    modulation: float,
    periods: int = 1,
) -> np.ndarray:
    """MTF (percent) of light ``photons`` ``(B,)`` (the mean exposure H0) at each frequency."""
    nu = frequencies_c_mm / 1000.0  # c/mm -> c/um
    m_x, e0 = optical_transfer(film, photons, nu)
    n_z = film.response.n_z
    if method == "small_signal":
        eps = MTF_EPSILON
        mods = np.concatenate([np.ones((1, e0.size)), m_x])  # pair 0: nu -> 0
        cols = np.empty((2 * mods.shape[0], e0.size))
        cols[0::2] = e0 * (1.0 + eps * mods)
        cols[1::2] = e0 * (1.0 - eps * mods)
        k = np.concatenate([[0.0], 2.0 * math.pi * nu])
        lateral = Lateral((cols.shape[0], 1), 1.0, "pair", k)
        # A fixed film area: the mean flux of the pairs (all at mean e0) does not depend on
        # the number of frequencies requested.
        d = develop(cols[:, :n_z], cols[:, n_z:], lateral, _sen.STEP_AREA_CM2)
        diff = d[0::2] - d[1::2]
        return 100.0 * diff[1:] / diff[0]
    m = modulation
    span = np.arange(
        math.log10(1.0 - m) - _MTF_CURVE_MARGIN,
        math.log10(1.0 + m) + _MTF_CURVE_MARGIN + 0.5 * _MTF_CURVE_STEP,
        _MTF_CURVE_STEP,
    )
    ev, es = _sen._exposures(film, (10.0**span)[:, None] * photons[None, :])
    # The same film area as the periodic strip it inverts (spec 6.7 step 4: same simulation).
    curve_d = develop(ev[:-1], es[:-1], None, _sen.STEP_AREA_CM2)
    if not (np.all(np.isfinite(curve_d)) and np.all(np.diff(curve_d) > 0.0)):
        return np.full(nu.shape, math.nan)
    inverse = PchipInterpolator(curve_d, span, extrapolate=False)
    n = MTF_PERIOD_COLUMNS * periods
    phase = 2.0 * math.pi * periods * (np.arange(n) + 0.5) / n
    out = np.empty(nu.shape)
    for i in range(nu.size):
        cols = e0[None, :] * (1.0 + m * m_x[i][None, :] * np.cos(phase)[:, None])
        spacing = 1.0 / (nu[i] * MTF_PERIOD_COLUMNS)  # Delta x = Lambda / 32
        lateral = Lateral((1, n), spacing, "periodic")
        d = develop(cols[:, :n_z], cols[:, n_z:], lateral, _sen.STEP_AREA_CM2)
        h_eff = 10.0 ** inverse(d)
        a0 = float(np.mean(h_eff))
        a1 = 2.0 * abs(complex(np.sum(h_eff * np.exp(-1j * phase)))) / n
        out[i] = 100.0 * (a1 / a0) / m
    return out


def mtf_effective_exposure(
    condition: Condition,
    frequencies_c_mm: Sequence[float],
    ctx: RunContext,
    *,
    method: Literal["small_signal", "periodic"] = "small_signal",
    modulation: float = 0.4,
    mean_net_density: float = 1.0,
) -> np.ndarray:
    """MTF (percent) by the effective-exposure method (spec 6.7), developed at the last time.

    ``small_signal``: column pairs ``e (1 +- eps M_X,z(nu))``, ``eps = 1e-3``, lateral
    diffusion on the difference mode only, plus a ``nu -> 0`` pair; ``modulation`` is
    ignored. ``periodic``: a 32-column periodic strip per frequency, exposure
    ``H0 (1 + m cos)``, read back through the large-area curve of the same condition.
    ``H0`` gives ``mean_net_density`` (strip then 4 fixed secant iterations); all NaN when
    it is not reached. Uses ``ctx.profile``.
    """
    freqs = _positive_vector("frequencies_c_mm", frequencies_c_mm)
    if method not in ("small_signal", "periodic"):
        raise ValueError(f"method must be 'small_signal' or 'periodic', got {method!r}")
    modulation = _positive_number("modulation", modulation)
    if modulation >= 1.0:
        raise ValueError(f"modulation must be below 1, got {modulation}")
    mean_net_density = _positive_number("mean_net_density", mean_net_density)
    film, develop = _setup(condition, ctx)
    unit = _sen.photons_per_lux_s(condition.illuminant, ctx.grid)
    (x,) = _sen._solve_log_scale(develop, film, unit, _sen.wedge_log_h(), (mean_net_density,))
    if not math.isfinite(x):
        return readonly_array(np.full(freqs.shape, math.nan), np.float64)
    out = _mtf(film, develop, 10.0**x * unit, freqs, method=method, modulation=modulation)
    return readonly_array(out, np.float64)


# --- 6.8 Reciprocity ---------------------------------------------------------------------


def _log_h_at(condition: Condition, ctx: RunContext, time_s: float, criteria) -> np.ndarray:
    """log10 H (lux*s) reaching each net density of ``criteria`` at exposure time ``time_s``."""
    cond = dataclasses.replace(condition, exposure_time_s=float(time_s))
    film, develop = _setup(cond, ctx)
    unit = _sen.photons_per_lux_s(cond.illuminant, ctx.grid)
    return _sen._solve_log_scale(develop, film, unit, _sen.wedge_log_h(), tuple(criteria))


def _ci_series(condition: Condition, ctx: RunContext, exposure_time_s: float):
    t_dev = condition.times_s[-1]
    n = math.floor(_CI_SERIES_FACTOR * t_dev / _CI_SNAPSHOT_S + 1e-9)
    times = tuple(sorted({*(_CI_SNAPSHOT_S * np.arange(1, n + 1)).tolist(), t_dev}))
    cond = dataclasses.replace(condition, exposure_time_s=float(exposure_time_s), times_s=times)
    s = _sen.sensitometric_strip(cond, ctx)
    ci = np.array(
        [contrast_index(s.log_h, s.visual[i], s.base_fog_visual[i]) for i in range(len(times))]
    )
    return np.array(times), ci


def reciprocity(
    condition: Condition,
    times_s: Sequence[float],
    ctx: RunContext,
    *,
    criteria: Sequence[float] = (0.10, 0.80),
    kodak_adjusted_s: Sequence[float] | None = None,
    development_change: bool = True,
    development_percent: Sequence[float] | None = None,
) -> ReciprocityResult:
    """Reciprocity of ``condition`` at exposure times ``times_s`` (spec 6.8).

    Stops: ``log2(H(t) / H(t_ref))``, ``t_ref = 1/100 s``, ``H`` the exposure reaching each
    net visual density of ``criteria`` at the condition's last development time. Kodak
    prints each exposure adjustment together with a development adjustment; with
    ``development_percent`` (one per time, Kodak's change in percent, 0 for none) ``H(t)``
    is found at the development time scaled by ``1 + percent / 100`` and ``H(t_ref)`` at
    the unchanged time. Without it (or with 0) the condition is used as given. Adjusted
    time (only where ``kodak_adjusted_s``, one per time, is finite): at illuminance
    ``H(t_ref) / t`` the time reaching the criterion under the same development, by 4 fixed
    secant iterations in log t, compared as ``log10(t_adj_sim / t_adj_kodak)``. Development
    change: the time at which CI(t) (zero-patch D_min, snapshots every 15 s to 1.5 times the
    development time) reaches the reference CI, as a percent change of the development
    time; it does not use ``development_percent``. With ``development_change=False`` that
    part is not simulated and the column is NaN (the calibration objective reads the stops
    only, and the CI series is most of the cost).
    """
    times = _positive_vector("times_s", times_s)
    crit = _positive_vector("criteria", criteria)
    _sen._check(condition, ctx)
    kodak = np.full(times.shape, math.nan)
    if kodak_adjusted_s is not None:
        kodak = np.asarray(kodak_adjusted_s, dtype=np.float64)
        if kodak.shape != times.shape or np.any(kodak <= 0.0):
            raise ValueError("kodak_adjusted_s must hold one positive time (or NaN) per time")
    pct = np.zeros(times.shape)
    if development_percent is not None:
        pct = np.asarray(development_percent, dtype=np.float64)
        if pct.shape != times.shape or not np.all(np.isfinite(pct)) or np.any(pct <= -100.0):
            raise ValueError("development_percent must hold one finite value > -100 per time")
    t_dev = condition.times_s[-1]
    paired = [
        condition
        if p == 0.0
        else dataclasses.replace(condition, times_s=(t_dev * (1.0 + float(p) / 100.0),))
        for p in pct
    ]
    ref = _log_h_at(condition, ctx, RECIPROCITY_REFERENCE_S, crit)
    log_h = np.array([_log_h_at(paired[i], ctx, float(t), crit) for i, t in enumerate(times)])
    stops = (log_h - ref[None, :]) / math.log10(2.0)

    adjusted = np.full(log_h.shape, math.nan)
    for i, j in zip(*np.nonzero(np.isfinite(kodak[:, None]) & np.isfinite(log_h)), strict=True):
        log_i = ref[j] - math.log10(times[i])  # log10 illuminance H(t_ref) / t_ind

        def g(u: float, j: int = j, log_i: float = log_i, cond: Condition = paired[i]) -> float:
            return float(_log_h_at(cond, ctx, 10.0**u, crit[j : j + 1])[0]) - u - log_i

        u_prev, g_prev = math.log10(times[i]), float(log_h[i, j] - ref[j])
        u = u_prev + g_prev  # first step: scale the time by the exposure factor
        for _ in range(_sen.SECANT_ITERATIONS):
            gu = g(u)
            if not math.isfinite(gu):
                u = math.nan
                break
            if gu == g_prev:
                break
            u, u_prev, g_prev = u - gu * (u - u_prev) / (gu - g_prev), u, gu
        adjusted[i, j] = u - math.log10(kodak[i]) if math.isfinite(u) else math.nan

    change = np.full(times.shape, math.nan)
    if not development_change:
        return ReciprocityResult(times, stops, adjusted, change)
    t_ref_series, ci_ref_series = _ci_series(condition, ctx, RECIPROCITY_REFERENCE_S)
    ci_ref = float(ci_at_times(t_ref_series, ci_ref_series, np.array([t_dev]))[0])
    if math.isfinite(ci_ref):
        for i, t in enumerate(times):
            series, ci = _ci_series(condition, ctx, float(t))
            t_star = time_to_ci(series, ci, ci_ref)
            change[i] = 100.0 * (t_star / t_dev - 1.0)
    return ReciprocityResult(times, stops, adjusted, change)


# --- 6.9 Spectral sensitivity ------------------------------------------------------------


def spectral_sensitivity(
    condition: Condition,
    ctx: RunContext,
    *,
    exposure_time_s: float,
    criteria: Sequence[float] = (0.3, 1.0),
    bands_nm: Sequence[float] | None = None,
) -> np.ndarray:
    """``log S = -log10 E_b`` (log10 cm2/erg) ``(n_bands, n_criteria)`` (spec 6.9).

    One narrow-band exposure per grid band (all photons in that band) for
    ``exposure_time_s``; ``E_b`` is the energy exposure reaching each net visual density of
    ``criteria`` at the condition's last development time (wedge in photons, then 4 fixed
    secant iterations). ``bands_nm`` (default: every band of ``ctx.grid``) must lie on the
    grid. NaN where a band does not reach a criterion.
    """
    exposure_time_s = _positive_number("exposure_time_s", exposure_time_s)
    crit = _positive_vector("criteria", criteria)
    _sen._check(condition, ctx)
    wl = np.asarray(ctx.grid.wavelengths, dtype=np.float64)
    if bands_nm is None:
        idx = np.arange(wl.size)
    else:
        b = _positive_vector("bands_nm", bands_nm)
        idx = np.array([int(np.argmin(np.abs(wl - v))) for v in b])
        if np.any(np.abs(wl[idx] - b) > 1e-6):
            raise ValueError(f"bands_nm must lie on the spectral grid {ctx.grid}")
    cond = dataclasses.replace(condition, exposure_time_s=exposure_time_s)
    film, develop = _setup(cond, ctx)
    units = np.eye(wl.size)[idx]  # 1 photon/um^2 in one band
    lo, hi, step = SPECTRAL_WEDGE
    wedge = np.arange(lo, hi + 0.5 * step, step)
    log_n = _sen._solve_log_scale(develop, film, units, wedge, tuple(crit))
    energy = energy_exposure_erg_cm2(10.0**log_n, wl[idx][:, None])
    with np.errstate(invalid="ignore"):
        return readonly_array(-np.log10(energy), np.float64)
