"""Per-grain development of the microscope mode (spec D1 2.7.2, steps 2 and 3).

:func:`develop_patch` runs the development engine on the patch and records the cell
histories ``Lambda_z(t)`` and ``K_z(t) = integral of kappa-tilde`` on ``record`` steps
(``run_ensemble(record_cells=...)``). A uniformly exposed patch is one column, tank-coupled
like a step of :func:`~darkroom_atlas.develop.step.develop_strip`, and its histories are
broadcast to all cells as read-only views. A non-uniform patch runs every cell of
``cell_um`` with lateral diffusion (Neumann boundary) against the bulk trajectory of a strip
column at the patch's mean exposure.

:func:`develop_grains` follows each grain through the same physics as the ensemble moments
(spec D1 2.4.2, 2.4.4): the cluster size ``n ~ p_c,z(n | m_c,z)`` from the latent table, the
initiation time ``t0`` from ``h_n Lambda_z(t0) = E``, ``E ~ Exp(1)``, and the developed
fraction ``x = 1 - exp(-(l_ref S_c / V_c)(K_z(T) - K_z(t0)))``. Between records the
histories are interpolated with monotone PCHIP in time, after a running maximum over the
records (both clocks are cumulative; the engine can return tiny decreases).

Choices the spec leaves open: exposure arrays are ``(n_z,)`` (uniform) or ``(H, W, n_z)`` on
cells of the history spacing whose cell ``[0, 0]`` starts at the film origin (as the
micro-cells of :mod:`~darkroom_atlas.micro.grains`); depth index ``j`` is ``z = j + 1``. The
two uniforms of a grain (streams ``micro/cluster`` and ``micro/initiation``) are keyed by
``(seed, stream, size class, exact x and y)``: a grain's position is a pure function of
its micro-cell and slot, so this keys it by its micro-cell identity, and the same grain gets
the same draws whatever patch it was placed in, edge cells included. They are made with a
SplitMix64 mix of the 64-bit stream key of :func:`darkroom_atlas.rng.stream_key`.
"""

from __future__ import annotations

import math
from dataclasses import replace
from numbers import Integral
from typing import TYPE_CHECKING

import numpy as np
from scipy.interpolate import PchipInterpolator

from darkroom_atlas.develop import prepass as pp
from darkroom_atlas.develop import step as dstep
from darkroom_atlas.develop.ensemble import (
    CellHistories,
    EnsembleResult,
    FilmColumnModel,
    Lateral,
    Members,
    run_ensemble,
)
from darkroom_atlas.develop.post import L_REF_UM
from darkroom_atlas.micro.grains import GrainSet
from darkroom_atlas.rng import stream_key

if TYPE_CHECKING:
    from darkroom_atlas.data.models import Material, ProcessStep
    from darkroom_atlas.pipeline import RunContext

__all__ = ["CLUSTER_STREAM", "INITIATION_STREAM", "develop_grains", "develop_patch"]

CLUSTER_STREAM = "micro/cluster"
"""Stream of the cluster-size uniform of a grain (spec D1 2.7.2, step 2)."""

INITIATION_STREAM = "micro/initiation"
"""Stream of the uniform behind ``E ~ Exp(1)`` of a grain (spec D1 2.7.2, step 3)."""

# Grains per vectorised batch (bounds the (grains, cap + 1) and (grains, R) work arrays).
_BATCH = 65_536
# Bisection steps for t0 inside one record interval (interval / 2^60: below rounding).
_BISECTIONS = 60
# Curves per PCHIP build on non-uniform patches.
_CURVES_PER_BUILD = 4096
_INV_2_53 = 2.0**-53


# ---------------------------------------------------------------------------------------
# Patch development
# ---------------------------------------------------------------------------------------


def _exposure_pair(exposure: object) -> tuple[np.ndarray, np.ndarray]:
    try:
        ev, es = (np.asarray(a, dtype=np.float64) for a in exposure)  # type: ignore[union-attr]
    except (TypeError, ValueError):
        raise ValueError("exposure must be a pair (e_V, e_S) of arrays") from None
    if ev.shape != es.shape or ev.ndim not in (1, 3) or ev.size == 0:
        raise ValueError(
            f"exposure must be two (n_z,) or (H, W, n_z) arrays, got {ev.shape} and {es.shape}"
        )
    for a in (ev, es):
        if not np.all(np.isfinite(a)) or np.any(a < 0.0):
            raise ValueError("exposure must be finite and non-negative")
    return ev, es


def _is_uniform(ev: np.ndarray, es: np.ndarray) -> bool:
    if ev.ndim == 1:
        return True
    return bool(np.all(ev == ev[:1, :1]) and np.all(es == es[:1, :1]))


def _column_run(
    material: Material,
    film_format: str,
    exposure: tuple[np.ndarray, np.ndarray],
    exposure_time_s: float,
    step: ProcessStep,
    ctx: RunContext,
    record: int,
) -> tuple[EnsembleResult, FilmColumnModel]:
    """Tank-coupled columns exactly as :func:`develop_strip`, recording cell histories.

    ``exposure`` is ``(e_V, e_S)``, each ``(n_z,)`` (one column) or ``(M, n_z)``. Returns the
    run (members ``0 .. M-1`` are the columns) and its film column model.
    """
    ev, es = (np.atleast_2d(np.asarray(a, dtype=np.float64)) for a in exposure)
    m = ev.shape[0]
    bath = None if step.bath is None else ctx.library.bath(step.bath)
    cond = dstep._conditions(
        material, film_format, exposure_time_s, ctx.profile, step, bath, ctx.library
    )
    n_z = cond.film.grid.n_z
    if ev.shape[1] != n_z:
        raise ValueError(f"exposure has n_z = {ev.shape[1]}, profile {ctx.profile!r} {n_z}")
    f = cond.image_area_fraction
    weights = np.full(m, f / m)
    if f < 1.0:  # the rest of the tank's film is unexposed, as in develop_strip
        ev = np.concatenate([ev, np.zeros((1, n_z))])
        es = np.concatenate([es, np.zeros((1, n_z))])
        weights = np.concatenate([weights, [1.0 - f]])
    res = pp.coupled_columns(
        cond.film,
        cond.solution,
        cond.kin,
        cond.schedule,
        Members(ev, es, "columns"),
        weights,
        cond.tank,
        False,
        method=cond.method,
        record_cells=record,
    )
    return res, cond.film


def develop_patch(
    material: Material,
    film_format: str,
    exposure: tuple[np.ndarray, np.ndarray],
    exposure_time_s: float,
    step: ProcessStep,
    ctx: RunContext,
    *,
    cell_um: float = 4.0,
    record: int = 64,
) -> CellHistories:
    """Cell histories of a patch developed by ``step`` (spec D1 2.7.2, step 3).

    ``exposure`` ``(e_V, e_S)``: ``(n_z,)`` for a uniform patch (one cell), or ``(H, W,
    n_z)`` on cells of ``cell_um`` (``n_cells = H W``, row-major). A uniform ``(H, W, n_z)``
    exposure develops one column whose histories are broadcast to all cells (read-only
    views). Histories carry ``cell_spacing_um = cell_um``.
    """
    ev, es = _exposure_pair(exposure)
    if isinstance(cell_um, bool) or not (math.isfinite(cell_um) and cell_um > 0.0):
        raise ValueError(f"cell_um must be positive and finite, got {cell_um!r}")
    if isinstance(record, bool) or not isinstance(record, Integral) or record < 2:
        raise ValueError(f"record must be an integer >= 2, got {record!r}")
    record = int(record)
    if _is_uniform(ev, es):
        col = (ev.reshape(-1, ev.shape[-1])[0], es.reshape(-1, es.shape[-1])[0])
        res, _ = _column_run(material, film_format, col, exposure_time_s, step, ctx, record)
        hist = res.cell_history
        n_cells = 1 if ev.ndim == 1 else ev.shape[0] * ev.shape[1]
        r, _, n_z = hist.lambda_clock.shape
        return CellHistories(
            times_s=hist.times_s,
            lambda_clock=np.broadcast_to(hist.lambda_clock[:, :1], (r, n_cells, n_z)),
            kappa_integral=np.broadcast_to(hist.kappa_integral[:, :1], (r, n_cells, n_z)),
            cell_spacing_um=float(cell_um),
        )

    h, w, n_z = ev.shape
    mean = (ev.mean(axis=(0, 1)), es.mean(axis=(0, 1)))
    strip, film = _column_run(material, film_format, mean, exposure_time_s, step, ctx, 0)
    bath = None if step.bath is None else ctx.library.bath(step.bath)
    cond = dstep._conditions(
        material, film_format, exposure_time_s, ctx.profile, step, bath, ctx.library
    )
    res = run_ensemble(
        film,
        cond.solution,
        cond.kin,
        cond.schedule,
        Members(ev.reshape(h * w, n_z), es.reshape(h * w, n_z), "columns"),
        n_cells=h * w,
        cell_weights=np.full(h * w, 1.0 / (h * w)),
        lateral=Lateral((h, w), float(cell_um), "neumann"),
        bulk=strip.bulk,
        method=cond.method,  # type: ignore[arg-type]
        record_cells=record,
    )
    return replace(res.cell_history, cell_spacing_um=float(cell_um))


# ---------------------------------------------------------------------------------------
# Per-grain development
# ---------------------------------------------------------------------------------------


def _mix(z: np.ndarray) -> np.ndarray:
    """SplitMix64 finaliser on uint64 (wrapping arithmetic)."""
    z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    return z ^ (z >> np.uint64(31))


def grain_uniforms(grains: GrainSet, seed: int, stream: str) -> np.ndarray:
    """One uniform in ``[0, 1)`` per grain keyed by ``(seed, stream, class, x, y)``."""
    key = np.uint64(stream_key(seed, stream))
    x = np.ascontiguousarray(grains.x_um, dtype=np.float64).view(np.uint64)
    y = np.ascontiguousarray(grains.y_um, dtype=np.float64).view(np.uint64)
    c = grains.size_class.astype(np.uint64)
    with np.errstate(over="ignore"):
        h = _mix(key ^ _mix(c + np.uint64(1)))
        h = _mix(h ^ x)
        h = _mix(h ^ y)
    return (h >> np.uint64(11)).astype(np.float64) * _INV_2_53


def _cells_of(grains: GrainSet, shape_hw: tuple[int, int] | None, spacing: float) -> np.ndarray:
    """Row-major cell index of every grain (0 for a single uniform cell)."""
    if shape_hw is None:
        return np.zeros(grains.count, dtype=np.int64)
    h, w = shape_hw
    col = np.floor(grains.x_um / spacing).astype(np.int64)
    row = np.floor(grains.y_um / spacing).astype(np.int64)
    if grains.count and (col.min() < 0 or row.min() < 0 or col.max() >= w or row.max() >= h):
        raise ValueError(
            f"grains lie outside the {h} x {w} cells of {spacing} um the exposure covers"
        )
    return row * w + col


def _cubic(c: np.ndarray, s: np.ndarray) -> np.ndarray:
    """Evaluate local cubics ``c`` ``(4, G)`` (highest power first) at ``s`` ``(G,)``."""
    return ((c[0] * s + c[1]) * s + c[2]) * s + c[3]


def _invert(
    times: np.ndarray,
    lam: np.ndarray,
    c_lam: np.ndarray,
    c_kap: np.ndarray,
    curve: np.ndarray,
    target: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """``t0`` with ``Lambda(t0) = target`` and ``K(t0)`` on monotone PCHIP curves.

    ``lam`` ``(R, P)`` are recorded clocks, ``c_lam`` and ``c_kap`` ``(4, R - 1, P)`` the
    PCHIP coefficients of the curves, ``curve`` ``(G,)`` each grain's curve and ``target``
    ``(G,)`` with ``target <= lam[-1, curve]``. Bisection inside the bracketing interval.
    """
    g = target.size
    # First record with lam >= target, at least 1 (lam[0] is the start of development).
    j = np.clip(np.sum(lam[:, curve] < target[None, :], axis=0), 1, times.size - 1)
    t_lo = times[j - 1]
    cl = c_lam[:, j - 1, curve]
    ck = c_kap[:, j - 1, curve]
    lo = np.zeros(g)
    hi = times[j] - t_lo
    for _ in range(_BISECTIONS):
        mid = 0.5 * (lo + hi)
        below = _cubic(cl, mid) < target
        lo = np.where(below, mid, lo)
        hi = np.where(below, hi, mid)
    s = 0.5 * (lo + hi)
    return t_lo + s, _cubic(ck, s)


def develop_grains(
    grains: GrainSet,
    exposure: tuple[np.ndarray, np.ndarray],
    histories: CellHistories,
    film: FilmColumnModel,
    seed: int,
) -> GrainSet:
    """Cluster size, initiation time and developed fraction of every grain (spec D1 2.7.2).

    ``exposure`` ``(e_V, e_S)`` ``(n_z,)`` with single-cell ``histories``, or ``(H, W,
    n_z)`` with ``H W`` cells of ``histories.cell_spacing_um`` from the film origin. Each
    grain draws ``n`` from ``p_c,z(n | V_c e_V,z + S_c e_S,z)`` (stream ``micro/cluster``),
    ``E = -ln(1 - u)`` (stream ``micro/initiation``), initiates at ``h_n Lambda_z(t0) = E``
    if ``h_n Lambda_z(T) >= E`` and develops to ``x = 1 - exp(-s_c (K_z(T) - K_z(t0)))``,
    ``s_c = l_ref S_c / V_c``. Grains of ``n = 0`` initiate with the fog hazard ``h_0``.
    """
    if not isinstance(grains, GrainSet):
        raise TypeError(f"grains must be a GrainSet, got {type(grains).__name__}")
    if not isinstance(histories, CellHistories):
        raise TypeError(f"histories must be CellHistories, got {type(histories).__name__}")
    if isinstance(seed, bool) or not isinstance(seed, Integral) or seed < 0:
        raise ValueError(f"seed must be a non-negative integer, got {seed!r}")
    ev, es = _exposure_pair(exposure)
    classes = film.classes
    n_z = film.grid.n_z
    times = np.asarray(histories.times_s, dtype=np.float64)
    lam_h = histories.lambda_clock
    kap_h = histories.kappa_integral
    r, n_cells, hz = lam_h.shape
    if ev.shape[-1] != n_z or hz != n_z:
        raise ValueError(
            f"exposure and histories must have n_z = {n_z}, got {ev.shape[-1]} and {hz}"
        )
    if r < 2 or times.shape != (r,) or kap_h.shape != lam_h.shape:
        raise ValueError("histories must hold at least 2 records of matching shapes")
    shape_hw = None if ev.ndim == 1 else ev.shape[:2]
    expected = 1 if shape_hw is None else shape_hw[0] * shape_hw[1]
    if n_cells != expected:
        raise ValueError(f"histories have {n_cells} cells, the exposure covers {expected}")
    if grains.count and (
        grains.size_class.max() >= classes.count or grains.depth_index.max() >= n_z
    ):
        raise ValueError(f"grains need size classes < {classes.count} and depth indices < {n_z}")

    g = grains.count
    cell = _cells_of(grains, shape_hw, float(histories.cell_spacing_um))
    z = grains.depth_index
    cls = grains.size_class
    hazards = np.asarray(film.hazards, dtype=np.float64)
    cap = hazards.size - 1
    s_c = L_REF_UM * np.asarray(classes.surface_um2) / np.asarray(classes.volume_um3)
    u_n = grain_uniforms(grains, seed, CLUSTER_STREAM)
    e = -np.log1p(-grain_uniforms(grains, seed, INITIATION_STREAM))

    # Cluster sizes: p(n | m) once per (cell, depth, class) present.
    ev2 = ev.reshape(-1, n_z)
    es2 = es.reshape(-1, n_z)
    combo = (cell * n_z + z) * classes.count + cls
    keys, inverse = np.unique(combo, return_inverse=True)
    inverse = inverse.ravel()
    k_cell, rest = np.divmod(keys, n_z * classes.count)
    k_z, k_cls = np.divmod(rest, classes.count)
    cdf = np.empty((keys.size, cap + 1))
    for c in range(classes.count):
        sel = k_cls == c
        if np.any(sel):
            m = (
                classes.volume_um3[c] * ev2[k_cell[sel], k_z[sel]]
                + classes.surface_um2[c] * es2[k_cell[sel], k_z[sel]]
            )  # spec D1 2.2.1
            cdf[sel] = np.cumsum(film.latent.lookup(m, c), axis=-1)
    n = np.empty(g, dtype=np.int64)
    for a in range(0, g, _BATCH):
        b = min(a + _BATCH, g)
        rows = cdf[inverse[a:b]]
        n[a:b] = np.minimum(np.sum(rows <= u_n[a:b, None], axis=1), cap)

    # Initiation and growth on the cell histories of each grain's (cell, depth).
    curve = cell * n_z + z
    # Running maxima: the clocks are cumulative, rounding must not make them decrease.
    lam_end = lam_h.max(axis=0).reshape(-1)[curve]
    kap_end = kap_h.max(axis=0).reshape(-1)[curve]
    h_n = hazards[n]
    with np.errstate(divide="ignore", invalid="ignore"):
        target = np.where(h_n > 0.0, e / h_n, np.inf)
    init = target <= lam_end
    t0 = np.full(g, np.inf)
    x = np.zeros(g)
    sel = np.flatnonzero(init)
    curves, cinv = np.unique(curve[sel], return_inverse=True)
    cinv = cinv.ravel()
    for a in range(0, curves.size, _CURVES_PER_BUILD):
        part = curves[a : a + _CURVES_PER_BUILD]
        p_cell, p_z = np.divmod(part, n_z)
        lam_c = np.maximum.accumulate(lam_h[:, p_cell, p_z], axis=0)
        kap_c = np.maximum.accumulate(kap_h[:, p_cell, p_z], axis=0)
        c_lam = PchipInterpolator(times, lam_c, axis=0).c
        c_kap = PchipInterpolator(times, kap_c, axis=0).c
        here = (cinv >= a) & (cinv < a + part.size)
        members = sel[here]
        local = cinv[here] - a
        for p in range(0, members.size, _BATCH):
            mm = members[p : p + _BATCH]
            ll = local[p : p + _BATCH]
            tt, kk = _invert(times, lam_c, c_lam, c_kap, ll, target[mm])
            t0[mm] = tt
            growth = s_c[cls[mm]] * np.maximum(kap_end[mm] - kk, 0.0)
            x[mm] = np.clip(-np.expm1(-growth), 0.0, 1.0)
    return replace(grains, cluster_size=n, init_time_s=t0, developed_fraction=x)
