"""Per-frame latent-image lookup table (spec D1 2.2.5).

For a fixed exposure time each size class gets ``p(n | m)`` on ``log10 m`` nodes spaced
evenly over ``[-6, 4]`` (201 nodes by default). Lookup interpolates each entry with a
not-a-knot cubic spline in ``log10 m`` (coefficients built with the table), clamps to the
first node below the range and to the last node above it, clips the tiny spline undershoots
at 0 and renormalises.

With a grain-to-grain spread of the electron yield (``efficiency_sigma > 0``: ``ln`` of the
per-grain factor on ``eta_c m`` is normal with that standard deviation and the factors have
mean 1, so the class mean is kept) the distribution depends on a grain only through its
electron count, so one chain table on a ``log10(electrons)`` grid serves every class and every
node; each table entry is the weighted sum of its spline values
(:func:`darkroom_atlas.latent.chain.efficiency_factors`). The electron table reaches the
largest node, ``exp(EFFICIENCY_SPAN sigma - sigma**2/2)`` times the class mean (about 2e4 at
``sigma = 2``).

With ``sizes=True`` the entry of the cap is replaced by the size nodes of
:func:`darkroom_atlas.latent.chain.size_node_ratios` (docs/physics.md 4.3): the table then has
``cap + SIZE_OCTAVES + 3`` entries per row and ``size_ratios`` names the nodes.
"""

import math
from dataclasses import dataclass

import numpy as np
from scipy.interpolate import CubicSpline

from darkroom_atlas.emulsion.classes import SizeClasses
from darkroom_atlas.latent.chain import (
    ChainParams,
    _check_quadrature,
    _check_time,
    _distributions,
    efficiency,
    efficiency_factors,
    size_node_ratios,
)

__all__ = ["LatentTable", "latent_table"]

_ELECTRON_FLOOR_LOG10 = -8.0
"""Lowest ``log10(eta m)`` of the electron table: below it ``p(n >= 2)`` is under 1e-15."""


@dataclass(frozen=True, eq=False)
class LatentTable:
    """Cluster-size distributions per size class on a ``log10 m`` grid.

    ``log10_m`` (N_m,) is evenly spaced; ``probabilities`` (K, N_m, cap+1) is read-only,
    entry ``n = 1`` is 0 and each row sums to 1. ``size_class`` is the 0-based class index
    of the :class:`SizeClasses` the table was built from.

    ``size_ratios`` is ``None`` when the last entry holds every cluster of ``cap`` atoms or
    more. Otherwise it lists, as multiples of ``cap`` (increasing, >= 1), the sizes of the
    nodes that replace that entry: ``probabilities`` is then (K, N_m, cap + J) and entries
    ``cap .. cap+J-1`` belong to the J nodes.
    """

    log10_m: np.ndarray  # (N_m,)
    probabilities: np.ndarray  # (K, N_m, cap+1) or (K, N_m, cap+J), read-only
    exposure_time_s: float
    size_ratios: np.ndarray | None = None  # (J,), read-only

    def __post_init__(self) -> None:
        grid = np.asarray(self.log10_m, dtype=np.float64)
        prob = np.asarray(self.probabilities, dtype=np.float64)
        if grid.ndim != 1 or grid.shape[0] < 2:
            raise ValueError("log10_m must be 1-D with at least 2 nodes")
        step = np.diff(grid)
        if not (np.all(step > 0.0) and np.allclose(step, step[0], rtol=1e-9, atol=0.0)):
            raise ValueError("log10_m must be evenly spaced and increasing")
        if prob.ndim != 3 or prob.shape[1] != grid.shape[0] or prob.shape[2] < 3:
            raise ValueError(
                f"probabilities must have shape (K, {grid.shape[0]}, cap+1), got {prob.shape}"
            )
        if self.size_ratios is not None:
            ratios = np.array(self.size_ratios, dtype=np.float64)
            if (
                ratios.ndim != 1
                or ratios.shape[0] < 1
                or ratios.shape[0] > prob.shape[2] - 2
                or not np.all(np.isfinite(ratios))
                or ratios[0] < 1.0
                or np.any(np.diff(ratios) <= 0.0)
            ):
                raise ValueError(
                    "size_ratios must be 1-D, increasing, >= 1 and leave at least the entries "
                    f"n = 0, 1 in probabilities, got {self.size_ratios!r}"
                )
            ratios.flags.writeable = False
            object.__setattr__(self, "size_ratios", ratios)
        for name, array in (("log10_m", grid), ("probabilities", prob)):
            if array.flags.writeable:
                array = array.copy()
                array.flags.writeable = False
                object.__setattr__(self, name, array)
        # Piecewise cubic coefficients, (K, N_m - 1, 4, cap+1), highest power first.
        spline = CubicSpline(grid, prob, axis=1)
        coefficients = np.ascontiguousarray(np.moveaxis(spline.c, (0, 1), (2, 1)))
        coefficients.flags.writeable = False
        object.__setattr__(self, "_coefficients", coefficients)

    @property
    def cluster_cap(self) -> int:
        """Cluster size ``cap`` from which the chain stops counting atoms."""
        nodes = 1 if self.size_ratios is None else self.size_ratios.shape[0]
        return self.probabilities.shape[2] - nodes

    def lookup(self, mean_photons: np.ndarray, size_class: int) -> np.ndarray:
        """``p(n | m)`` for mean absorbed photons ``mean_photons`` (any shape) -> (..., cap+1).

        With size nodes the last axis has ``cap + J`` entries, as ``probabilities``.

        ``m = 0`` maps to the first node. Raises ``ValueError`` for negative or NaN ``m`` and
        for a class index outside ``0 .. K-1``.
        """
        k = self.probabilities.shape[0]
        if (
            isinstance(size_class, bool)
            or not isinstance(size_class, (int, np.integer))
            or not 0 <= size_class < k
        ):
            raise ValueError(f"size_class must be an integer from 0 to {k - 1}, got {size_class!r}")
        m = np.asarray(mean_photons, dtype=np.float64)
        if np.any(np.isnan(m)) or np.any(m < 0.0):
            raise ValueError("mean_photons must be >= 0 and not NaN")
        grid = self.log10_m
        n_m = grid.shape[0]
        with np.errstate(divide="ignore"):
            u = np.log10(m)
        position = np.clip((u - grid[0]) / (grid[-1] - grid[0]) * (n_m - 1), 0.0, n_m - 1.0)
        lower = np.minimum(np.floor(position).astype(np.intp), n_m - 2)
        x = ((position - lower) * ((grid[-1] - grid[0]) / (n_m - 1)))[..., None]
        c = self._coefficients[int(size_class)][lower]  # (..., 4, cap+1)
        p = ((c[..., 0, :] * x + c[..., 1, :]) * x + c[..., 2, :]) * x + c[..., 3, :]
        p = np.clip(p, 0.0, None)
        return p / p.sum(axis=-1, keepdims=True)


def latent_table(
    classes: SizeClasses,
    params: ChainParams,
    exposure_time_s: float,
    *,
    nodes: int = 201,
    log10_range: tuple[float, float] = (-6.0, 4.0),
    quadrature: int = 9,
    sizes: bool = False,
) -> LatentTable:
    """Build the latent lookup table for ``classes`` and one exposure time (spec D1 2.2.5).

    One batched ``expm`` call covers all K x nodes x quadrature matrices. Caching per
    ``(material, t_exp, profile)`` is left to the caller. ``sizes`` resolves the clusters at
    the cap into size nodes (module docstring).
    """
    t = _check_time(exposure_time_s)
    if isinstance(nodes, bool) or not isinstance(nodes, (int, np.integer)) or nodes < 2:
        raise ValueError(f"nodes must be an integer >= 2, got {nodes!r}")
    lo, hi = (float(v) for v in log10_range)
    if not (math.isfinite(lo) and math.isfinite(hi) and lo < hi):
        raise ValueError(f"log10_range must be finite with low < high, got {log10_range!r}")
    q = _check_quadrature(quadrature)

    log10_m = np.linspace(lo, hi, int(nodes))
    eta = np.asarray(efficiency(params, classes.ecd_um))  # (K,)
    if params.efficiency_sigma == 0.0:
        with np.errstate(over="ignore"):  # inf electrons raise FloatingPointError in the chain
            electrons = eta[:, None] * 10.0 ** log10_m[None, :]  # (K, N_m)
        probabilities = np.ascontiguousarray(_distributions(electrons, t, params, q, sizes))
    else:
        probabilities = _spread_probabilities(log10_m, eta, params, t, q, sizes)
    probabilities.flags.writeable = False
    log10_m.flags.writeable = False
    return LatentTable(
        log10_m=log10_m,
        probabilities=probabilities,
        exposure_time_s=t,
        size_ratios=size_node_ratios() if sizes else None,
    )


def _spread_probabilities(
    log10_m: np.ndarray,
    eta: np.ndarray,
    params: ChainParams,
    t: float,
    quadrature: int,
    sizes: bool = False,
) -> np.ndarray:
    """``p(n | m)`` (K, N_m, cap+1) averaged over the grains' efficiencies.

    The electron table has the spacing of ``log10_m`` and reaches the largest electron count
    any node needs; below ``_ELECTRON_FLOOR_LOG10`` it is clamped (no stable cluster forms).
    """
    factors, weights = efficiency_factors(eta, params.efficiency_sigma)  # (K, Q), (Q,)
    step = float(log10_m[1] - log10_m[0])
    top = float(log10_m[-1]) + float(np.log10(np.max(eta[:, None] * factors)))
    low = min(_ELECTRON_FLOOR_LOG10, top - 2.0 * step)
    count = max(math.ceil((top - low) / step) + 1, 2)
    log10_e = low + step * np.arange(count)
    with np.errstate(over="ignore"):  # inf electrons raise FloatingPointError in the chain
        chain = _distributions(10.0**log10_e, t, params, quadrature, sizes)  # (N_e, cap+1)
    electron_table = LatentTable(log10_m=log10_e, probabilities=chain[None], exposure_time_s=t)
    out = np.empty((eta.shape[0], log10_m.shape[0], chain.shape[-1]))
    for c in range(eta.shape[0]):
        with np.errstate(over="ignore"):
            electrons = (eta[c] * 10.0**log10_m)[:, None] * factors[c][None, :]  # (N_m, Q)
        p = electron_table.lookup(electrons, 0)  # (N_m, Q, cap+1)
        out[c] = np.einsum("nqk,q->nk", p, weights)
    out[..., 1] = 0.0
    out = np.clip(out, 0.0, None)
    return np.ascontiguousarray(out / out.sum(axis=-1, keepdims=True))
