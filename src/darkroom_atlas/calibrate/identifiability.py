"""Identifiability of the calibration parameters (spec D1 7.5).

:func:`weighted_svd` gives the singular values and right singular vectors of the weighted
Jacobian ``W^{1/2} J`` with ``W = diag(1 / sigma^2)``. Spec D1 7.5 runs it on the data residuals
only, in transform space, block by block. :func:`loose_parameters` applies the 7.5 rule to it,
:func:`prior_dominated` the prior-dominance rule, and :func:`profile_likelihood` profiles one
parameter on the data residuals with the rest of its block re-optimised (Raue et al. 2009).
"""

import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any

import numpy as np

if TYPE_CHECKING:
    from darkroom_atlas.calibrate.parameters import ParameterSpec
    from darkroom_atlas.data.library import Library
    from darkroom_atlas.pipeline import RunContext

__all__ = [
    "ProfileResult",
    "loose_parameters",
    "prior_dominated",
    "profile_likelihood",
    "weighted_svd",
]


def weighted_svd(jacobian: np.ndarray, sigma: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Singular values and right singular vectors of ``jacobian / sigma[:, None]``.

    ``jacobian`` has shape ``(n_residuals, n_parameters)``, holding the derivatives of the
    *unweighted* residuals with respect to the transformed parameters. ``sigma`` has shape
    ``(n_residuals,)``, holding each residual's standard deviation (finite and positive).
    The result is ``(s, V)``. ``s`` has ``n_parameters`` values in decreasing order. The columns
    of ``V`` (shape ``(n_parameters, n_parameters)``, orthonormal) are the matching right
    singular vectors. With fewer residuals than parameters, ``s`` is padded with zeros and ``V``
    holds the null directions too, so that every unconstrained direction of a block appears with
    singular value 0 for the spec D1 7.5 rule. The sign of each vector is arbitrary, as in
    :func:`numpy.linalg.svd`.
    """
    j = np.asarray(jacobian, dtype=np.float64)
    s = np.asarray(sigma, dtype=np.float64)
    if j.ndim != 2 or j.shape[0] == 0 or j.shape[1] == 0:
        raise ValueError(f"jacobian must be a non-empty 2-D array, got shape {j.shape}")
    if s.shape != (j.shape[0],):
        raise ValueError(f"sigma must have shape ({j.shape[0]},), got {s.shape}")
    if not np.all(np.isfinite(j)):
        raise ValueError("jacobian must be finite")
    if not (np.all(np.isfinite(s)) and np.all(s > 0.0)):
        raise ValueError("sigma must be finite and positive")
    n_residuals, n_parameters = j.shape
    # A full U is only needed (and only cheap) when it is n_residuals x n_residuals with
    # n_residuals < n_parameters; then full_matrices=True gives the null rows of V^T.
    wide = n_residuals < n_parameters
    _, values, vt = np.linalg.svd(j / s[:, None], full_matrices=wide)
    if wide:
        values = np.concatenate([values, np.zeros(n_parameters - n_residuals)])
    return values, vt.T.copy()


# --------------------------------------------------------------------------------------
# Prior dominance and profile likelihood (spec D1 7.5)
# --------------------------------------------------------------------------------------

LOOSE_SINGULAR_RATIO = 1e-3
"""Singular value relative to the largest below which a direction is loose (spec D1 7.5)."""
LOOSE_COMPONENT = 0.3
"""Component of a loose direction above which a parameter is loose (spec D1 7.5)."""
PRIOR_DOMINATED_RATIO = 0.5
"""sigma_data > 0.5 tau_prior marks a parameter prior dominated (spec D1 7.5)."""
PROFILE_DELTA_CHI2 = 3.84
"""Delta chi2 of the 95 % profile interval (spec D1 7.5)."""
PROFILE_FLAT_DELTA_CHI2 = 1.0
"""A side whose Delta chi2 stays below 1 inside the box is practically flat (spec D1 7.5)."""
PROFILE_NORMAL_HALF_WIDTH = 3.0
"""Grid half-width in prior taus for a normal prior without a box (choice; spec D1 7.5 gives
only the box)."""
_INTERIOR = 1e-6  # fraction kept off a bound where the transform diverges (logit at 0 or 1)


def prior_dominated(spec: "ParameterSpec", sigma_data_transformed: float) -> bool:
    """``sigma_data > 0.5 tau_prior`` (spec D1 7.5); never for a box prior (infinite tau)."""
    sigma = float(sigma_data_transformed)
    if math.isnan(sigma):
        raise ValueError("sigma_data_transformed must not be NaN")
    if not math.isfinite(spec.prior_tau):
        return False
    return sigma > PRIOR_DOMINATED_RATIO * spec.prior_tau


def loose_parameters(singular_values: np.ndarray, vectors: np.ndarray) -> np.ndarray:
    """Boolean mask of the parameters with a component > 0.3 in a direction whose singular
    value is below 1e-3 of the largest (spec D1 7.5)."""
    s = np.asarray(singular_values, dtype=np.float64)
    v = np.asarray(vectors, dtype=np.float64)
    top = float(np.max(s)) if s.size else 0.0
    weak = s <= LOOSE_SINGULAR_RATIO * top if top > 0.0 else np.ones(s.size, dtype=bool)
    if not np.any(weak):
        return np.zeros(v.shape[0], dtype=bool)
    return np.any(np.abs(v[:, weak]) > LOOSE_COMPONENT, axis=1)


@dataclass(frozen=True, eq=False)
class ProfileResult:
    """Profile likelihood of one parameter (spec D1 7.5).

    ``grid`` in the parameter's own unit; ``chi2`` the data chi2 (``include_prior=False``)
    after re-optimising the rest of the block, the other block fixed. ``delta_chi2`` is
    ``(chi2 - chi2_min) / s2``. ``interval`` (own unit) when both sides cross 3.84;
    ``identifiable`` is False when a side stays below 1 inside the box.
    """

    grid: np.ndarray
    chi2: np.ndarray
    interval: tuple[float, float] | None
    identifiable: bool
    value: float = math.nan
    chi2_min: float = math.nan
    s2: float = 1.0
    delta_chi2: np.ndarray = field(default_factory=lambda: np.zeros(0))


def _profile_grid(spec: "ParameterSpec", points: int) -> np.ndarray:
    """``points`` values in the prior box, evenly spaced in transform space where it is
    finite, in the own unit otherwise (spec D1 7.5)."""
    from darkroom_atlas.calibrate.parameters import from_theta, theta_bounds

    lo_t, hi_t = (float(b[0]) for b in theta_bounds([spec]))
    if math.isfinite(lo_t) and math.isfinite(hi_t):
        t = np.linspace(lo_t, hi_t, points)
        return np.array([from_theta([spec], np.array([v]))[spec.name] for v in t])
    lo, hi = spec.lower, spec.upper
    if not (math.isfinite(lo) and math.isfinite(hi)):
        half = PROFILE_NORMAL_HALF_WIDTH * spec.prior_tau
        lo, hi = spec.prior_mu - half, spec.prior_mu + half  # linear: mu is in the own unit
    pad = _INTERIOR * (hi - lo)
    return np.linspace(lo + pad, hi - pad, points)


def _side(values: np.ndarray, delta: np.ndarray, centre: float, sign: int) -> tuple[float, bool]:
    """(crossing of 3.84 or NaN, flat) walking from ``centre`` in direction ``sign``."""
    order = np.argsort(sign * values)
    xs, ds = values[order], delta[order]
    keep = sign * (xs - centre) > 0.0
    xs, ds = xs[keep], ds[keep]
    if xs.size == 0:
        return math.nan, False  # the box bound itself is the limit
    flat = bool(np.all(ds < PROFILE_FLAT_DELTA_CHI2))
    prev_x, prev_d = centre, 0.0
    for x, d in zip(xs, ds, strict=True):
        if d >= PROFILE_DELTA_CHI2:
            f = (PROFILE_DELTA_CHI2 - prev_d) / (d - prev_d) if d != prev_d else 0.0
            return float(prev_x + f * (x - prev_x)), flat
        prev_x, prev_d = x, d
    return math.nan, flat


def profile_likelihood(
    spec: "ParameterSpec",
    specs: Sequence["ParameterSpec"],
    library: "Library",
    ctx: "RunContext",
    *,
    points: int = 8,
    observations: Sequence[Any] | None = None,
    simulator: Any = None,
    s2: float | None = None,
    max_nfev: int = 20,
    workers: int = 1,
) -> ProfileResult:
    """Profile likelihood of ``spec`` within its block ``specs`` (spec D1 7.5).

    ``library`` is the stage E fixed point (the other block stays there). At each of
    ``points`` grid values in the prior box the rest of ``specs`` is re-optimised on the data
    residuals (TRF, at most ``max_nfev`` evaluations, from the fixed point). ``s2`` defaults
    to ``chi2 / (N_eff - p)`` at the fixed point (spec D1 7.8; 1 when N_eff <= p).
    ``observations`` default to the training observations of the spec's stage.
    """
    from scipy.optimize import least_squares

    from darkroom_atlas.calibrate.objective import (
        Objective,
        stage_observations,
        training_root,
    )
    from darkroom_atlas.calibrate.parameters import (
        CALIBRATION_PREFIX,
        LibraryOverlay,
        current_values,
        to_theta,
    )

    if isinstance(points, bool) or not isinstance(points, int) or points < 2:
        raise ValueError(f"points must be an integer >= 2, got {points!r}")
    specs = list(specs)
    names = [s.name for s in specs]
    if spec.name not in names:
        raise ValueError(f"{spec.name} is not in specs")
    if observations is None:
        from darkroom_atlas.validate.reference import training_observations

        stage = {"A": "A", "B": "B", "F": "C", "C": "D"}[spec.block]
        films = None
        if spec.block in ("B", "F"):
            if spec.name.startswith(CALIBRATION_PREFIX):
                films = [spec.name[len(CALIBRATION_PREFIX) :].rpartition("/")[0]]
            else:
                films = ["/".join(spec.name.partition(":")[0].split("/")[1:])]
        obs_all = training_observations(training_root(library))
        observations = (
            stage_observations(obs_all, stage, films=films)
            if films
            else stage_observations(obs_all, stage)
        )
    full = Objective(
        specs, observations, library, ctx, include_prior=False, simulator=simulator, workers=workers
    )
    values = current_values(library, specs)
    value = float(values[spec.name])
    chi2_fp = full.evaluate(to_theta(specs, values)).chi2_data
    p = len(specs)
    if s2 is None:
        n_eff = full.n_effective
        s2 = chi2_fp / (n_eff - p) if n_eff > p and chi2_fp > 0.0 else 1.0
    if not (math.isfinite(s2) and s2 > 0.0):
        raise ValueError(f"s2 must be finite and positive, got {s2!r}")
    others = [s for s in specs if s.name != spec.name]
    grid = _profile_grid(spec, points)
    chi2 = np.empty(grid.size)
    for k, g in enumerate(grid):
        fixed = LibraryOverlay(library, {spec.name: float(g)})
        if not others:
            obj = Objective(
                [spec], observations, library, ctx, include_prior=False, simulator=simulator
            )
            chi2[k] = obj.evaluate(to_theta([spec], {spec.name: float(g)})).chi2_data
            continue
        obj = Objective(
            others,
            observations,
            fixed,
            ctx,
            include_prior=False,
            simulator=simulator,
            workers=workers,
        )
        x0 = to_theta(others, {s.name: values[s.name] for s in others})
        res = least_squares(
            obj,
            x0,
            jac=obj.jacobian,
            bounds=(obj.lower, obj.upper),
            method="trf",
            x_scale="jac",
            loss="linear",
            max_nfev=max_nfev,
        )
        chi2[k] = obj.evaluate(res.x).chi2_data
    chi2_min = float(min(chi2_fp, float(np.min(chi2))))
    delta = (chi2 - chi2_min) / s2
    lo, flat_lo = _side(grid, delta, value, -1)
    hi, flat_hi = _side(grid, delta, value, +1)
    interval = (lo, hi) if math.isfinite(lo) and math.isfinite(hi) else None
    return ProfileResult(
        grid=grid,
        chi2=chi2,
        interval=interval,
        identifiable=not (flat_lo or flat_hi),
        value=value,
        chi2_min=chi2_min,
        s2=float(s2),
        delta_chi2=delta,
    )
