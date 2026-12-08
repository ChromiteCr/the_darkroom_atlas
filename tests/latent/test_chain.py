"""Latent-image chain: limits and design-time checks (spec D1 2.2.9, 12.1-12.3)."""

import dataclasses
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.interpolate import BSpline
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.special import gammainc, ndtr
from scipy.stats import poisson

from darkroom_atlas.data.library import Library
from darkroom_atlas.latent import ChainParams, cluster_distribution, generator
from darkroom_atlas.latent.chain import (
    EFFICIENCY_NODES,
    SIZE_OCTAVES,
    _site_occupancy,
    _site_saturation,
    efficiency_factors,
    size_node_ratios,
    size_node_weights,
)

FIXTURES = Path(__file__).resolve().parents[1] / "fixtures" / "library"


def _params(**overrides) -> ChainParams:
    values = {
        "efficiency": 0.5,
        "efficiency_size_exponent": 0.0,
        "tau0_median_s": 0.3,
        "tau0_sigma_ln": 1.0,
        "ionic_time_s": 1e-5,
        "competing_sites": 3.0,
        "hole_attack": 0.0,
        "cluster_cap": 5,
    }
    values.update(overrides)
    return ChainParams(**values)


def _fold_states(p_states: np.ndarray, cap: int) -> np.ndarray:
    """Fold a 36-state vector to n = max(k1, k2) with n = 1 merged into n = 0."""
    size = np.maximum.outer(np.arange(cap + 1), np.arange(cap + 1)).ravel()
    p = np.bincount(size, weights=p_states, minlength=cap + 1)
    p[0] += p[1]
    p[1] = 0.0
    return p


# Toy population of spec D1 12.2: log-normal ECD classes, absorption cross-section
# proportional to d**1.5, criterion number-weighted P(n >= 3), eta = 0.5. The spec does not
# give the size distribution; d50 = 1 um, sigma_d = 0.4, K = 6 (+-3 sigma, equal ln d widths)
# reproduces its tables to about 0.01 stop.
_T_EDGES = np.linspace(-3.0, 3.0, 7)
_CDF = ndtr(_T_EDGES)
_TOY_FRACTION = np.diff(_CDF) / (_CDF[-1] - _CDF[0])
_TOY_ECD = np.exp(0.4 * 0.5 * (_T_EDGES[:-1] + _T_EDGES[1:]))
_REFERENCE_TIME_S = 1e-2  # stops are quoted relative to 1/100 s (spec D1 12.2)


def _toy_response(log_h: float, t: float, params: ChainParams) -> float:
    h = math.exp(log_h)
    total = 0.0
    for f, d in zip(_TOY_FRACTION, _TOY_ECD, strict=True):
        p = cluster_distribution(h * d**1.5, t, params, ecd_um=float(d))
        total += f * p[3:].sum()
    return total


def _toy_exposure(level: float, t: float, params: ChainParams) -> float:
    return brentq(
        lambda lh: _toy_response(lh, t, params) - level,
        math.log(1e-3),
        math.log(1e6),
        xtol=1e-12,
    )


def _toy_stops(level: float, t: float, params: ChainParams) -> float:
    reference = _toy_exposure(level, _REFERENCE_TIME_S, params)
    return (_toy_exposure(level, t, params) - reference) / math.log(2.0)


# --- generator -----------------------------------------------------------------------------


def test_generator_shape_and_columns():
    params = _params(hole_attack=0.2)
    q = generator(1e3, 0.05, params)
    assert q.shape == (36, 36)
    np.testing.assert_allclose(q.sum(axis=0), 0.0, atol=1e-9)
    off = q - np.diag(np.diag(q))
    assert np.all(off >= 0.0)


def test_generator_rates():
    params = _params(competing_sites=4.0, ionic_time_s=1e-4, hole_attack=0.1)
    nu, tau0 = 2e4, 0.02
    q = generator(nu, tau0, params)
    q1 = 1.0 / (1.0 + nu * 1e-4)
    q2 = (1.0 - q1) / 3.0
    n = 6

    def idx(k1, k2):
        return k1 * n + k2

    assert q[idx(1, 0), idx(0, 0)] == pytest.approx(nu * q1, rel=1e-14)
    assert q[idx(0, 1), idx(0, 0)] == pytest.approx(nu * q2, rel=1e-14)
    assert q[idx(0, 0), idx(1, 0)] == pytest.approx(1 / tau0 + 0.1 * nu, rel=1e-14)
    assert q[idx(2, 0), idx(1, 0)] == pytest.approx(nu * q1, rel=1e-14)
    # The capped site does not grow; lost electrons change nothing.
    assert q[idx(5, 0), idx(5, 0)] == pytest.approx(-nu * q2, rel=1e-14)
    assert q[idx(5, 5), idx(5, 5)] == 0.0


def test_generator_without_decay():
    q = generator(10.0, math.inf, _params(tau0_median_s=math.inf))
    assert q[0, 6] == 0.0  # (1, 0) -> (0, 0)
    assert np.all(np.isfinite(q))


@pytest.mark.parametrize(("nu", "tau0"), [(-1.0, 1.0), (math.nan, 1.0), (1.0, 0.0), (1.0, -1)])
def test_generator_rejects_bad_input(nu, tau0):
    with pytest.raises(ValueError, match="must be"):
        generator(nu, tau0, _params())


def test_matches_36_state_expm():
    """The factorised solution equals expm of the 36-state generator (spec D1 2.2.2)."""
    rng = np.random.default_rng(7)
    worst = 0.0
    for _ in range(100):
        params = _params(
            efficiency=rng.uniform(0.05, 1.0),
            tau0_median_s=10 ** rng.uniform(-1, 1),
            tau0_sigma_ln=0.0,
            ionic_time_s=10 ** rng.uniform(-7, -4),
            competing_sites=rng.uniform(2.0, 6.0),
            hole_attack=rng.uniform(0.0, 1.0),
        )
        t = 10 ** rng.uniform(-4, 1)
        m = 10 ** rng.uniform(-1, 1.5)
        nu = params.efficiency * m / t
        p_states = expm(generator(nu, params.tau0_median_s, params) * t)[:, 0]
        expected = _fold_states(p_states, 5)
        worst = max(worst, np.abs(cluster_distribution(m, t, params) - expected).max())
    assert worst <= 1e-12


# --- spec D1 2.2.9 -------------------------------------------------------------------------


def test_poisson_r_hit_limit():
    """Pure birth at rate eta nu: P(n >= r) is the Poisson tail of mean eta m (spec 12.1)."""
    params = _params(efficiency=0.7, tau0_median_s=math.inf, ionic_time_s=0.0, competing_sites=2.0)
    for m in (0.5, 3.0, 8.0, 20.0):
        for t in (1e-4, 1.0, 100.0):
            p = cluster_distribution(m, t, params)
            for r in range(2, 6):
                expected = poisson.sf(r - 1, 0.7 * m)
                assert abs(p[r:].sum() - expected) <= 1e-10, (m, t, r)


def test_probability_conservation():
    rng = np.random.default_rng(2026)
    for _ in range(200):
        params = _params(
            efficiency=rng.uniform(0.05, 1.0),
            efficiency_size_exponent=rng.uniform(-1.0, 1.0),
            tau0_median_s=10 ** rng.uniform(-2, 1),
            tau0_sigma_ln=rng.uniform(0.0, 4.0),
            ionic_time_s=10 ** rng.uniform(-7, -4),
            competing_sites=rng.uniform(2.0, 10.0),
            hole_attack=rng.uniform(0.0, 1.0),
            cluster_cap=int(rng.integers(2, 8)),
        )
        m = 10 ** rng.uniform(-6, 4)
        t = 10 ** rng.uniform(-5, 3)
        p = cluster_distribution(m, t, params, ecd_um=rng.uniform(0.2, 3.0))
        assert p.shape == (params.cluster_cap + 1,)
        assert abs(p.sum() - 1.0) <= 1e-12
        assert p[1] == 0.0
        assert np.all(p >= 0.0)


@pytest.mark.parametrize(("competing_sites", "hole_attack"), [(2.0, 0.0), (3.5, 0.0), (3.0, 0.4)])
def test_no_reciprocity_failure_without_decay_or_blocking(competing_sites, hole_attack):
    params = _params(
        tau0_median_s=math.inf,
        ionic_time_s=0.0,
        competing_sites=competing_sites,
        hole_attack=hole_attack,
    )
    for m in (0.1, 2.0, 15.0, 300.0):
        reference = cluster_distribution(m, 1.0, params)
        for t in np.logspace(-5, 3, 9):
            assert np.abs(cluster_distribution(m, t, params) - reference).max() <= 1e-10


def test_single_site_nucleation_formula():
    """Three-state chain 0 -> 1 -> 2 with 1 -> 0 decay; includes very stiff decay rates."""
    for tau0 in (1e-12, 1e-3, 0.3, 50.0):
        params = _params(
            efficiency=1.0,
            tau0_median_s=tau0,
            tau0_sigma_ln=0.0,
            ionic_time_s=0.0,
            competing_sites=2.0,
            cluster_cap=2,
        )
        for t in (1e-4, 1.0, 100.0):
            for m in (0.1, 3.0, 1e3):
                nu, d = m / t, 1.0 / tau0
                lam_minus = -(2 * nu + d + math.sqrt(d * d + 4 * nu * d)) / 2
                lam_plus = nu * nu / lam_minus
                survival = (
                    lam_plus * math.exp(lam_minus * t) - lam_minus * math.exp(lam_plus * t)
                ) / (lam_plus - lam_minus)
                p = cluster_distribution(m, t, params)
                assert p.shape == (3,)
                assert abs(p[2] - (1.0 - survival)) <= 1e-10, (tau0, t, m)


def test_lirf_raises_contrast():
    """Toy population, threshold criterion P(n >= 3): long exposures need more compensation at
    the higher criterion (spec 12.2: 2.46 vs 1.89).

    Under this threshold criterion that alone lowers contrast. On the film the failure moves
    the toe most, because developability grows with cluster size, and that is what raises
    contrast (spec 2.2.6). The name is kept because the spec and the notes cite it.
    """
    params = _params(tau0_median_s=0.3, tau0_sigma_ln=2.0, ionic_time_s=0.0, competing_sites=2.0)
    assert _toy_stops(0.4, 100.0, params) > _toy_stops(0.05, 100.0, params)


def test_hirf_asymptote():
    """For nu tau_i -> 1e4 the rate saturates at 1/(S_eff - 1): 1 stop for S_eff = 3."""
    t, eta = 1.0, 0.5
    reciprocal = _params(
        efficiency=eta, tau0_median_s=math.inf, ionic_time_s=0.0, competing_sites=3.0
    )

    def solve(params):
        return math.exp(
            brentq(
                lambda lm: cluster_distribution(math.exp(lm), t, params)[2:].sum() - 0.5,
                math.log(1e-2),
                math.log(1e3),
                xtol=1e-13,
            )
        )

    m_reciprocal = solve(reciprocal)
    nu_at_solution = eta * 2.0 * m_reciprocal / t
    blocked = _params(
        efficiency=eta,
        tau0_median_s=math.inf,
        ionic_time_s=1e4 / nu_at_solution,
        competing_sites=3.0,
    )
    stops = math.log2(solve(blocked) / m_reciprocal)
    assert stops == pytest.approx(1.0, abs=0.02)


def test_hirf_lowers_contrast():
    """Short exposures need more compensation at higher criteria (spec 12.3: 0.37 vs 0.21)."""
    params = _params(tau0_median_s=0.074, tau0_sigma_ln=1.12, ionic_time_s=1e-5)
    assert _toy_stops(0.4, 1e-4, params) > _toy_stops(0.1, 1e-4, params)


@pytest.mark.xfail(
    strict=True,
    reason=(
        "spec D1 2.2.9: 9-node Gauss-Hermite is not within 1e-5 of 21 nodes for sigma_tau <= 4."
        " Measured max |dp| over m in [1e-6, 1e4], tau0 in {0.01, 0.3, 3} s, t in 1e-5..1e3 s:"
        " 1.4e-4 (sigma 1), 5.9e-3 (sigma 2), 2.0e-2 (sigma 3), 3.5e-2 (sigma 4); only"
        " sigma = 0.5 passes. 21 nodes is itself 9.4e-3 from converged at sigma 4. The decay"
        " transition is ~1/sigma wide in x."
    ),
)
def test_gauss_hermite_converged():
    grid = np.logspace(-6, 4, 201)
    worst = 0.0
    for sigma in (0.5, 1.0, 2.0, 3.0, 4.0):
        for tau0 in (0.01, 0.3, 3.0):
            for t in (1e-5, 1e-2, 1.0, 100.0, 1e3):
                params = _params(tau0_median_s=tau0, tau0_sigma_ln=sigma)
                for m in grid[::5]:
                    a = cluster_distribution(m, t, params, quadrature=9)
                    b = cluster_distribution(m, t, params, quadrature=21)
                    worst = max(worst, np.abs(a - b).max())
    assert worst <= 1e-5


def test_gauss_hermite_converged_small_spread():
    """The part of the convergence criterion that holds: sigma_tau = 0.5."""
    grid = np.logspace(-6, 4, 41)
    for tau0 in (0.01, 0.3, 3.0):
        for t in (1e-5, 1e-2, 1.0, 100.0, 1e3):
            params = _params(tau0_median_s=tau0, tau0_sigma_ln=0.5)
            for m in grid:
                a = cluster_distribution(m, t, params, quadrature=9)
                b = cluster_distribution(m, t, params, quadrature=21)
                assert np.abs(a - b).max() <= 1e-5


# --- design-time tables (spec D1 12.2, 12.3) -----------------------------------------------


@pytest.mark.parametrize(
    ("sigma", "level", "expected"),
    [
        (0.0, 0.05, (0.31, 1.22, 2.56, 4.10)),
        (2.0, 0.05, (0.35, 0.93, 1.89, 3.21)),
        (2.0, 0.4, (0.45, 1.22, 2.46, 3.98)),
        (3.0, 0.05, (0.35, 0.80, 1.47, 2.53)),
    ],
)
def test_lirf_design_table(sigma, level, expected):
    """Spec D1 12.2 with the toy population above (two sites, no loss, no blocking)."""
    params = _params(tau0_median_s=0.3, tau0_sigma_ln=sigma, ionic_time_s=0.0, competing_sites=2.0)
    stops = [_toy_stops(level, t, params) for t in (1.0, 10.0, 100.0, 1000.0)]
    np.testing.assert_allclose(stops, expected, atol=0.05)


def test_trap_depth_spread_flattens_lirf():
    """A single tau0 gives ~1.3-1.5 stops per decade over 10-1000 s; sigma_tau flattens it."""

    def slope(sigma):
        params = _params(
            tau0_median_s=0.3, tau0_sigma_ln=sigma, ionic_time_s=0.0, competing_sites=2.0
        )
        return (_toy_stops(0.05, 1000.0, params) - _toy_stops(0.05, 10.0, params)) / 2.0

    single, spread2, spread3 = slope(0.0), slope(2.0), slope(3.0)
    assert 1.3 <= single <= 1.5
    assert spread3 < spread2 < single


@pytest.mark.parametrize(
    ("competing_sites", "ionic_time_s", "expected"),
    [
        (2.0, 3e-6, ((0.43, 0.45), (0.04, 0.09), (-0.02, None))),
        (2.0, 1e-5, ((0.43, 0.32), (0.19, 0.29), (0.0, None))),
        (3.0, 1e-5, ((1.14, 1.13), (0.21, 0.37), (0.0, None))),
        (3.0, 3e-5, ((1.10, 1.05), (0.66, 0.90), (0.04, None))),
        (5.0, 1e-5, ((1.88, 1.99), (0.21, 0.40), (0.0, None))),
    ],
)
def test_hirf_design_table(competing_sites, ionic_time_s, expected):
    """Spec D1 12.3: criterion 0.1 (and 0.4) at 1/100 000, 1/10 000 and 1/1000 s."""
    params = _params(
        tau0_median_s=0.074,
        tau0_sigma_ln=1.12,
        ionic_time_s=ionic_time_s,
        competing_sites=competing_sites,
    )
    for t, (low, high) in zip((1e-5, 1e-4, 1e-3), expected, strict=True):
        assert _toy_stops(0.1, t, params) == pytest.approx(low, abs=0.05)
        if high is not None:
            assert _toy_stops(0.4, t, params) == pytest.approx(high, abs=0.05)


# --- parameters and input checks -----------------------------------------------------------


def test_from_layer_fixture_film():
    material = Library(FIXTURES).material("test/bw-mechanistic")
    (layer,) = material.emulsion_layers
    params = ChainParams.from_layer(layer)
    assert params == ChainParams(
        efficiency=0.3,
        efficiency_size_exponent=0.0,
        tau0_median_s=0.3,
        tau0_sigma_ln=1.0,
        ionic_time_s=1e-5,
        competing_sites=3.0,
        hole_attack=0.0,
        cluster_cap=5,
    )
    assert params.states == 36


def test_from_layer_requires_latent():
    material = Library(FIXTURES).material("test/bw-mechanistic")
    (layer,) = material.emulsion_layers
    with pytest.raises(ValueError, match="latent parameters are required"):
        ChainParams.from_layer(layer.model_copy(update={"latent": None}))


@pytest.mark.parametrize(
    ("overrides", "match"),
    [
        ({"efficiency": 0.0}, "efficiency"),
        ({"efficiency": math.nan}, "efficiency"),
        ({"efficiency_size_exponent": math.inf}, "efficiency_size_exponent"),
        ({"tau0_median_s": 0.0}, "tau0_median_s"),
        ({"tau0_median_s": math.nan}, "tau0_median_s"),
        ({"tau0_sigma_ln": -0.1}, "tau0_sigma_ln"),
        ({"ionic_time_s": -1e-6}, "ionic_time_s"),
        ({"competing_sites": 1.5}, "competing_sites"),
        ({"hole_attack": -0.1}, "hole_attack"),
        ({"efficiency_sigma": -0.1}, "efficiency_sigma"),
        ({"efficiency_sigma": math.inf}, "efficiency_sigma"),
        ({"cluster_cap": 1}, "cluster_cap"),
        ({"cluster_cap": 2.0}, "cluster_cap"),
        ({"cluster_cap": True}, "cluster_cap"),
    ],
)
def test_chain_params_validation(overrides, match):
    with pytest.raises(ValueError, match=match):
        _params(**overrides)


@pytest.mark.parametrize(
    ("args", "kwargs", "match"),
    [
        ((-1.0, 1.0), {}, "mean_photons"),
        ((math.nan, 1.0), {}, "mean_photons"),
        ((1.0, 0.0), {}, "exposure_time_s"),
        ((1.0, math.inf), {}, "exposure_time_s"),
        ((1.0, 1.0), {"ecd_um": 0.0}, "ecd_um"),
        ((1.0, 1.0), {"quadrature": 0}, "quadrature"),
        ((1.0, 1.0), {"quadrature": 9.0}, "quadrature"),
    ],
)
def test_cluster_distribution_rejects_bad_input(args, kwargs, match):
    with pytest.raises(ValueError, match=match):
        cluster_distribution(*args, _params(), **kwargs)


@pytest.mark.parametrize(
    ("mean_photons", "exposure_time_s", "overrides"),
    [
        (5.0, 1.0, {"tau0_median_s": 1e-320}),  # t / tau0 overflows
        (1e308, 1.0, {"efficiency": 1.0, "efficiency_size_exponent": 0.0, "hole_attack": 4.0}),
        (1e308, 1e-300, {"efficiency": 1.0, "ionic_time_s": 0.0}),
    ],
)
def test_rate_overflow_raises(mean_photons, exposure_time_s, overrides):
    """Overflowing rates raise instead of looping on a saturated squaring count."""
    with pytest.raises(FloatingPointError, match="overflow"):
        cluster_distribution(mean_photons, exposure_time_s, _params(**overrides), ecd_um=4.0)


def test_zero_exposure_is_empty():
    p = cluster_distribution(0.0, 1.0, _params())
    np.testing.assert_array_equal(p, [1.0, 0.0, 0.0, 0.0, 0.0, 0.0])


def test_efficiency_size_exponent():
    """eta_c = eta_0 (d_c / 1 um)**xi: doubling d with xi = 1 equals doubling m."""
    params = _params(efficiency_size_exponent=1.0, tau0_median_s=math.inf, ionic_time_s=0.0)
    np.testing.assert_allclose(
        cluster_distribution(2.0, 1.0, params, ecd_um=2.0),
        cluster_distribution(4.0, 1.0, params, ecd_um=1.0),
        rtol=0,
        atol=1e-14,
    )


# --- grain-to-grain efficiency spread (docs/physics.md 4.3) -----------------------------------


def test_efficiency_factors_without_spread():
    factors, weights = efficiency_factors(np.array([0.3, 0.9]), 0.0)
    assert factors.shape == (2, 1)
    assert np.all(factors == 1.0)
    assert weights.tolist() == [1.0]


@pytest.mark.parametrize("sigma", [0.3, 1.0, 1.5, 2.0])
def test_efficiency_factors_are_log_normal_with_unit_mean(sigma):
    """ln of the per-grain factor on eta_c m is normal; the class mean is kept exactly."""
    eta = np.array([0.02, 0.5, 0.97, 1.4])  # eta_c > 1 is reachable through the size exponent
    factors, weights = efficiency_factors(eta, sigma)
    assert factors.shape == (4, EFFICIENCY_NODES)
    assert weights.shape == (EFFICIENCY_NODES,)
    assert weights.sum() == pytest.approx(1.0, abs=1e-14)
    assert np.all(np.isfinite(factors)) and np.all(factors > 0.0)
    np.testing.assert_allclose(factors @ weights, 1.0, rtol=1e-14)
    z = np.log(factors)
    mean = z @ weights
    std = np.sqrt(((z - mean[:, None]) ** 2) @ weights)
    np.testing.assert_allclose(std, sigma, rtol=1e-6)
    # Median exp(-sigma^2/2), up to the renormalisation of the cut grid (P(Z > 6 - sigma)).
    np.testing.assert_allclose(mean, -0.5 * sigma * sigma, rtol=0, atol=1e-4)
    # Single grains sit above the class mean only because others sit below.
    assert factors.max() > 1.0 > factors.min()


def test_efficiency_factors_do_not_depend_on_eta():
    factors, _ = efficiency_factors(np.array([1e-6, 0.4, 1.0, 2.5]), 1.2)
    np.testing.assert_array_equal(factors, np.broadcast_to(factors[0], factors.shape))


@pytest.mark.parametrize(
    ("eta", "sigma"), [(0.3, -0.1), (0.3, math.nan), (0.0, 1.0), (-0.2, 1.0), (math.inf, 1.0)]
)
def test_efficiency_factors_reject_bad_input(eta, sigma):
    with pytest.raises(ValueError, match="efficienc"):
        efficiency_factors(eta, sigma)


@pytest.mark.parametrize("sigma", [1.5, 2.0])
@pytest.mark.parametrize("m", [3.0, 60.0, 2000.0])
def test_efficiency_spread_matches_independent_integration(m, sigma):
    """The 97-node rule against a dense integration of single-efficiency chains.

    The reference is the uncut log-normal; the rule cuts at 6 standard deviations and
    rescales to mean 1, which moves the electron counts by about P(Z > 6 - sigma)
    (3e-6 at 1.5, 3e-5 at 2.0).
    """
    base = _params(efficiency=0.1, tau0_median_s=0.3, tau0_sigma_ln=1.0)
    spread = dataclasses.replace(base, efficiency_sigma=sigma)
    z = np.linspace(-9.0, 9.0, 721)
    w = np.exp(-0.5 * z * z)
    w /= w.sum()
    etas = 0.1 * np.exp(sigma * z - 0.5 * sigma * sigma)
    reference = np.zeros(base.cluster_cap + 1)
    for eta, weight in zip(etas, w, strict=True):
        one = dataclasses.replace(base, efficiency=float(eta))
        reference += weight * cluster_distribution(m, 0.02, one)
    result = cluster_distribution(m, 0.02, spread)
    assert result[1] == 0.0
    assert result.sum() == pytest.approx(1.0, abs=1e-13)
    assert np.abs(result - reference).max() < {1.5: 2e-6, 2.0: 2e-5}[sigma]


def test_efficiency_spread_widens_the_response():
    """The exposure range between 10 % and 90 % of grains with a stable centre grows."""
    base = _params(efficiency=0.2, tau0_median_s=math.inf, ionic_time_s=0.0)
    u = np.linspace(-1.0, 6.0, 281)

    def width(sigma: float) -> float:
        params = dataclasses.replace(base, efficiency_sigma=sigma)
        stable = np.array([cluster_distribution(10.0**x, 0.02, params)[2:].sum() for x in u])
        assert np.all(np.diff(stable) >= -1e-12)
        return float(np.interp(0.9, stable, u) - np.interp(0.1, stable, u))

    widths = [width(s) for s in (0.0, 1.0, 2.0)]
    assert widths[0] < widths[1] < widths[2]
    assert widths[2] > widths[0] + 1.2  # measured 0.87 -> 1.42 -> 2.40 decades of exposure


def test_from_layer_reads_efficiency_sigma():
    material = Library(FIXTURES).material("test/bw-mechanistic")
    (layer,) = material.emulsion_layers
    assert ChainParams.from_layer(layer).efficiency_sigma == 0.0
    sigma = layer.latent.efficiency.model_copy(update={"value": 1.25})
    latent = layer.latent.model_copy(update={"efficiency_sigma": sigma})
    params = ChainParams.from_layer(layer.model_copy(update={"latent": latent}))
    assert params.efficiency_sigma == 1.25


# --- sizes of the clusters at the cap (docs/physics.md 4.3) -------------------------------

_SIZE_NODES = SIZE_OCTAVES + 3


def _ceiling(ratio):
    """Size ratio after the smooth ceiling at the last node (chain._size_columns)."""
    x = np.asarray(ratio, dtype=np.float64) - 1.0
    return 1.0 + x / np.sqrt(1.0 + (x / (2.0**SIZE_OCTAVES - 1.0)) ** 2)


def test_size_node_ratios():
    ratios = size_node_ratios()
    m = SIZE_OCTAVES
    expected = 2.0 ** np.array([0.0, 1.0 / 3.0, *range(1, m), m - 1.0 / 3.0, m])
    assert ratios.shape == (_SIZE_NODES,)
    np.testing.assert_allclose(ratios, expected, rtol=1e-14)
    assert not ratios.flags.writeable


def test_size_node_weights_are_a_partition_with_the_right_mean():
    y_max = SIZE_OCTAVES * math.log(2.0)
    y = np.linspace(0.0, y_max, 1001)
    w = size_node_weights(y)
    assert w.shape == (1001, _SIZE_NODES)
    assert w.min() >= 0.0
    np.testing.assert_allclose(w.sum(axis=-1), 1.0, rtol=0, atol=1e-14)
    # The mean of ln(size ratio) over the nodes is the argument itself.
    np.testing.assert_allclose(w @ np.log(size_node_ratios()), y, rtol=0, atol=1e-13)
    first = np.eye(_SIZE_NODES)[0]
    last = np.eye(_SIZE_NODES)[-1]
    np.testing.assert_allclose(size_node_weights(0.0), first, rtol=0, atol=1e-15)
    np.testing.assert_allclose(size_node_weights(y_max), last, rtol=0, atol=1e-15)
    # Outside the node range the argument is clamped.
    np.testing.assert_array_equal(size_node_weights(-1.0), size_node_weights(0.0))
    np.testing.assert_array_equal(size_node_weights(y_max + 3.0), size_node_weights(y_max))
    assert size_node_weights(np.zeros((2, 3))).shape == (2, 3, _SIZE_NODES)


def test_size_node_weights_are_clamped_cubic_b_splines():
    step = math.log(2.0)
    knots = np.concatenate(
        [np.zeros(3), step * np.arange(SIZE_OCTAVES + 1), np.full(3, SIZE_OCTAVES * step)]
    )
    y = np.linspace(0.0, SIZE_OCTAVES * step, 777)
    reference = BSpline.design_matrix(y, knots, 3).toarray()
    np.testing.assert_allclose(size_node_weights(y), reference, rtol=0, atol=1e-13)


def test_size_node_weights_reject_nan():
    with pytest.raises(ValueError, match="finite"):
        size_node_weights(np.array([0.1, np.nan]))


@pytest.mark.parametrize("birth", [0.3, 4.0, 40.0, 2500.0, 3e5])
def test_site_saturation_without_decay(birth):
    """No decay: the cap is reached after an Erlang(cap) time, in closed form."""
    cap = 5
    occupancy, saturated = _site_saturation(np.array([birth]), np.array([0.0]), cap)
    np.testing.assert_allclose(
        occupancy, _site_occupancy(np.array([birth]), np.array([0.0]), cap), rtol=1e-12
    )
    expected = gammainc(cap, birth) - cap / birth * gammainc(cap + 1, birth)
    np.testing.assert_allclose(saturated[0], expected, rtol=1e-10)


@pytest.mark.parametrize(("birth", "decay"), [(4.0, 2.0), (40.0, 300.0), (12.0, 0.01)])
def test_site_saturation_matches_dense_expm(birth, decay):
    cap = 5
    a = np.zeros((cap + 2, cap + 2))  # last row integrates the occupancy of the cap
    for k in range(cap):
        a[k + 1, k] += birth
        a[k, k] -= birth
    a[0, 1] += decay
    a[1, 1] -= decay
    a[cap + 1, cap] = 1.0
    dense = expm(a)[:, 0]
    occupancy, saturated = _site_saturation(np.array([birth]), np.array([decay]), cap)
    np.testing.assert_allclose(occupancy[0], dense[: cap + 1], rtol=1e-9, atol=1e-15)
    np.testing.assert_allclose(saturated[0], dense[cap + 1], rtol=1e-9)


@pytest.mark.parametrize(("birth", "decay"), [(6.0, 0.5), (30.0, 80.0), (7.0, 1e12), (55.0, 1e4)])
def test_site_saturation_gives_the_mean_size_of_the_uncapped_chain(birth, decay):
    """E[(k - cap)+] of the chain without a cap equals birth times the time spent at the cap."""
    cap, big = 5, 160
    free = _site_occupancy(np.array([birth]), np.array([decay]), big)[0]
    excess = float(np.sum((np.arange(big + 1) - cap)[cap:] * free[cap:]))
    occupancy, saturated = _site_saturation(np.array([birth]), np.array([decay]), cap)
    np.testing.assert_allclose(occupancy[0, cap], free[cap:].sum(), rtol=1e-9)
    np.testing.assert_allclose(birth * saturated[0], excess, rtol=1e-8)
    assert 0.0 <= saturated[0] <= occupancy[0, cap] * (1.0 + 1e-12)


def test_site_saturation_shapes_and_overflow():
    occupancy, saturated = _site_saturation(np.full((2, 3), 9.0), np.array([0.0, 1.0, 5.0]), 4)
    assert occupancy.shape == (2, 3, 5)
    assert saturated.shape == (2, 3)
    with pytest.raises(FloatingPointError, match="overflow"):
        _site_saturation(np.array([np.inf]), np.array([0.0]), 5)


@pytest.mark.parametrize("m", [0.0, 0.5, 6.0, 40.0, 3000.0])
def test_sizes_leave_the_small_clusters_unchanged(m):
    params = _params()
    plain = cluster_distribution(m, 0.01, params)
    sized = cluster_distribution(m, 0.01, params, sizes=True)
    assert sized.shape == (5 + _SIZE_NODES,)
    assert sized.min() >= 0.0
    assert sized[1] == 0.0
    assert abs(sized.sum() - 1.0) <= 1e-12
    np.testing.assert_allclose(sized[:5], plain[:5], rtol=1e-11, atol=1e-300)
    np.testing.assert_allclose(sized[5:].sum(), plain[5], rtol=1e-11, atol=1e-300)


@pytest.mark.parametrize(("m", "t"), [(14.0, 1e-2), (60.0, 1.0), (900.0, 1e-4), (25.0, 30.0)])
def test_sizes_match_the_uncapped_two_site_chain(m, t):
    """Mean ln(size / cap) of the grains at the cap: the main site's cluster if it reached
    the cap, otherwise the competing site's, each at its conditional mean size."""
    params = _params(tau0_sigma_ln=0.0, efficiency=0.7)
    cap, big = 5, 1400
    electrons = 0.7 * m
    q1 = 1.0 / (1.0 + electrons / t * params.ionic_time_s)
    q2 = (1.0 - q1) / (params.competing_sites - 1.0)
    decay = t / params.tau0_median_s
    k = np.arange(big + 1)
    site1 = _site_occupancy(np.array([electrons * q1]), np.array([decay]), big)[0]
    site2 = _site_occupancy(np.array([electrons * q2]), np.array([decay]), big)[0]
    p1, p2 = site1[cap:].sum(), site2[cap:].sum()
    mean1 = (k[cap:] * site1[cap:]).sum() / p1
    mean2 = (k[cap:] * site2[cap:]).sum() / p2 if p2 > 0.0 else cap
    mass = np.array([p1, (1.0 - p1) * p2])
    expected = mass @ np.log(_ceiling(np.array([mean1, mean2]) / cap)) / mass.sum()

    sized = cluster_distribution(m, t, params, sizes=True)
    got = sized[cap:] @ np.log(size_node_ratios()) / sized[cap:].sum()
    np.testing.assert_allclose(sized[cap:].sum(), mass.sum(), rtol=1e-9)
    np.testing.assert_allclose(got, expected, rtol=1e-7)


def test_sizes_follow_the_electron_count_and_clamp():
    params = _params(tau0_median_s=math.inf, ionic_time_s=0.0, competing_sites=2.0, efficiency=1.0)
    log_ratios = np.log(size_node_ratios())
    k = np.arange(5)
    for m in (8.0, 20.0, 80.0, 320.0, 1000.0):
        sized = cluster_distribution(m, 1.0, params, sizes=True)
        mean = math.exp(float(sized[5:] @ log_ratios / sized[5:].sum()))
        # All electrons reach the main site and none is lost: the cluster size is Poisson
        # with mean m, here conditioned on having reached the cap.
        small = poisson.pmf(k, m)
        expected = (m - float(k @ small)) / (1.0 - float(small.sum()))
        np.testing.assert_allclose(mean, _ceiling(expected / 5.0), rtol=1e-9)
    # Far beyond the node range every grain sits on the last node.
    top = cluster_distribution(1e8, 1.0, params, sizes=True)
    np.testing.assert_allclose(top[-1], 1.0, rtol=0, atol=1e-6)
    assert top[5:].argmax() == _SIZE_NODES - 1


def test_sizes_with_efficiency_spread_are_the_average_over_the_grains():
    params = _params(efficiency=0.2, efficiency_sigma=1.5)
    m, t = 150.0, 1e-2
    factors, weights = efficiency_factors(0.2, 1.5)
    parts = [
        cluster_distribution(
            m, t, dataclasses.replace(params, efficiency=0.2 * f, efficiency_sigma=0.0), sizes=True
        )
        for f in factors
    ]
    expected = weights @ np.array(parts)
    got = cluster_distribution(m, t, params, sizes=True)
    np.testing.assert_allclose(got, expected / expected.sum(), rtol=1e-10, atol=1e-15)
