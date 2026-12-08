"""Simulation metrics (spec D1 6.6-6.9): real films from data/ with real developers.

At prior (uncalibrated) parameters Tri-X in D-76 reaches only ~0.013 net visual density, so
the tests use reachable targets (a few thousandths of a density) instead of the spec's
defaults (net 1.0 for granularity and MTF, 0.1/0.8 and 0.3/1.0 for reciprocity and spectral
sensitivity); the defaults themselves are unchanged.
"""

import dataclasses
import math

import numpy as np
import pytest

from darkroom_atlas.data.library import Library
from darkroom_atlas.emulsion.classes import size_classes
from darkroom_atlas.models.bw import PROFILE_CLASSES
from darkroom_atlas.optics.expose import uniform_exposure
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.units import photon_energy_j
from darkroom_atlas.validate import metrics as vm
from darkroom_atlas.validate import sensitometer as vs
from darkroom_atlas.validate.conditions import conditions_for

TRI_X = "kodak/tri-x-400"
LOW_NET = 0.004  # reachable net visual density at prior parameters (module docstring)


@pytest.fixture(scope="module")
def lib() -> Library:
    return Library()


@pytest.fixture(scope="module")
def ctx(lib: Library) -> RunContext:
    return RunContext(lib, profile="calibration", workers=1, memory_budget_gb=3.0)


@pytest.fixture(scope="module")
def d76(lib: Library):
    """Tri-X 35 mm, D-76 stock, large tank, developed 4 min (short for speed)."""
    (c,) = [
        c
        for c in conditions_for(TRI_X, lib, split="train")
        if c.source.endswith("char-35mm-d76-08min.csv")
    ]
    return dataclasses.replace(c, times_s=(240.0,))


# ---------------------------------------------------------------------------------------
# 6.6 RMS granularity
# ---------------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def small_patch(d76, ctx):
    return vm.rms_granularity(d76, ctx, net_density=LOW_NET, patch_um=960.0)


@pytest.mark.filterwarnings("ignore:rms_granularity")
def test_granularity_positive_and_repeatable(small_patch, d76, ctx):
    g = small_patch
    assert g.n_apertures == 20 * 20
    assert g.rms > 0.0 and g.expected_rms > 0.0
    assert g.standard_error == pytest.approx(g.rms / math.sqrt(2 * (g.n_apertures - 1)))
    assert g.net_density == pytest.approx(LOW_NET, rel=0.02)
    assert 0.0 <= g.b_ap and 0.0 <= g.truncated_fraction <= 1.0
    again = vm.rms_granularity(d76, ctx, net_density=LOW_NET, patch_um=960.0)
    assert again == g
    other = vm.rms_granularity(
        d76, dataclasses.replace(ctx, seed=1), net_density=LOW_NET, patch_um=960.0
    )
    assert other.rms != g.rms and other.expected_rms == g.expected_rms


def test_granularity_grows_with_density_at_low_density(d76, ctx):
    lo = vm.rms_granularity(d76, ctx, net_density=0.5 * LOW_NET, sample=False)
    hi = vm.rms_granularity(d76, ctx, net_density=LOW_NET, sample=False)
    assert math.isnan(lo.rms) and math.isnan(lo.standard_error)
    assert lo.n_apertures == 66 * 66
    assert 0.0 < lo.expected_rms < hi.expected_rms


@pytest.mark.xfail(
    strict=True,
    reason=(
        "at prior parameters and net density 0.004 about 41 % of the statistical-mode pixels "
        "are truncated to [0, 1], so the sampled G_rms (1.09) is far below G_exp (1.62)"
    ),
)
@pytest.mark.filterwarnings("ignore:rms_granularity")
def test_granularity_expected_vs_sampled(d76, ctx):
    g = vm.rms_granularity(d76, ctx, net_density=LOW_NET)
    assert g.n_apertures == 4356
    assert abs(g.rms - g.expected_rms) <= 3.0 * g.standard_error


def test_granularity_nan_when_unreachable(d76, ctx):
    g = vm.rms_granularity(d76, ctx, net_density=5.0)
    assert math.isnan(g.rms) and math.isnan(g.expected_rms) and math.isnan(g.net_density)


def test_granularity_rejects_bad_input(d76, ctx):
    for kw in (
        {"net_density": 0.0},
        {"net_density": math.nan},
        {"aperture_um": -1.0},
        {"aperture_um": 5000.0},
        {"aperture_um": 4.0},
        {"patch_um": 0.0},
        {"pitch_um": math.inf},
        {"net_density": True},
    ):
        with pytest.raises(ValueError):
            vm.rms_granularity(d76, ctx, **kw)
    with pytest.raises(TypeError):
        vm.rms_granularity(d76, ctx, sample=1)  # type: ignore[arg-type]


# ---------------------------------------------------------------------------------------
# 6.7 MTF
# ---------------------------------------------------------------------------------------

FREQS = np.array([2.5, 10.0, 40.0, 150.0])


def _linear_develop(gamma: float):
    """D = gamma log10(sum_z e_V,z): a linear system without lateral chemistry."""

    def develop(ev, es, lateral, film_area_cm2):
        return gamma * np.log10(np.sum(ev, axis=1))

    return develop


@pytest.mark.filterwarnings("ignore::scipy.integrate.IntegrationWarning")
@pytest.mark.parametrize("method", ["small_signal", "periodic"])
def test_mtf_linear_system(d76, ctx, method):
    film = vs._film(d76, ctx)
    photons = 10.0**-1.5 * vs.photons_per_lux_s(d76.illuminant, ctx.grid)
    m_x, e0 = vm.optical_transfer(film, photons, FREQS / 1000.0)
    n_z = film.response.n_z
    depth_mean = np.sum(m_x[:, :n_z] * e0[None, :n_z], axis=1) / np.sum(e0[:n_z])
    assert np.all(depth_mean < 1.0) and np.all(np.diff(depth_mean) < 0.0)
    got = vm._mtf(film, _linear_develop(0.7), photons, FREQS, method=method, modulation=0.4)
    np.testing.assert_allclose(got, 100.0 * depth_mean, rtol=0, atol=1e-3)


def test_mtf_periodic_exact(d76, ctx):
    film = vs._film(d76, ctx)
    develop = vs._default_develop(film, d76, ctx)
    photons = 10.0**-2.5 * vs.photons_per_lux_s(d76.illuminant, ctx.grid)
    freqs = np.array([10.0, 60.0])
    one = vm._mtf(film, develop, photons, freqs, method="periodic", modulation=0.4)
    two = vm._mtf(film, develop, photons, freqs, method="periodic", modulation=0.4, periods=2)
    assert np.all(np.isfinite(one))
    np.testing.assert_allclose(two, one, rtol=0, atol=1e-10)


def test_mtf_small_signal_limit(d76, ctx):
    film = vs._film(d76, ctx)
    develop = vs._default_develop(film, d76, ctx)
    photons = 10.0**-2.5 * vs.photons_per_lux_s(d76.illuminant, ctx.grid)
    freqs = np.array([5.0, 30.0])
    small = vm._mtf(film, develop, photons, freqs, method="small_signal", modulation=0.4)
    periodic = vm._mtf(film, develop, photons, freqs, method="periodic", modulation=1e-3)
    np.testing.assert_allclose(periodic, small, rtol=0, atol=0.1)


def test_mtf_public_deterministic(d76, ctx):
    a = vm.mtf_effective_exposure(d76, [5.0, 40.0], ctx, mean_net_density=LOW_NET)
    b = vm.mtf_effective_exposure(d76, [5.0, 40.0], ctx, mean_net_density=LOW_NET)
    assert a.shape == (2,) and np.all(np.isfinite(a)) and not a.flags.writeable
    np.testing.assert_array_equal(a, b)
    assert np.all(np.isnan(vm.mtf_effective_exposure(d76, [5.0], ctx, mean_net_density=5.0)))


def test_mtf_independent_of_other_frequencies(d76, ctx):
    film = vs._film(d76, ctx)
    develop = vs._default_develop(film, d76, ctx)
    photons = 10.0**-2.5 * vs.photons_per_lux_s(d76.illuminant, ctx.grid)
    one = vm._mtf(film, develop, photons, np.array([10.0]), method="small_signal", modulation=0.4)
    two = vm._mtf(
        film, develop, photons, np.array([10.0, 40.0]), method="small_signal", modulation=0.4
    )
    # All pairs share one 1 cm2 tank; each +-eps pair's mean uptake carries an O(eps^2 M^2)
    # term, so the result depends on the other frequencies at ~1e-11 relative (not exactly).
    np.testing.assert_allclose(two[0], one[0], rtol=0, atol=1e-6)


@pytest.mark.slow
def test_mtf_small_signal_vs_periodic(d76, ctx):
    """Spec 6.7: calibration-profile small signal against the reference-profile m = 0.4
    periodic strip, within 3 percentage points up to 30 c/mm (at a reachable mean density)."""
    freqs = [5.0, 10.0, 30.0]
    small = vm.mtf_effective_exposure(d76, freqs, ctx, mean_net_density=LOW_NET)
    ref = dataclasses.replace(ctx, profile="reference")
    periodic = vm.mtf_effective_exposure(
        d76, freqs, ref, method="periodic", modulation=0.4, mean_net_density=LOW_NET
    )
    print("small signal", small, "periodic", periodic)
    assert np.all(np.isfinite(small)) and np.all(np.isfinite(periodic))
    np.testing.assert_allclose(periodic, small, rtol=0, atol=3.0)


def test_exposure_solve_target_independent(d76, ctx):
    film = vs._film(d76, ctx)
    develop = vs._default_develop(film, d76, ctx)
    unit = vs.photons_per_lux_s(d76.illuminant, ctx.grid)
    wedge = vs.wedge_log_h()
    both = vs._solve_log_scale(develop, film, unit, wedge, (0.5 * LOW_NET, LOW_NET))
    one = vs._solve_log_scale(develop, film, unit, wedge, (LOW_NET,))
    assert np.all(np.isfinite(both))
    assert both[1] == one[0]


def test_mtf_rejects_bad_input(d76, ctx):
    for args, kw in (
        ([], {}),
        ([0.0], {}),
        ([5.0, np.nan], {}),
        ([5.0], {"method": "fft"}),
        ([5.0], {"modulation": 1.0}),
        ([5.0], {"modulation": 0.0}),
        ([5.0], {"mean_net_density": -1.0}),
    ):
        with pytest.raises(ValueError):
            vm.mtf_effective_exposure(d76, args, ctx, **kw)


# ---------------------------------------------------------------------------------------
# 6.8 Reciprocity
# ---------------------------------------------------------------------------------------


def test_reciprocity_zero_stops_at_reference(d76, ctx):
    r = vm.reciprocity(d76, [vm.RECIPROCITY_REFERENCE_S], ctx, criteria=(0.5 * LOW_NET,))
    assert r.stops.shape == (1, 1) and r.adjusted_time_ratio.shape == (1, 1)
    assert r.stops[0, 0] == 0.0
    assert math.isnan(r.adjusted_time_ratio[0, 0])
    assert r.development_change_percent[0] == pytest.approx(0.0, abs=1e-9)
    assert not r.stops.flags.writeable
    bare = vm.reciprocity(
        d76, [vm.RECIPROCITY_REFERENCE_S], ctx, criteria=(0.5 * LOW_NET,), development_change=False
    )
    assert np.array_equal(bare.stops, r.stops)
    assert math.isnan(bare.development_change_percent[0])


@pytest.mark.slow
def test_reciprocity_long_exposure_needs_more_light(d76, ctx):
    r = vm.reciprocity(d76, [1.0], ctx, criteria=(0.5 * LOW_NET, LOW_NET), kodak_adjusted_s=[2.0])
    assert np.all(r.stops > 0.0)  # low-intensity failure at 1 s
    assert np.all(np.isfinite(r.adjusted_time_ratio))
    assert math.isfinite(r.development_change_percent[0])


def test_reciprocity_rejects_bad_input(d76, ctx):
    for kw in (
        {"times_s": []},
        {"times_s": [0.0]},
        {"times_s": [0.01], "criteria": (-0.1,)},
        {"times_s": [0.01, 1.0], "kodak_adjusted_s": [1.0]},
        {"times_s": [0.01, 1.0], "development_percent": [-10.0]},
        {"times_s": [1.0], "development_percent": [-100.0]},
        {"times_s": [1.0], "development_percent": [math.nan]},
    ):
        with pytest.raises(ValueError):
            vm.reciprocity(d76, ctx=ctx, **kw)


def _recording_log_h(calls):
    """Stand-in for ``_log_h_at``: log H rises with log t and falls with development time."""

    def log_h_at(condition, ctx, time_s, criteria):
        calls.append((condition, float(time_s), tuple(criteria)))
        t_dev = condition.times_s[-1]
        return np.array([0.3 * math.log10(time_s) - 0.5 * math.log10(t_dev) + c for c in criteria])

    return log_h_at


def test_reciprocity_paired_development(d76, ctx, monkeypatch):
    """Spec 6.8: H(t) under the row's development change, H(t_ref) at the given time."""
    calls = []
    monkeypatch.setattr(vm, "_log_h_at", _recording_log_h(calls))
    times, crit = [0.1, 1.0, 10.0], (0.1, 0.8)
    plain = vm.reciprocity(d76, times, ctx, criteria=crit, development_change=False)
    plain_calls = list(calls)
    calls.clear()
    zero = vm.reciprocity(
        d76, times, ctx, criteria=crit, development_change=False, development_percent=[0, 0, 0]
    )
    # No change (None or 0) uses the condition as given: the same calls, bit for bit.
    assert np.array_equal(zero.stops, plain.stops)
    assert [(c is d76, t, k) for c, t, k in calls] == [(c is d76, t, k) for c, t, k in plain_calls]
    assert all(c is d76 for c, _, _ in plain_calls)
    calls.clear()
    paired = vm.reciprocity(
        d76,
        times,
        ctx,
        criteria=crit,
        development_change=False,
        development_percent=[0.0, -10.0, -20.0],
        kodak_adjusted_s=[math.nan, 2.0, math.nan],
    )
    t_dev = d76.times_s[-1]
    ref, *rows = calls[:4]
    assert ref[0] is d76 and ref[1] == vm.RECIPROCITY_REFERENCE_S  # reference: unchanged
    assert [r[0].times_s for r in rows] == [d76.times_s, (0.9 * t_dev,), (0.8 * t_dev,)]
    assert all(r[0].exposure_time_s == d76.exposure_time_s for r in rows)
    # The adjusted-time secant of the 1 s row runs under the same -10 % development.
    assert calls[4:] and all(c.times_s == (0.9 * t_dev,) for c, _, _ in calls[4:])
    # Less development needs more exposure: +0.5 log10(1/0.9) per criterion, in stops.
    shift = 0.5 * np.log10([1.0, 1 / 0.9, 1 / 0.8]) / math.log10(2.0)
    np.testing.assert_allclose(paired.stops - plain.stops, shift[:, None] + np.zeros((1, 2)))
    assert np.isnan(paired.development_change_percent).all()


# ---------------------------------------------------------------------------------------
# 6.9 Spectral sensitivity
# ---------------------------------------------------------------------------------------


@pytest.mark.slow
def test_spectral_sensitivity_follows_dye_bands(d76, ctx):
    bands = [450.0, 500.0, 550.0, 600.0, 650.0, 700.0]
    got = vm.spectral_sensitivity(
        d76, ctx, exposure_time_s=0.5, criteria=(0.5 * LOW_NET,), bands_nm=bands
    )
    assert got.shape == (len(bands), 1) and np.all(np.isfinite(got))
    # Photons absorbed by the mean grain per photon/um^2 in each band, per erg.
    film = vs._film(d76, ctx)
    wl = np.asarray(ctx.grid.wavelengths)
    idx = [int(np.argmin(abs(wl - b))) for b in bands]
    ev, es = uniform_exposure(np.eye(wl.size)[idx], film.stack, film.response)
    (layer,) = film.material.emulsion_layers
    classes = size_classes(layer, PROFILE_CLASSES[ctx.profile])
    w = np.asarray(classes.number_per_um2) / np.sum(classes.number_per_um2)
    hits = np.sum(w * classes.volume_um3) * ev.sum(1) + np.sum(w * classes.surface_um2) * es.sum(1)
    predicted = np.log10(hits / photon_energy_j(wl[idx]))
    assert np.corrcoef(got[:, 0], predicted)[0, 1] > 0.9


def test_spectral_band_independent_of_other_bands(d76, ctx):
    kw = {"exposure_time_s": 0.5, "criteria": (0.5 * LOW_NET,)}
    one = vm.spectral_sensitivity(d76, ctx, bands_nm=[550.0], **kw)
    three = vm.spectral_sensitivity(d76, ctx, bands_nm=[500.0, 550.0, 600.0], **kw)
    np.testing.assert_allclose(three[1], one[0], rtol=0, atol=1e-12)


def test_spectral_sensitivity_rejects_bad_input(d76, ctx):
    with pytest.raises(ValueError):
        vm.spectral_sensitivity(d76, ctx, exposure_time_s=0.5, bands_nm=[551.0])
    with pytest.raises(ValueError):
        vm.spectral_sensitivity(d76, ctx, exposure_time_s=0.0, bands_nm=[550.0])
    with pytest.raises(ValueError):
        vm.spectral_sensitivity(d76, ctx, exposure_time_s=0.5, criteria=(), bands_nm=[550.0])
