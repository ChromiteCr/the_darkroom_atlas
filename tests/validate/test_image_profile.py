"""Fast analytic controls for the D1 section 3.8 diagnostics."""

from types import SimpleNamespace

import numpy as np
import pytest

from darkroom_atlas.data.library import Library
from darkroom_atlas.validate import image_profile as ip


def test_image_profile_uniform_patch():
    baseline = np.linspace(0.0, 1.0, 34)
    image = baseline.copy()
    image[0] = 0.014
    assert ip.compare_uniform(baseline, image, baseline, baseline)["passed"]
    image[0] += 0.0001
    result = ip.compare_uniform(baseline, image, baseline, baseline)
    assert not result["checks"]["mass_peak"]["passed"]
    assert result["checks"]["mass_rms"]["passed"]
    result = ip.compare_uniform(baseline, baseline, baseline, baseline + 0.006)
    assert not result["checks"]["density_rms"]["passed"]
    assert result["checks"]["density_peak"]["passed"]
    assert not ip.compare_uniform(baseline, baseline + 0.008, baseline, baseline)["passed"]
    with pytest.raises(ValueError, match="flat"):
        ip.compare_uniform(baseline, baseline, np.zeros(34), baseline)


def test_image_profile_edge():
    image = np.repeat([0.1, 1.0], 512)
    image[512] += 0.05
    ref = np.repeat(image, 3)
    # Pixel 20 has the correct mean transmission despite very different density.
    ref[60:63] = -np.log10(10.0**-0.1 * np.array([1.2, 0.8, 1.0]))
    assert ip.compare_edge(ref, image)["passed"]
    image[512] += 0.011
    result = ip.compare_edge(ref, image)
    assert result["checks"]["density_peak"]["passed"]
    assert not result["checks"]["overshoot_amplitude_d"]["passed"]
    image[30] += 0.021
    assert not ip.compare_edge(ref, image)["checks"]["density_peak"]["passed"]


def test_image_profile_mtf():
    ref = np.arange(90.0, 30.0, -10.0)
    im = ref - [3, 3, 3, 3, 3, 5]
    assert ip.compare_mtf(ref, im)["passed"]
    im[4] -= 0.1
    result = ip.compare_mtf(ref, im)
    assert not result["passed"]
    assert not result["checks"]["30_cycles_mm"]["passed"]
    assert result["checks"]["50_cycles_mm"]["passed"]
    im[-1] = np.nan
    with pytest.raises(ValueError, match="finite"):
        ip.compare_mtf(ref, im)


def test_retry_does_not_override_failure(monkeypatch):
    def transfer(condition, ctx, log_h, cell):
        return [88 if cell == 24 else 82] * 6

    monkeypatch.setattr(ip, "_modulation", transfer)
    report = ip.run_mtf(None, ip.RunContext(Library()))
    assert not report["passed"]
    assert report["retry_16um"]["passed"]


def test_resolution_independence():
    density = {p: np.ones(720 // p) for p in ip.PITCHES}
    grain = {6: 10, 9: 10, 12: 10.5}
    assert ip.compare_resolution(density, grain)["passed"]
    grain[12] += 0.01
    assert not ip.compare_resolution(density, grain)["passed"]
    grain[12] = 10.0
    density[30][:4] += 0.0051
    assert not ip.compare_resolution(density, grain)["passed"]
    with pytest.raises(ValueError, match="grain"):
        ip.compare_resolution(density, {6: 10})


def test_fractional_pixels_are_integrated_in_transmission():
    t = np.full(40, 0.1)
    t[13] = 0.5  # 117–126 µm crosses the boundary 3 µm on the left, 6 on the right
    expected = np.array([0.1 + 0.4 * 3 / 120, 0.1 + 0.4 * 6 / 120, 0.1])
    np.testing.assert_allclose(ip._boxes(-np.log10(t), 9), -np.log10(expected))


def test_small_signal_normalisation_and_matched_aperture(monkeypatch):
    # Linear response to exposure plus a constant offset.
    monkeypatch.setattr(ip, "_strip", lambda c, run, x, **kwargs: (None, 10.0**x))
    monkeypatch.setattr(ip.sen, "_film", lambda *args: None)
    monkeypatch.setattr(ip.sen, "photons_per_lux_s", lambda *args: np.ones(1))
    monkeypatch.setattr(
        ip,
        "optical_transfer",
        lambda film, light, freq: (np.ones((len(freq), 2)), np.ones(2)),
    )
    monkeypatch.setattr(ip, "_line", lambda c, run, film, ev, *args, **kwargs: ev[:, 0] + 0.5)
    c = SimpleNamespace(illuminant="iso_daylight")
    for profile in ("reference", "image"):
        run = SimpleNamespace(profile=profile, grid=None)
        pct = ip._modulation(c, run, 0.0, 24)
        expected = 100 * np.sinc(np.array(ip.FREQUENCIES) * 0.006)
        np.testing.assert_allclose(pct, expected, atol=1e-4)
