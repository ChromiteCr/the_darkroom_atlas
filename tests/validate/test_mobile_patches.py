import numpy as np
import pytest

from darkroom_atlas.validate.mobile import REGIONS
from darkroom_atlas.validate.mobile_patches import clipping_matches, grain_metrics, region_metrics


def test_registered_regions_keep_fixed_scale_and_opaque_pixels():
    masks = dict(zip(REGIONS, np.eye(5, dtype=bool)[:, None, :], strict=True))
    negative = np.array([[0.6, 0.3, 0, 0.2, 0.3]])
    positive = np.array([[0, 0.1, 1, 0.5, 0.4]])
    observed = region_metrics(negative, positive, masks)
    assert observed["transmission.highlight"] == 0
    assert observed["luminance.midtone"] == 0.1
    assert len(observed) == 10
    masks["shadow"][:] = False
    with pytest.raises(ValueError):
        region_metrics(negative, positive, masks)


def test_clipping_checks_both_polarities_and_shape():
    reference = np.array([[0.0, 0.15, 1.5]])
    assert clipping_matches(reference, reference, np.clip(reference, 0, 1))
    assert not clipping_matches(reference, reference, np.clip(reference, 0.1, 1))
    assert not clipping_matches(reference, np.clip(reference, 0, 0.9), reference)
    with pytest.raises(ValueError, match="sampling"):
        clipping_matches(reference, reference, reference.T)


@pytest.mark.parametrize(("freq", "band"), [(5, "0-10"), (20, "10-30"), (45, "30-50")])
def test_integrated_density_power_of_known_sinusoid(freq, band):
    x_mm = np.arange(100) * 0.004
    density = 1.0 + 0.1 * np.cos(2 * np.pi * freq * x_mm)
    result = grain_metrics(np.tile(10.0**-density, (100, 1)), 4.0)
    assert result[f"power.{band}"] == pytest.approx(0.1**2 / 2)
    assert sum(v for k, v in result.items() if k.startswith("power.")) == pytest.approx(
        density.var()
    )


def test_granularity_uses_transmission_then_density():
    # Five complete 48 µm apertures per axis. Each has two equally weighted halves.
    t = np.tile([0.2] * 6 + [0.8] * 6, (60, 5))
    t[:, :12] = 0.25
    result = grain_metrics(t, 4)
    expected = np.std(-np.log10([0.25, 0.5, 0.5, 0.5, 0.5]))
    assert result["rms_48um"] == pytest.approx(expected)


@pytest.mark.parametrize(("size", "pitch"), [(20, 4.0), (100, 10), (100, np.nan)])
def test_undersampled_grain_cannot_pass(size, pitch):
    with pytest.raises(ValueError):
        grain_metrics(np.ones((size, size)), pitch)
