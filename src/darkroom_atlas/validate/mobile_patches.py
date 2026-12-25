"""Reduce pre-registered monochrome patches to D1.5a worksheet readings.

Inputs must already share the physical sampling grid, registration and calibration.
Nothing is normalized to the image histogram and no pixels are dropped or filled.
"""

import math
from collections.abc import Mapping

import numpy as np

from darkroom_atlas.validate.metrics import _coverage
from darkroom_atlas.validate.mobile import REGIONS


def _image(values: np.ndarray) -> np.ndarray:
    a = np.asarray(values, dtype=np.float64)
    if a.ndim != 2 or not a.size or not np.isfinite(a).all() or np.min(a) < 0:
        raise ValueError("expected a nonempty finite nonnegative monochrome image")
    return a


def region_metrics(
    transmission: np.ndarray,
    luminance: np.ndarray,
    masks: Mapping[str, np.ndarray],
) -> dict[str, float]:
    """Mean negative transmittance and linear positive Y for each reserved region."""
    negative, positive = _image(transmission), _image(luminance)
    if negative.shape != positive.shape or np.max(negative) > 1:
        raise ValueError("expected same shape and fractional negative transmission")
    if set(masks) != set(REGIONS):
        raise ValueError("supply one fixed mask per region")
    results = {}
    for region in REGIONS:
        mask = np.asarray(masks[region])
        if mask.dtype != bool or mask.shape != negative.shape or not mask.any():
            raise ValueError(f"{region} needs a nonempty boolean mask matching the images")
        results[f"transmission.{region}"] = float(np.mean(negative[mask]))
        results[f"luminance.{region}"] = float(np.mean(positive[mask]))
    return results


def clipping_matches(physical: np.ndarray, preview: np.ndarray, export: np.ndarray) -> bool:
    """Check black and white saturation masks on the registered linear [0, 1] scale."""
    ref, *predictions = map(_image, (physical, preview, export))
    if any(p.shape != ref.shape for p in predictions):
        raise ValueError("saturation masks require identical sampling")
    return all(
        np.array_equal(ref == 0, p == 0) and np.array_equal(ref >= 1, p >= 1) for p in predictions
    )


def grain_metrics(transmission: np.ndarray, pitch_um: float) -> dict[str, float]:
    """48 µm RMS in D plus integrated two-sided density power in D² per frequency band.

    Use the D1 area-weighted circular aperture on a full, uniform square negative
    patch. Average transmission first, then transform to density. The power spectrum
    uses the original pixel densities before aperture averaging.
    """
    patch = _image(transmission)
    n, width = patch.shape
    if n != width or np.min(patch) <= 0 or np.max(patch) > 1:
        raise ValueError("expected a square negative with transmission in (0, 1]")
    if not 0 < pitch_um < 10 or n * pitch_um < 200:
        raise ValueError("need a patch at least 200 µm wide and Nyquist above 50 cycles/mm")

    count = math.floor(n * pitch_um / 48 + 1e-9)
    centres = (np.arange(count) + 0.5) * 48
    apertures = np.empty((count, count))
    for i, y in enumerate(centres):
        for j, x in enumerate(centres):
            r, c, w = _coverage(y, x, 24, pitch_um, n)
            apertures[i, j] = np.sum(w * patch[r, c]) / np.sum(w)
    rms = float(np.std(-np.log10(apertures)))

    density = -np.log10(patch)
    power = np.abs(np.fft.fft2(density - density.mean(), norm="forward")) ** 2
    freq = np.fft.fftfreq(n, d=pitch_um / 1000)
    radius = np.hypot(freq[:, None], freq[None, :])
    out = {"rms_48um": rms}
    for low, high in ((0, 10), (10, 30), (30, 50)):
        out[f"power.{low}-{high}"] = float(power[(radius > low) & (radius <= high)].sum())
    return out
