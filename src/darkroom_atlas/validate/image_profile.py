"""D1 section 3.8 numerical image diagnostics. These are not film measurements.

The run_* functions take a Condition (last time only) and a RunContext containing
the candidate library. Each compare_* function can also score saved results
without running development again. See docs/d1.5-image-profile.md.
"""

import math
from dataclasses import replace
from time import perf_counter

import numpy as np

from darkroom_atlas.develop import step
from darkroom_atlas.develop.ensemble import Lateral, Members, run_ensemble
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.validate import sensitometer as sen
from darkroom_atlas.validate.conditions import Condition
from darkroom_atlas.validate.metrics import optical_transfer, rms_granularity

FREQUENCIES = (2.5, 5, 10, 20, 30, 50)
PITCHES = (6, 9, 12, 30)
EDGE_STEPS = (0.6, 1.5)


def _vector(data, size: int) -> np.ndarray:
    x = np.asarray(data, dtype=float)
    if x.shape != (size,) or not np.all(np.isfinite(x)):
        raise ValueError(f"expected a finite vector of length {size}")
    return x


def _check(value, limit):
    delta = float(value)
    if not math.isfinite(delta):
        raise ValueError("nonfinite comparison")
    return {"error": delta, "limit": limit, "passed": delta <= limit}


def _report(checks):
    return {"passed": all(v["passed"] for v in checks.values()), "checks": checks}


def compare_uniform(reference_mass, image_mass, reference_d, image_d) -> dict:
    """F04. Total silver in g/m² and visual density, 34 exposures."""
    checks = {}
    for name, ref, im, peak, rms in (
        ("mass", reference_mass, image_mass, 0.014, 0.007),
        ("density", reference_d, image_d, 0.010, 0.005),
    ):
        baseline = _vector(ref, 34)
        if np.ptp(baseline) == 0:
            raise ValueError(f"flat reference {name}")
        delta = _vector(im, 34) - baseline
        checks[f"{name}_peak"] = _check(np.max(np.abs(delta)), peak)
        checks[f"{name}_rms"] = _check(np.sqrt(np.mean(delta**2)), rms)
    return _report(checks)


def _overshoot(d):
    low, high = d[:128].mean(), d[-128:].mean()
    if high <= low:
        raise ValueError("step edge has no positive contrast")
    excess = float(d.max() - high)
    return 0.0 if excess <= 8 * math.ulp(float(high)) else excess


def compare_edge(reference_d, image_d) -> dict:
    """F05. A 2 µm strip box-integrated in transmission onto 6 µm pixels."""
    ref = -np.log10(np.mean(10.0 ** -_vector(reference_d, 3072).reshape(1024, 3), axis=1))
    im = _vector(image_d, 1024)
    ref_peak, im_peak = _overshoot(ref), _overshoot(im)
    # Equivalent to 20% relative error, also defined if neither strip overshoots.
    return _report(
        {
            "density_peak": _check(np.max(np.abs(im - ref)), 0.02),
            "overshoot_amplitude_d": _check(abs(im_peak - ref_peak), 0.2 * ref_peak),
        }
    )


def compare_mtf(reference_pct, image_pct) -> dict:
    """F06. Inputs are MTF percentages in FREQUENCIES order."""
    ref, im = (_vector(x, len(FREQUENCIES)) for x in (reference_pct, image_pct))
    if np.any(ref < 0) or np.any(im < 0) or not np.any(ref):
        raise ValueError("expected nonnegative modulation and a responsive reference")
    return _report(
        {
            f"{freq:g}_cycles_mm": _check(err, 3.0 if freq <= 30 else 5.0)
            for freq, err in zip(FREQUENCIES, np.abs(im - ref), strict=True)
        }
    )


def _boxes(density, pitch):
    # Integrate each constant-transmission pixel over physical intervals. In
    # particular, 120 / 9 is noninteger, so rounding the aperture is incorrect.
    d = _vector(density, len(density))
    width = len(d) * pitch
    if not width or width % 120:
        raise ValueError("strip must span whole 120 µm boxes")
    edges = np.arange(len(d) + 1) * pitch
    area = np.r_[0.0, np.cumsum(10.0**-d * pitch)]
    return -np.log10(np.diff(np.interp(np.arange(0, width + 1, 120), edges, area)) / 120)


def compare_resolution(densities, grain) -> dict:
    """F07. Worst difference between any pitches, all aligned to film origin."""
    if set(densities) != set(PITCHES) or set(grain) != set(PITCHES[:-1]):
        raise ValueError("need densities at 6/9/12/30 µm and grain at 6/9/12 µm")
    boxes = np.stack([_boxes(densities[p], p) for p in PITCHES])
    g = _vector([grain[p] for p in PITCHES[:-1]], 3)
    if g.min() <= 0:
        raise ValueError("need positive RMS grain at every fine pitch")
    return _report(
        {
            "density_120um": _check(np.ptp(boxes, axis=0).max(), 0.005),
            "grain_48um_pct": _check(100 * np.ptp(g) / g.min(), 5.0),
        }
    )


def _expose(condition, ctx, log_h):
    film = sen._film(condition, ctx)
    unit = sen.photons_per_lux_s(condition.illuminant, ctx.grid)
    ev, es = sen._column_exposures(film, unit, np.asarray(log_h), zero=False)
    return film, ev, es


def _strip(condition, ctx, log_h, *, area_cm2=None):
    film, ev, es = _expose(condition, ctx, log_h)
    (state,) = sen._developed(
        film, condition, ctx, ev, es, condition.times_s[-1:], film_area_cm2=area_cm2
    )
    mass = state.fields["emulsion/silver"].sum(axis=-1) + state.fields["emulsion/silver_physical"]
    return mass[0], sen._read(state)[0]


def run_uniform(condition: Condition, ctx: RunContext) -> dict:
    """Compare the two actual develop_strip paths, including physical silver."""
    log_h = sen.wedge_log_h()[:34]
    ref = _strip(condition, replace(ctx, profile="reference"), log_h)
    im = _strip(condition, replace(ctx, profile="image"), log_h)
    return compare_uniform(ref[0], im[0], ref[1], im[1])


def _line(condition, ctx, film, ev, es, pitch, *, cell=24):
    """Y-invariant strip with live tank, no tiled boundaries or prepass."""
    if ctx.profile == "reference":
        # Every reference pixel is its own chemistry cell.
        (state,) = sen._developed(
            film,
            condition,
            ctx,
            ev,
            es,
            condition.times_s[-1:],
            lateral=Lateral((1, len(ev)), pitch, "neumann"),
            film_area_cm2=sen.STEP_AREA_CM2,
        )
    else:
        if len(ev) * pitch % cell:
            raise ValueError("strip width must cover whole chemistry cells")

        # Use sufficient identical rows to cover one cell, even at 9 and 30 µm.
        def raster(a):
            return np.broadcast_to(a[None], (math.ceil(cell / pitch), *a.shape))

        cols = len(ev) * pitch // cell
        develop = sen._develop_step(condition, condition.times_s[-1], sen.STEP_AREA_CM2)
        cfg = step._conditions(
            film.material,
            film.film_format,
            condition.exposure_time_s,
            ctx.profile,
            develop,
            ctx.library.bath(condition.developer),
            ctx.library,
        )
        result = run_ensemble(
            cfg.film,
            cfg.solution,
            cfg.kin,
            cfg.schedule,
            Members(raster(ev), raster(es), "raster", pixel_um=pitch),
            n_cells=cols,
            cell_weights=np.full(cols, 1.0 / cols),
            lateral=Lateral((1, cols), cell, "neumann"),
            tank=cfg.tank,
            method=cfg.method,
        )
        state = sen._post(sen._state(film, result, ctx), ctx)
    return sen._read(state)[0][: len(ev)]


def run_edges(condition: Condition, ctx: RunContext, *, log_h=-1.5) -> dict:
    """Step targets in film-plane exposure. Use the same midpoint on both grids."""
    checks = {}
    for step_size in EDGE_STEPS:
        densities = []
        for profile, p in (("reference", 2), ("image", 6)):
            run = replace(ctx, profile=profile)
            x = log_h + np.repeat([-0.5 * step_size, 0.5 * step_size], 3072 // p)
            densities.append(_line(condition, run, *_expose(condition, run, x), p))
        checks[str(step_size)] = compare_edge(*densities)
    return _report(checks)


def _modulation(condition, ctx, log_h, cell):
    # Each 1200 µm strip contains an integer number of periods. Both grids
    # integrate over the same 6 µm pixels before the first harmonic is read.
    pitch = 2 if ctx.profile == "reference" else 6
    eps = 1e-3
    _, d = _strip(condition, ctx, log_h + np.log10([1 - eps, 1 + eps]), area_cm2=sen.STEP_AREA_CM2)
    if d[1] <= d[0]:
        raise ValueError("no density response at the selected exposure")
    film = sen._film(condition, ctx)
    light = 10.0**log_h * sen.photons_per_lux_s(condition.illuminant, ctx.grid)
    freq = np.asarray(FREQUENCIES) / 1000
    transfer, base = optical_transfer(film, light, freq)
    phase = 2 * np.pi * (np.arange(1200 // pitch) + 0.5) * pitch
    results = []
    for f, scale in zip(freq, transfer, strict=True):
        harmonic = np.cos(f * phase) * np.sinc(f * pitch)
        exposures = base * (1 + eps * harmonic[:, None] * scale)
        ev, es = np.split(exposures, 2, axis=1)
        out = _line(condition, ctx, film, ev, es, pitch, cell=cell)
        boxes = -np.log10(np.mean(10.0 ** -out.reshape(200, -1), axis=1))
        coefficient = abs(np.fft.rfft(boxes - boxes.mean(), norm="forward")[round(1200 * f)])
        results.append(400 * coefficient / (d[1] - d[0]))
    return results


def run_mtf(condition: Condition, ctx: RunContext, *, log_h=-1.5) -> dict:
    """Small-signal MTF of the actual raster formulation. Retry at 16 µm on failure."""
    ref = _modulation(condition, replace(ctx, profile="reference"), log_h, None)
    run = replace(ctx, profile="image")
    started = perf_counter()
    initial = compare_mtf(ref, _modulation(condition, run, log_h, 24))
    initial["image_seconds"] = perf_counter() - started
    if not initial["passed"]:
        started = perf_counter()
        retry = compare_mtf(ref, _modulation(condition, run, log_h, 16))
        retry["image_seconds"] = perf_counter() - started
        initial["retry_16um"] = retry
    return initial


def run_resolution(condition: Condition, ctx: RunContext, *, log_h=-1.5) -> dict:
    """Same 720 µm smooth target at four pitches plus sampled D1 granularity."""
    run = replace(ctx, profile="image")
    densities, grain = {}, {}
    for p in PITCHES:
        phase = 2 * np.pi * (np.arange(720 // p) + 0.5) * p / 720
        x = log_h + np.log10(1 + 0.5 * np.cos(phase) * np.sinc(p / 720))
        densities[p] = _line(condition, run, *_expose(condition, run, x), p)
        if p != 30:
            grain[p] = rms_granularity(condition, run, pitch_um=p, patch_um=3168).rms
    return compare_resolution(densities, grain)
