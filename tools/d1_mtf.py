"""Training-only D-76 MTF tail diagnostics. No fit, parameter writes or peak-band inputs."""

import argparse
import json
import math
import warnings
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy import integrate, special

from darkroom_atlas.calibrate.fit import load_start_values, start_library
from darkroom_atlas.calibrate.parameters import (
    LibraryOverlay,
    current_values,
    from_theta,
    parameter_specs,
    to_theta,
)
from darkroom_atlas.data import Library
from darkroom_atlas.develop.step import PROFILE_SCHEDULES
from darkroom_atlas.optics import halation
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.validate import metrics, sensitometer
from darkroom_atlas.validate.reference import training_observations
from darkroom_atlas.validate.splits import TrainingLibrary


def panel_otf(nu, base, order):
    """Independent quadrature in u=tan(theta), for these two absorbing 135 bases."""
    a = 2 * np.log(10) * (base.grey_density + base.backing_density)
    if a <= 0:
        raise ValueError("This check requires an absorbing base")
    uc = np.tan(base.critical_angle_rad)
    # Beyond U, exp(-a*sqrt(1+u*u)) < 1e-15, |R J0| <= 1 and the weight integrates to <= 1.
    upper = max(-np.log(1e-15) / a, uc)
    x = 4 * np.pi * base.thickness_um * nu
    nodes, weights = special.roots_legendre(order)

    def grid(lo, hi, panels):
        step = (hi - lo) / panels
        return lo + step * (np.arange(panels)[:, None] + (nodes + 1) / 2), step * weights / 2

    def density(u):
        q = 1 + u * u
        return 2 * u / q**2 * np.exp(-a * np.sqrt(q)) * special.j0(x * u)

    # Smooth Fresnel's critical-angle square root with u=uc*(1-s^2).
    s, w = grid(0, 1, 8 + math.ceil(2 * x * uc / np.pi))
    u = uc * (1 - s * s)
    below = np.sum(
        w * 2 * uc * s * density(u) * halation._fresnel(np.arctan(u), base.refractive_index)
    )
    # Above the critical angle R=1. Limit the phase change to pi per panel.
    u, w = grid(uc, upper, 8 + math.ceil(max(1.0, x / np.pi) * (upper - uc)))
    return float(below + np.sum(w * density(u)))


def quadrature(freqs, base):
    default, fine = [], []
    print("c/mm   H(default)   warning  default-24      12-24       limit2000-24")
    for f in (0, *freqs):
        nu = f / 1000
        coarse = panel_otf(nu, base, 12)
        ref = panel_otf(nu, base, 24)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", integrate.IntegrationWarning)
            value = halation.halation_otf([nu], base)[0]
        warned = any(issubclass(w.category, integrate.IntegrationWarning) for w in caught)
        with patch.dict(halation._QUAD, limit=2000):
            refined = halation.halation_otf([nu], base)[0]
        np.testing.assert_allclose([coarse, refined], ref, rtol=0, atol=1e-13)
        print(
            f"{f:4.0f}  {value:+.7e}   {int(warned)}  {value - ref:+.3e}  "
            f"{coarse - ref:+.3e}  {refined - ref:+.3e}"
        )
        if f:
            default.append(value)
            fine.append(ref)
        else:
            np.testing.assert_allclose(ref, halation.halation_fraction(base), rtol=0, atol=1e-13)
    return np.array(default), np.array(fine)


def develop_tail(obs, ctx, standard, fine, step_check):
    c = obs.condition
    # Use the specified development time, even if this start misses the nominal CI.
    strip = sensitometer.sensitometric_strip(c, ctx)
    ci = metrics.contrast_index(strip.log_h, strip.visual[-1], strip.base_fog_visual[-1])
    print(f"CI at {c.times_s[-1]:g} s under {c.illuminant}: {ci:.6f}")
    film, develop = metrics._setup(c, ctx)
    unit = sensitometer.photons_per_lux_s(c.illuminant, ctx.grid)
    (x,) = sensitometer._solve_log_scale(develop, film, unit, sensitometer.wedge_log_h(), (1.0,))
    photons = 10.0**x * unit
    print(f"log10 H0 = {x:.8f}")

    def small(otf, fn=develop):
        with patch.object(metrics, "halation_otf", return_value=otf):
            return metrics._mtf(film, fn, photons, obs.x, method="small_signal", modulation=0.4)

    sim = small(standard)
    independent = small(fine)
    local = small(fine, lambda ev, es, lateral, area: develop(ev, es, None, area))
    print("c/mm  small (%)  24-default (pp)  no lateral (%)  lateral gain")
    for f, y, y_ref, y_local in zip(obs.x, sim, independent, local, strict=True):
        print(f"{f:4.0f}  {y:9.5f}  {y_ref - y:+.4e}      {y_local:9.5f}     {y_ref / y_local:.5f}")
    end = obs.x[[0, -1]]
    if step_check:
        # Keep H0 fixed at the original schedule's solution. Only change the step cap.
        first, ratio, cap = PROFILE_SCHEDULES["calibration"]
        for limit in (cap, 1.0):
            with (
                patch.dict(PROFILE_SCHEDULES, calibration=(first, ratio, limit)),
                patch.object(metrics, "halation_otf", return_value=fine[[0, -1]]),
            ):
                y = metrics._mtf(film, develop, photons, end, method="small_signal", modulation=0.4)
            print(f"{limit:g} s cap: {y} (%), endpoint ratio {y[-1] / y[0]:.6f}")
    if c.material_id == "kodak/tri-x-400":
        # First and last tail frequencies, calibration profile (same grid and schedule).
        periodic = metrics._mtf(film, develop, photons, end, method="periodic", modulation=0.4)
        print("c/mm periodic (%)  periodic-small (pp)")
        for f, y, d in zip(end, periodic, periodic - sim[[0, -1]], strict=True):
            print(f"{f:4.0f}    {y:9.5f}       {d:+.5f}")
    return sim


def context(train, values):
    lib = start_library(train, values)
    specs = parameter_specs(lib, "C") + parameter_specs(lib, "D")
    # Reproduce the ledger's round trip through transformed coordinates.
    theta = to_theta(specs, current_values(lib, specs))
    return RunContext(library=LibraryOverlay(lib, from_theta(specs, theta)), profile="calibration")


def compare(obs, paths):
    predictions = []
    for path in paths:
        (row,) = (r for r in json.loads(path.read_text()) if r["id"] == obs.item_id)
        if row["kind"] != "mtf" or row["dev"] != "d-76":
            raise ValueError(f"Incorrect ledger row for {obs.item_id}")
        for key, target in (
            ("x", obs.x),
            ("ref", obs.y),
            ("sigma", obs.sigma),
            ("weight", obs.weight),
        ):
            np.testing.assert_array_equal(row[key], target)
        sim = np.asarray(row["sim"])
        if sim.shape != obs.y.shape or not np.isfinite(sim).all():
            raise ValueError(f"Invalid predictions in {path}")
        error = sim - obs.y
        np.testing.assert_allclose(np.sum(obs.weight * (error / obs.sigma) ** 2), row["chi2"])
        print(
            f"{path}: RMS {np.sqrt(np.mean(error**2)):.5f} pp, "
            f"max {np.max(abs(error)):.5f} pp, chi2 {row['chi2']:.5f}"
        )
        predictions.append(sim)
    control, updated = predictions
    print("c/mm  target (%)   control-target  updated-target  updated-control (pp)")
    for f, y, c, u in zip(obs.x, obs.y, control, updated, strict=True):
        print(f"{f:4.0f}  {y:10.5f}  {c - y:+14.5f}  {u - y:+14.5f}  {u - c:+14.5f}")
    return updated


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", type=Path, default=Path("docs/research/d1/d1-start-values.json"))
    parser.add_argument("--overlay", type=Path)
    parser.add_argument("--ledgers", type=Path, nargs=2, metavar=("CONTROL", "UPDATED"))
    parser.add_argument("--physical", action="store_true", help="Also develop the overlaid strips")
    parser.add_argument("--step-check", action="store_true", help="Include 1 s cap at fixed H0")
    args = parser.parse_args()
    values = load_start_values(args.start)
    if args.overlay:
        values.update(load_start_values(args.overlay))
    train = TrainingLibrary(Library())
    ctx = context(train, values)
    for obs in training_observations(train):
        if obs.kind != "mtf":
            continue
        stack = sensitometer._film(obs.condition, ctx).stack
        print(obs.item_id, stack.base, stack.psf_weight, stack.psf_length_um)
        updated = compare(obs, args.ledgers) if args.ledgers else None
        std, fine = quadrature(obs.x, stack.base)
        if args.physical or args.step_check:
            sim = develop_tail(obs, ctx, std, fine, args.step_check)
            if updated is not None:
                np.testing.assert_allclose(sim, updated, rtol=0, atol=1e-6)


if __name__ == "__main__":
    main()
