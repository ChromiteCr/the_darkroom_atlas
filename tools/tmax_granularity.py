"""Screen T-Max 100 grain geometry on the D-76 training data, without fitting.

Run from the repository root with one BLAS thread per worker. The CSV goes
to stdout. Override the default Stage A overlay with --stage-a PATH.
"""

import argparse
import csv
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from pathlib import Path

import numpy as np

from darkroom_atlas.calibrate.fit import load_start_values, start_library
from darkroom_atlas.calibrate.objective import (
    D50_BOUNDS_UM,
    SensitometerSimulator,
    stage_observations,
)
from darkroom_atlas.calibrate.parameters import parameter_specs
from darkroom_atlas.data import Library
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.validate.metrics import rms_granularity
from darkroom_atlas.validate.reference import training_observations
from darkroom_atlas.validate.splits import TrainingLibrary

FILM = "kodak/t-max-100"
START = Path("docs/research/d1/d1-start-values.json")
STAGE_A = START.with_name("stage-a-values.json")
THICKNESS = f"films/{FILM}:emulsion.grain.thickness"
ASPECT = f"calibration:{FILM}/aspect_ratio"
SIGMA = f"films/{FILM}:emulsion.grain.sigma_log"


def experiments(stage_a):
    train = TrainingLibrary(Library())
    initial = load_start_values(START)
    update = load_start_values(stage_a)
    if set(update) - {s.name for s in parameter_specs(train, "A")} or not update:
        raise ValueError("Expected a nonempty Stage A overlay only")
    specs = {s.name: s for s in parameter_specs(train, "C")}
    for label, base in (("start", initial), ("stage_a", initial | update)):
        yield label, "baseline", base
        for key, short in ((THICKNESS, "t"), (ASPECT, "AR"), (SIGMA, "sigma")):
            lo, hi = specs[key].lower, specs[key].upper
            # Keep the derived median within its one-sided penalty limits.
            if key == ASPECT:
                hi = min(hi, D50_BOUNDS_UM[1] / base[THICKNESS])
            yield label, f"{short}_low", base | {key: lo}
            yield label, f"{short}_high", base | {key: hi}


@cache
def observations():
    train = TrainingLibrary(Library())
    data = [
        o
        for o in stage_observations(training_observations(train), "E")
        if o.condition is not None
        and o.condition.material_id == FILM
        and o.condition.developer == "d-76"
        and o.condition.film_format == "135"
    ]
    (granularity,) = (o for o in data if o.kind == "granularity")
    simulator = SensitometerSimulator()
    # Retain the CI snapshots sharing the same strip schedule as each curve.
    (strip,) = (
        [data[i] for i in group]
        for group in simulator.groups(data)
        if any(data[i].kind == "density" for i in group)
    )
    return train, granularity, simulator, strip


def measure(experiment):
    label, case, values = experiment
    train, obs, simulator, strip = observations()
    ctx = RunContext(start_library(train, values), profile="calibration", seed=0, workers=1)
    (layer,) = ctx.library.material(FILM).emulsion_layers
    with warnings.catch_warnings(record=True) as messages:
        warnings.simplefilter("always")
        g = rms_granularity(obs.condition, ctx, net_density=float(obs.x[0]), sample=True)
        simulated = simulator(strip, ctx)
    differences = []
    squared = 0.0
    per_curve = {}
    for curve, y in zip(strip, simulated, strict=True):
        if curve.kind != "density":
            continue
        delta = y - curve.y
        differences.append(delta)
        squared += float(np.sum(curve.weight * (delta / curve.sigma) ** 2))
        per_curve[f"d_rmse_{curve.condition.times_s[0]:g}s"] = np.sqrt(np.mean(delta**2))
    errors = np.concatenate(differences)
    return {
        "inputs": label,
        "case": case,
        "thickness_um": values[THICKNESS],
        "aspect_ratio": values[ASPECT],
        "sigma_log": values[SIGMA],
        "d50_um": layer.grain.mean_diameter.to("um"),
        "net_density": g.net_density,
        "g_ref": obs.y[0],
        "g_ref_sigma": obs.sigma[0],
        "g_expected": g.expected_rms,
        "g_sampled": g.rms,
        "sample_se": g.standard_error,
        "apertures": g.n_apertures,
        "b_ap": g.b_ap,
        "truncated_fraction": g.truncated_fraction,
        "d_points": errors.size,
        "d_rmse": np.sqrt(np.mean(errors**2)),
        "d_sum_weighted_squares": squared,
        **per_curve,
        "warnings": " | ".join(dict.fromkeys(str(w.message) for w in messages)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage-a", type=Path, default=STAGE_A)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    rows = list(experiments(args.stage_a))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        writer = None
        for result in pool.map(measure, rows):
            if writer is None:
                writer = csv.DictWriter(sys.stdout, fieldnames=result, lineterminator="\n")
                writer.writeheader()
            writer.writerow(result)
            sys.stdout.flush()


if __name__ == "__main__":
    main()
