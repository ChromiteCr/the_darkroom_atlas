"""Reproduce the D1 training residual ledger on an in-memory parameter overlay."""

import argparse
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from darkroom_atlas.calibrate.fit import load_start_values, start_library
from darkroom_atlas.calibrate.objective import Objective, stage_observations
from darkroom_atlas.calibrate.parameters import (
    current_values,
    parameter_specs,
    to_theta,
)
from darkroom_atlas.data.library import Library
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.validate.reference import training_observations
from darkroom_atlas.validate.splits import TrainingLibrary


def evaluate(start, workers):
    train = TrainingLibrary(Library())
    library = start_library(train, start)
    ctx = RunContext(library=library, profile="calibration")
    observations = stage_observations(training_observations(train), "E")
    specs = parameter_specs(library, "C") + parameter_specs(library, "D")
    objective = Objective(specs, observations, library, ctx, include_prior=False, workers=workers)
    try:
        detail = objective.evaluate(to_theta(specs, current_values(library, specs)))
        print(f"{detail.n_penalised} penalised predictions")
        print(
            f"{len(observations)} observations, {objective.n_data} residuals, "
            f"{objective.n_effective} effective, data chi2 = {detail.chi2_data:.8f}"
        )
        rows = []
        for i, (o, sim) in enumerate(zip(observations, detail.simulated, strict=True)):
            c = o.condition
            r = detail.values[detail.row_observation == i]
            missing = np.flatnonzero(~np.isfinite(sim))
            if missing.size:
                print(f"penalised {o.kind} {o.item_id} at {o.x[missing].tolist()}")
            rows.append(
                {
                    "film": c.material_id if c else "",
                    "dev": c.developer if c else "",
                    "kind": o.kind,
                    "id": o.item_id,
                    "format": c.film_format if c else "",
                    "dilution": c.dilution if c else "",
                    "temp": c.temperature_c if c else None,
                    "agitation": c.agitation.method if c else "",
                    "tank": c.tank.volume_ml if c else None,
                    "chi2": float(r @ r),
                    "x": o.x.tolist(),
                    "ref": o.y.tolist(),
                    "sim": [float(v) if np.isfinite(v) else None for v in sim],
                    "penalised": missing.tolist(),
                    "weight": o.weight.tolist(),
                    "sigma": o.sigma.tolist(),
                }
            )
        return rows
    finally:
        objective.close()


def summarize(rows):
    """Pool point errors inside a film/developer/metric, retaining original fit costs."""
    groups = defaultdict(list)
    for row in rows:
        groups[row["film"], row["dev"], row["kind"]].append(row)
    result = {}
    for key, items in groups.items():
        error = np.concatenate([np.asarray(r["sim"], dtype=float) - r["ref"] for r in items])
        if any(
            np.flatnonzero(~np.isfinite(np.asarray(r["sim"], dtype=float))).tolist()
            != r.get("penalised", [])
            for r in items
        ):
            raise ValueError(f"Nonfinite residual in {key}")
        result[key] = (
            error.size,
            sum(r["chi2"] for r in items),
            error.mean(),
            np.sqrt(np.mean(error**2)),
            np.max(np.abs(error)),
        )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--start", type=Path, default=Path("docs/research/d1/d1-start-values.json"))
    parser.add_argument(
        "--overlay", type=Path, help="Additional start values, e.g. a Stage A refit"
    )
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    values = load_start_values(args.start)
    if args.overlay:
        values.update(load_start_values(args.overlay))
    rows = evaluate(values, args.workers)
    print("film developer kind points chi2 mean RMS max_abs")
    for key, (n, cost, mean, rms, worst) in sorted(summarize(rows).items()):
        print(*key, n, f"{cost:.4f}", f"{mean:+.6f}", f"{rms:.6f}", f"{worst:.6f}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(rows, allow_nan=False, indent=2) + "\n")


if __name__ == "__main__":
    main()
