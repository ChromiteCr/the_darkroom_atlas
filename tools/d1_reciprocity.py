"""Check short-exposure reachability and T-Max lifetime quadrature on training data."""

import argparse
import json
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import numpy as np

from darkroom_atlas.calibrate.fit import load_start_values, start_library
from darkroom_atlas.calibrate.objective import SensitometerSimulator
from darkroom_atlas.data.library import Library
from darkroom_atlas.develop.ensemble import PROFILE_DISCRETISATION
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.validate import sensitometer as sen
from darkroom_atlas.validate.reference import training_observations
from darkroom_atlas.validate.splits import TrainingLibrary


def lifetime(nodes):
    train = TrainingLibrary(Library())
    lib = start_library(train, load_start_values("docs/research/d1/d1-start-values.json"))
    ctx = RunContext(library=lib, profile="calibration")
    rows = [
        o
        for o in training_observations(train)
        if o.kind == "reciprocity"
        and o.condition.material_id == "kodak/t-max-100"
        and o.in_objective
    ]
    k, _, count = PROFILE_DISCRETISATION["calibration"]
    with patch.dict(PROFILE_DISCRETISATION, calibration=(k, nodes, count)):
        values = SensitometerSimulator()(rows, ctx)
    return {row.item_id: float(y[0]) for row, y in zip(rows, values, strict=True)}


def shortest(film, overlay):
    """Check the 1/10,000 s row against both net targets, extending a short wedge once."""
    training = TrainingLibrary(Library())
    params = load_start_values("docs/research/d1/d1-start-values.json")
    if overlay:
        params.update(load_start_values("docs/research/d1/stage-a-values.json"))
    ctx = RunContext(library=start_library(training, params), profile="calibration")
    row = next(
        o
        for o in training_observations(training)
        if o.kind == "reciprocity" and o.condition.material_id == film and o.x[0] == 0.0001
    )
    time = row.condition.times_s[-1] * (1 + row.development_percent / 100)
    cond = replace(row.condition, times_s=(time,), exposure_time_s=float(row.x[0]))
    for tag, grid in [
        ("standard", sen.wedge_log_h()),
        (
            "extended",
            sen.wedge_log_h(np.array(sen.WEDGE_LONG) + [sen.WEDGE_MARGIN, -sen.WEDGE_MARGIN]),
        ),
    ]:
        strip = sen.sensitometric_strip(cond, ctx, log_h=grid)
        net = strip.visual[0] - strip.base_fog_visual[0]
        print(
            film, overlay, tag, time, net.min(), net.max(), grid[net.argmax()], net[-1], flush=True
        )
        if net.max() >= 0.80:
            break


def load(path):
    rows = {}
    for row in json.loads(path.read_text()):
        if row["kind"] != "reciprocity":
            continue
        if row["id"] in rows:
            raise ValueError(f"duplicate reciprocity observation {row['id']}")
        rows[row["id"]] = row
    return rows


def compare(control, updated, refined=None):
    if not control or control.keys() != updated.keys():
        raise ValueError("mismatched training observations")
    for key, row in control.items():
        other = updated[key]
        if (row["film"], row["x"], row["ref"]) != (other["film"], other["x"], other["ref"]):
            raise ValueError(f"different reciprocity conditions for {key}")
        ref = row["ref"][0]
        high = None
        if refined is not None and row["film"] == "kodak/t-max-100":
            high = refined[key] - row["sim"][0]
        after = other["sim"][0]
        if after is None and other.get("penalised") != [0]:
            raise ValueError(f"missing prediction without an objective penalty for {key}")
        yield (
            row["film"],
            row["x"][0],
            ref,
            row["sim"][0] - ref,
            None if after is None else after - ref,
            high,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("control", type=Path)
    parser.add_argument("updated", type=Path)
    parser.add_argument("--nodes", type=int, help="Also recompute T-Max using this lifetime order")
    parser.add_argument("--shortest", action="store_true", help="Simulate both films at 0.0001 s")
    args = parser.parse_args()
    if args.shortest:
        print("film stage_A wedge development_s min_net max_net logH_at_max net_at_end")
        for film in ("kodak/tri-x-400", "kodak/t-max-100"):
            for overlay in (False, True):
                shortest(film, overlay)
    control, updated = load(args.control), load(args.updated)
    refined = lifetime(args.nodes) if args.nodes is not None else None
    print("film seconds target control_error stage_A_error delta_from_more_nodes")
    for film, seconds, target, before, after, delta in compare(control, updated, refined):
        print(
            film,
            seconds,
            target,
            f"{before:+.6f}",
            "penalised" if after is None else f"{after:+.6f}",
            "-" if delta is None else f"{delta:+.6f}",
        )


if __name__ == "__main__":
    main()
