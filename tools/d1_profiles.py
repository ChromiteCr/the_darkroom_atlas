"""Compare full calibration and reference profiles on 35 mm D-76 training series."""

import argparse
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import numpy as np

from darkroom_atlas.calibrate.fit import load_start_values, start_library
from darkroom_atlas.data.library import Library
from darkroom_atlas.develop.ensemble import PROFILE_DISCRETISATION
from darkroom_atlas.develop.grid import PROFILE_LEVELS
from darkroom_atlas.develop.step import PROFILE_SCHEDULES
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.validate.metrics import contrast_index, d_min_star, iso_speed
from darkroom_atlas.validate.reference import training_observations
from darkroom_atlas.validate.sensitometer import sensitometric_strip
from darkroom_atlas.validate.splits import TrainingLibrary

FILMS = ("kodak/tri-x-400", "kodak/t-max-100")


def series(film, training):
    rows = sorted(
        (
            o
            for o in training_observations(training)
            if o.kind == "density"
            and o.condition.material_id == film
            and o.condition.developer == "d-76"
            and o.condition.dilution == "stock"
            and o.condition.film_format == "135"
        ),
        key=lambda o: o.condition.times_s,
    )
    times = tuple(o.condition.times_s[0] for o in rows)
    condition = replace(rows[0].condition, times_s=times)
    if any(replace(o.condition, times_s=times, source=condition.source) != condition for o in rows):
        raise ValueError("Training series contains incompatible strip conditions")
    return condition, [training.reference_curve(o.item_id) for o in rows]


def measure(condition, refs, ctx):
    strip = sensitometric_strip(condition, ctx)
    ci = [
        contrast_index(strip.log_h, y, fog)
        for y, fog in zip(strip.visual, strip.base_fog_visual, strict=True)
    ]
    fog = [
        d_min_star(ref.x, ref.y, strip.log_h, y)[1]
        for ref, y in zip(refs, strip.visual, strict=True)
    ]
    speed = iso_speed(strip, density="visual", base_fog=np.array(fog))
    return strip.visual, np.array(ci), np.array(speed.log_h_m)


def differences(a, b):
    values = [float(np.max(np.abs(x - y))) for x, y in zip(a, b, strict=True)]
    if not np.isfinite(values).all():
        raise ValueError("Undefined density, contrast index, or ISO speed point")
    return values


def compare(film, ctx, training, components, full):
    condition, refs = series(film, training)
    print(film, condition.times_s, "max |density| |CI| |log H_m*|", flush=True)
    baseline = measure(condition, refs, ctx)

    def show(label, updated):
        print(label, *(f"{v:.8f}" for v in differences(updated, baseline)), flush=True)

    if components:
        # Change exactly one setting at a time in this process and restore it afterwards.
        k, _, n = PROFILE_DISCRETISATION["calibration"]
        first, ratio, _ = PROFILE_SCHEDULES["calibration"]
        for name, table, config in [
            ("spatial mesh", PROFILE_LEVELS, PROFILE_LEVELS["reference"]),
            ("1 s cap", PROFILE_SCHEDULES, (first, ratio, 1.0)),
            ("lifetime Q=41", PROFILE_DISCRETISATION, (k, 41, n)),
        ]:
            with patch.dict(table, calibration=config):
                show(name, measure(condition, refs, ctx))
    if full:
        show("reference", measure(condition, refs, replace(ctx, profile="reference")))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--film", choices=FILMS)
    parser.add_argument("--start", type=Path, default=Path("docs/research/d1/d1-start-values.json"))
    parser.add_argument(
        "--components", action="store_true", help="Also vary mesh, step and lifetime separately"
    )
    parser.add_argument(
        "--components-only", action="store_true", help="Skip the slow adaptive solve"
    )
    args = parser.parse_args()
    training = TrainingLibrary(Library())
    library = start_library(training, load_start_values(args.start))
    ctx = RunContext(library=library, profile="calibration")
    for film in (args.film,) if args.film else FILMS:
        compare(
            film, ctx, training, args.components or args.components_only, not args.components_only
        )


if __name__ == "__main__":
    main()
