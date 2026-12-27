"""Keep the grain integration error separate from other profile differences."""

from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from darkroom_atlas.calibrate.fit import load_start_values, start_library
from darkroom_atlas.data import Library
from darkroom_atlas.develop.ensemble import PROFILE_DISCRETISATION
from darkroom_atlas.models.bw import PROFILE_CLASSES
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.validate.conditions import conditions_for
from darkroom_atlas.validate.metrics import contrast_index, d_min_star, iso_speed
from darkroom_atlas.validate.sensitometer import sensitometric_strip
from darkroom_atlas.validate.splits import TrainingLibrary

START = Path(__file__).resolve().parents[2] / "docs/research/d1/d1-start-values.json"


def _readings(strip, refs):
    ci = np.array(
        [
            contrast_index(strip.log_h, y, fog)
            for y, fog in zip(strip.visual, strip.base_fog_visual, strict=True)
        ]
    )
    base = np.array(
        [
            d_min_star(ref.x, ref.y, strip.log_h, y)[1]
            for ref, y in zip(refs, strip.visual, strict=True)
        ]
    )
    speed = iso_speed(strip, density="visual", base_fog=base)
    assert np.isfinite(speed.log_h_m), speed.reason
    assert np.all(np.isfinite(strip.visual)) and np.all(np.isfinite(ci))
    return strip.visual, ci, speed.log_h_m


@pytest.mark.slow
@pytest.mark.parametrize("film", ["kodak/t-max-100", "kodak/tri-x-400"])
def test_grain_class_convergence_on_d76_training_strips(film, monkeypatch):
    """Both 35 mm D-76 development series at the exploratory starting values.

    Change K alone in the optical and development paths. The silver readout
    determines K from its input. The latent table cache already keys on K.
    """
    train = TrainingLibrary(Library())
    ctx = RunContext(start_library(train, load_start_values(START)), profile="calibration")
    series = sorted(
        (
            c
            for c in conditions_for(film, train, split="train")
            if c.film_format == "135" and c.developer == "d-76" and "/char-" in c.source
        ),
        key=lambda c: c.times_s,
    )
    assert len(series) == (3 if film == "kodak/t-max-100" else 4)
    condition = replace(series[0], times_s=tuple(c.times_s[0] for c in series))
    refs = [train.reference_curve(c.source) for c in series]
    coarse = _readings(sensitometric_strip(condition, ctx), refs)
    _, q, nodes = PROFILE_DISCRETISATION[ctx.profile]
    monkeypatch.setitem(PROFILE_CLASSES, ctx.profile, 48)
    monkeypatch.setitem(PROFILE_DISCRETISATION, ctx.profile, (48, q, nodes))
    fine = _readings(sensitometric_strip(condition, ctx), refs)
    errors = [np.max(np.abs(a - b)) for a, b in zip(coarse, fine, strict=True)]
    print(f"{film} maximum |difference| in density, CI and log H_m*: {errors}")
    assert max(errors) <= 0.005
