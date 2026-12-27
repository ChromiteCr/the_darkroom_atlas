"""Check diagnostic scope without running the adaptive solver during collection."""

from types import SimpleNamespace

import numpy as np
import pytest

from darkroom_atlas.data.library import Library
from darkroom_atlas.pipeline import RunContext
from tools import d1_profiles as profiles


def test_profile_sweep_isolates_each_setting_and_restores_tables(monkeypatch):
    context = RunContext(library=Library(), profile="calibration")
    monkeypatch.setattr(profiles, "series", lambda *_: (SimpleNamespace(times_s=(360,)), []))
    seen = []

    def record(condition, refs, ctx):
        seen.append(
            (
                ctx.profile,
                profiles.PROFILE_LEVELS[ctx.profile],
                profiles.PROFILE_SCHEDULES[ctx.profile][-1],
                profiles.PROFILE_DISCRETISATION[ctx.profile],
            )
        )
        return np.array([1.0]), np.array([0.5]), np.array(-2.0)

    monkeypatch.setattr(profiles, "measure", record)
    profiles.compare("film", context, None, components=True, full=True)
    profiles.compare("film", context, None, components=False, full=False)
    normal = "calibration", (4, 8, 1.4), 3.0, (6, 9, 201)
    assert seen == [
        normal,
        ("calibration", (8, 16, 1.25), 3.0, (6, 9, 201)),
        ("calibration", (4, 8, 1.4), 1.0, (6, 9, 201)),
        ("calibration", (4, 8, 1.4), 3.0, (6, 41, 201)),
        ("reference", (8, 16, 1.25), 3.0, (12, 21, 401)),
        normal,
    ]


def test_report_max_absolute_differences_and_reject_missing_measurements():
    a = np.array([1.0, 2.0]), np.array([0.55, 0.57]), np.array(-2.1)
    b = np.array([1.2, 1.9]), np.array([0.55, 0.53]), np.array(-2.3)
    assert profiles.differences(a, b) == pytest.approx([0.2, 0.04, 0.2])
    with pytest.raises(ValueError, match="Undefined"):
        profiles.differences(a, (*b[:2], np.array(np.nan)))
