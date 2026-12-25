"""Recount frame opportunities and keep failures alongside later evidence."""

import json

import numpy as np
import pytest

from tools.check_phone_editor import check_plan, check_rate, timings
from tools.check_phone_highlights import DRAW_HASH, prior
from tools.check_phone_profile import STILL, phases
from tools.phone_photo_reference import PLAN


def result(name):
    return json.loads(PLAN.with_name(name).read_bytes())


def test_failed_draw_and_corrections_are_both_retained():
    draw, rejected = prior()
    replay = result("editor-regression-v3.json")
    plan = check_plan()
    assert replay["regressionDrawSha256"] == DRAW_HASH
    assert replay["manifestSha256"] == plan["files"]["phone.json"]
    assert draw["solver"] != plan["solver"]
    assert draw["seed"] != plan["seed"]
    assert rejected["numerical"]["shown"]["clip_mismatches"] == len(rejected["mismatches"]) == 3
    assert replay["numerical"]["shown"]["clip_mismatches"] == 0
    assert replay["numerical"]["shown"]["counts_by_seconds"]["480"] == 98
    for cap in ("primary", "refined"):
        assert replay["numerical"][cap]["points"] == 392 * 176
        assert replay["numerical"][cap]["max"]["combined_pct"] < 1
    for problem, fix in zip(rejected["mismatches"], replay["replayed"], strict=True):
        assert all(problem[k] == fix[k] for k in ("case", "seconds", "index", "referenceY"))
        assert problem["referenceY"] < 1 < problem["solverY"]
        assert fix["action"] == "primary"
        assert fix["primary"] < 1


def test_timing_checks_require_real_images_not_just_different_recipes():
    images = {"a": (1, 2), "b": (2, 2), "c": (2, 3), "d": (4, 5)}
    rows = [
        {"key": "b", "distinct": False},
        {"key": "c", "distinct": False},
        {"key": "d", "distinct": True},
    ]
    group = {"fps": 10, "elapsed": 100}
    check_rate(group, rows, images["a"], images)
    for bad in ({"fps": 30}, {"elapsed": 90}, {"elapsed": np.inf}, {"elapsed": 0}):
        with pytest.raises(ValueError, match="frame rate"):
            check_rate({**group, **bad}, rows, images["a"], images)
    for index in range(3):
        changed = [dict(row) for row in rows]
        changed[index]["distinct"] = not changed[index]["distinct"]
        with pytest.raises(ValueError, match="miscounted"):
            check_rate(group, changed, images["a"], images)
    for samples in ([], [1, -1], [0.1, np.nan], [np.inf]):
        with pytest.raises(ValueError, match="timing"):
            timings(samples)


def test_profile_rejects_incomplete_or_nonfinite_groups():
    rows = [{"worker": i, "total": i + 1.25, "refined": i % 3 == 0} for i in range(45)]
    report = phases(rows, STILL)
    assert report["primary"]["count"] == 30 and report["refined"]["count"] == 15
    assert report["primary"]["total"][-1] == 45.25
    with pytest.raises(ValueError, match="incomplete"):
        phases(rows[:-1], STILL)
    for invalid in (np.nan, np.inf, -1):
        rows[42]["worker"] = invalid
        with pytest.raises(ValueError, match="phase timing"):
            phases(rows, STILL)


def test_third_freeze_was_rejected_despite_its_regression_pass():
    stress = result("editor-rejection-v3.json")
    replay = result("editor-regression-v3.json")
    assert stress["manifestSha256"] == replay["manifestSha256"]
    assert stress["pairs"] == 96 and stress["status"] == "rejected"
    assert stress["numerical"]["shown"]["clip_mismatches"] == 1
    assert stress["numerical"]["shown"]["counts_by_seconds"]["480"] == 96
    assert stress["numerical"]["shown"]["max"]["combined_pct"] < 1
    (row,) = stress["exceptions"]
    assert row["case"] == "met-388" and row["seconds"] == 720
    (error,) = row["clipping"]
    assert error["referenceY"] < 1 < error["solverY"]
