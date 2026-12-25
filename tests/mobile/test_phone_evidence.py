"""Recount frame opportunities and keep failures alongside later evidence."""

import json

import numpy as np
import pytest

from tools.check_phone_editor import check_plan, check_rate, timings
from tools.check_phone_highlights import DRAW_HASH, prior
from tools.check_phone_profile import STILL, phases, scheduling
from tools.check_phone_times import THIRD_DRAW, audit, third_draw
from tools.phone_photo_reference import PLAN, sha


def result(name):
    return json.loads(PLAN.with_name(name).read_bytes())


def test_failed_draw_and_corrections_are_both_retained():
    draw, rejected = prior()
    replay = result("editor-regression-v3.json")
    plan = third_draw()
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


def test_scheduler_check_needs_stable_quota_and_matching_solutions():
    counters = {
        label: {
            "limit": "400000 100000",
            "ms": 100 * i,
            "usage_usec": 391000 * i,
            "nr_periods": i,
            "nr_throttled": i,
            "throttled_usec": 3500 * i,
        }
        for i, label in enumerate(("start", "stop", "held", "last"))
    }
    reference = {"rows": [{"checksum": "a"}]}
    row = {"checksum": "a", "errorCheck": 3, "display": 4}
    data = {"backend": "webgl", "scheduler": counters, "rows": [row]}
    record = scheduling(data, reference)
    assert record["editor"]["nr_throttled"] == 1
    assert record["stationary"]["elapsed_ms"] == 100
    assert record["gl_error_check_ms"]["median"] == 3
    for bad in ({"checksum": "b"}, {"errorCheck": 5}, {"errorCheck": float("nan")}):
        with pytest.raises(ValueError):
            scheduling({**data, "rows": [{**row, **bad}]}, reference)
    counters["stop"]["limit"] = "max 100000"
    with pytest.raises(ValueError, match="quota"):
        scheduling(data, reference)


def test_full_wedge_guard_rechecks_rejected_edits_and_requires_fresh_draw():
    manifest = check_plan()["files"]["phone.json"]
    old = result("editor-regression-v3.json")
    new = result("editor-regression-v4.json")
    assert new["regressionDrawSha256"] == old["regressionDrawSha256"] == DRAW_HASH
    assert old["manifestSha256"] != new["manifestSha256"] == manifest
    assert all(row["action"] == "draft" for row in new["replayed"])
    zero = result("editor-zero-replay-v4.json")
    assert zero["pairs"] == 96 and zero["status"] == "passed"
    assert not zero["exceptions"]
    assert "met-388" in zero["by_time"]["720"]["drafts"]
    for report in (new, zero):
        assert report["manifestSha256"] == manifest
        shown = report["numerical"]["shown"]
        assert shown["counts_by_seconds"]["720"] == 0
        assert shown["counts_by_seconds"]["480"] == report["numerical"]["primary"]["curves"] // 4
        assert shown["clip_mismatches"] == 0
    assert len({check_plan()["seed"], prior()[0]["seed"], third_draw()["seed"], zero["seed"]}) == 4


def test_missing_eight_minute_edit_fails_the_stress_check():
    blocked = [{"accepted": False}, {"accepted": False}]
    assert audit(("x", 480), blocked, None, None) == {"draft": True, "invalid": True}
    assert audit(("x", 720), blocked, None, None) == {"draft": True, "invalid": False}


def test_recorded_joint_regression_was_scored_before_and_after():
    old = result("editor-joint-v3.json")
    new = result("editor-joint-v4.json")
    assert old["manifestSha256"] == third_draw()["files"]["phone.json"]
    assert new["manifestSha256"] == check_plan()["files"]["phone.json"]
    assert new["regressionDrawSha256"] == THIRD_DRAW
    assert old["status"] == "rejected"
    assert [(row["case"], row["seconds"]) for row in old["exceptions"]] == [
        ("joint-33", 720),
        ("joint-40", 720),
    ]
    assert old["numerical"]["shown"]["clip_mismatches"] == 2
    assert new["by_time"]["720"]["shown"] == 0
    assert old["seed"] == new["seed"] == third_draw()["seed"]
    assert new["status"] == "passed" and not new["exceptions"]
    for stage in ("primary", "refined"):
        assert new["numerical"][stage] == old["numerical"][stage]
    assert new["numerical"]["shown"]["clip_mismatches"] == 0
    assert new["by_time"]["480"]["shown"] == 98


def test_recorded_fourth_draw_has_linked_performance_and_fidelity_receipts():
    main = result("editor-results-v4.json")
    report = result("editor-profile-v4.json")
    original = result("editor-results-v1.json")
    assert main["drawSha256"] == report["drawSha256"] == sha(PLAN.read_bytes())
    assert main["sourceSha256"] == report["sourceSha256"] == original["sourceSha256"]
    assert main["ramp"]["gray8_limit"]["best_possible_pct"] > 0.8
    assert main["ramp"]["gray8_limit"]["over_0_8_pct"] > 0
    assert main["cpu"]["precision"] == main["webgl"]["precision"]
    for backend in ("cpu", "webgl"):
        evidence = report[backend]
        for group, old in (("original", True), ("profile", False)):
            version = original if old else main
            entry = evidence[group]
            assert entry["editorSha256"] == version["editorSha256"]
            assert entry["ms"]["cold"]["count"] == 9
            assert "SwiftShader" in entry["renderer"]
            assert sum(v["count"] for v in entry["stationaryMs"].values()) == 45
        for name in ("dense_replay", "dense-high_replay"):
            dense = evidence[name]
            assert dense["pss"]["intervalMs"] == 20 and dense["pss"]["missing"] == 0
            assert dense["timings"]["save"]["count"] == 10
            assert dense["timings"]["save_while_editing"]["count"] == 10
        assert evidence["quota"]["editorSha256"] == main["editorSha256"]
        for stage in ("editor", "stationary"):
            interval = evidence["quota"]["scheduler"][stage]
            assert interval["nr_periods"] > 0 and interval["usage_usec"] > 0
        assert main[backend]["pss"]["intervalMs"] == 100
        high = main[backend]["high_bit_edits"]
        assert high["sourceSha256"] == main[backend]["precision"]["large"]["inputSha256"]
        assert high["sourceSha256"] == main[backend]["high_bit_saves"]["sourceSha256"]
        assert high["timings"]["uncached"]["changed"] == 98
        assert high["timings"]["cache"]["ms"]["count"] == 96
        assert high["timings"]["cold"]["ms"]["count"] == 10
        assert "editing" in high["pss"]["stages"]
        assert high["previewCodes"] > main[backend]["images"]["requested"]["direct_codes"]
        for capture in ("save", "editing"):
            assert high[capture] == main["cpu"]["high_bit_edits"][capture]
            assert high[capture]["export_code_error"] == 0
            assert high[capture]["clip_mismatch_levels"] == 0
            assert high[capture]["export_render_pct"] < 0.8
            assert high[capture]["numerical_pct"] < 1
        for series in (
            main[backend],
            main[backend]["stress"],
            main[backend]["high_bit_saves"],
            high,
        ):
            assert series["pss"]["peak"] == max(series["pss"]["stages"].values())
            assert series["pss"]["missing"] == 0
            for phase in ("save", "save_while_editing"):
                timing = series["timings"][phase]
                assert (
                    timing["count"] == 10 and timing["download_event"]["worst"] <= timing["worst"]
                )
        for image in main[backend]["precision"].values():
            assert image["export_code_error"] == image["paired_preview_code_error"] == 0
            assert image["clip_mismatch_levels"] == 0 and image["numerical_pct"] < 1
            assert max(image["preview_render_pct"], image["export_render_pct"]) < 0.8
        for image in main[backend]["scalar"].values():
            assert image["export_code_error"] == 0
            assert image["clip_mismatch_levels"] == 0
        assert main[backend]["fallback"]["requested"]["preview_render_pct"] > 0.8
    assert report["cpu"]["software_replay"]["compositor"] == "disable-gpu"
    assert report["cpu"]["quota-soft"]["compositor"] == "disable-gpu"
    assert report["webgl"]["quota"]["scheduler"]["gl_error_check_ms"]["count"] == 54
    for path in (
        main["cpu"],
        main["webgl"],
        main["cpu"]["high_bit_edits"],
        main["webgl"]["high_bit_edits"],
        report["cpu"]["software_replay"],
    ):
        for phase in ("uncached", "cache", "drag"):
            row = path["timings"][phase]
            assert row["fps"] == 1000 * row["changed"] / row["elapsed_ms"]
        drag = path["timings"]["drag"]
        assert drag["completed"] == drag["ms"]["count"]
        assert drag["sent"] == drag["completed"] + drag["cancelled"] == 90
