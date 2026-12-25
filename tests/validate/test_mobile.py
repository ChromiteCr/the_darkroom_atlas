"""Contract tests for D1.5a. No blind film records are used here."""

import copy
import json
import math
from pathlib import Path

import pytest
from scipy.stats import t

from darkroom_atlas.validate import mobile

EXAMPLE = Path(__file__).resolve().parents[2] / "docs" / "d1.5-measurement-example.json"


@pytest.fixture
def example():
    return json.loads(EXAMPLE.read_text(encoding="utf-8"))


@pytest.fixture
def matching(example):
    for record in example["observations"].values():
        record["values"]["luminance.highlight"][1] = 0.8
    return example


def _lock(sheet):
    plan = mobile.Protocol.model_validate(sheet["protocol"])
    sheet["protocol_hash"] = plan.digest()


def _assess(sheet):
    return mobile.assess(mobile.Worksheet.model_validate(sheet))


def _highlight(sheet):
    return _assess(sheet)["metrics"]["dose"]["preview"]["luminance.highlight"]


def test_worksheet_fails_on_one_equal_limit_despite_low_mean():
    result = mobile.assess_file(EXAMPLE)
    assert result["confidence"] == 0.95
    assert result["comparisons"] == 50
    assert not result["metrics_passed"]
    assert not result["passed"]
    assert result["status"] == "experimental"
    values = [s for view in result["metrics"]["dose"].values() for s in view.values()]
    assert len(values) == 50
    assert sum(s["passed"] for s in values) == 49
    assert sum(s["worst_pct"] for s in values) / len(values) == pytest.approx(0.1)
    assert result["metrics"]["dose"]["preview"]["luminance.highlight"][
        "upper_pct"
    ] == pytest.approx(5)
    assert "dose preview luminance.highlight: limit failed" in result["reasons"]


def test_metrics_cannot_approve_synthetic_or_unreviewed_data(matching):
    result = _assess(matching)
    assert result["metrics_passed"]
    assert not result["passed"]
    assert any("synthetic" in r for r in result["reasons"])
    matching["protocol"]["source"] = "physical"
    _lock(matching)
    result = _assess(matching)
    assert result["metrics_passed"]
    assert result["status"] == "experimental"
    assert not result["passed"]


def test_zero_approved_protocols():
    assert not mobile._APPROVED_PROTOCOLS


def test_strict_boundary_on_each_side(matching):
    for offset, accepted in ((0.04999, True), (0.05, False), (-0.05, False), (-0.05001, False)):
        for record in matching["observations"].values():
            record["values"]["luminance.highlight"][1] = 0.8 * (1 + offset)
        assert _highlight(matching)["passed"] is accepted


def test_reference_lower_bound_and_joint_bias(matching):
    meter = matching["protocol"]["instruments"]["luminance.highlight"]
    meter.update(reference_bound=0.02, output_bound=0.019)
    _lock(matching)
    result = _highlight(matching)
    assert result["worst_pct"] == 0
    assert result["upper_pct"] == pytest.approx(100 * 0.039 / 0.78)
    assert not result["passed"]


def test_simultaneous_roll_intervals(matching):
    # Individually under 1% error. The simultaneous interval is too wide to qualify.
    for x, record in zip((0.798, 0.800, 0.802), matching["observations"].values(), strict=True):
        record["values"]["luminance.highlight"][0] = x
    score = _highlight(matching)
    width = t.isf(0.05 / (4 * 50), 2) * 0.002 / math.sqrt(3)
    assert score["upper_pct"] == pytest.approx(100 * width / (0.8 - width))
    assert score["worst_pct"] < 1
    assert not score["passed"]


def test_independent_sample_size():
    n = mobile.required_pairs(0.002, 0.003, 50)
    assert n == 12
    assert t.isf(0.05 / 200, n - 1) * 0.002 / math.sqrt(n) <= 0.003
    assert t.isf(0.05 / 200, n - 2) * 0.002 / math.sqrt(n - 1) > 0.003
    assert mobile.required_pairs(0, 0.003, 50) == 2
    with pytest.raises(ValueError):
        mobile.required_pairs(0.01, 0, 50)


def test_complete_registration_preserves_multiplicity_when_case_missing(matching):
    extra = copy.deepcopy(matching["protocol"]["cases"]["dose"])
    extra["rolls"] = {"r1": "b1", "r2": "b2"}
    matching["protocol"]["cases"]["extra"] = extra
    _lock(matching)
    result = _assess(matching)
    assert result["comparisons"] == 100
    assert not result["metrics_passed"]
    assert any("missing rolls" in r for r in result["reasons"])


def test_zero_or_uncertain_reference_needs_absolute_rule(matching):
    for record in matching["observations"].values():
        record["values"]["luminance.highlight"] = [0, 0.00001, 0]
    assert _highlight(matching)["reason"] == "measurement floor unresolved"
    meter = matching["protocol"]["instruments"]["luminance.highlight"]
    meter["absolute_limit"] = 0.00002
    _lock(matching)
    score = _highlight(matching)
    assert score["passed"]
    assert "upper_pct" not in score
    meter["absolute_limit"] = 0.00001
    _lock(matching)
    assert not _highlight(matching)["passed"]
    meter.update(reference_bound=0.0002, absolute_limit=1)
    _lock(matching)
    assert _highlight(matching)["reason"] == "measurement floor unresolved"


@pytest.mark.parametrize("key", ["scene", "family", "recipe_hash"])
def test_no_overlap_between_splits(matching, key):
    cases = matching["protocol"]["cases"]
    cases["pilot"][key] = cases["dose"][key]
    with pytest.raises(ValueError, match="across splits"):
        _lock(matching)


@pytest.mark.parametrize("rolls", [{"roll-c": "other"}, {"other": "bath-d"}])
def test_units_disjoint(matching, rolls):
    matching["protocol"]["cases"]["pilot"]["rolls"] = rolls
    with pytest.raises(ValueError, match="distinct roll and bath"):
        _lock(matching)


def test_no_missing_case_types_or_removed_limits(matching):
    plan = matching["protocol"]
    pilot = plan["cases"].pop("pilot")
    with pytest.raises(ValueError, match="register"):
        _lock(matching)
    plan["cases"]["pilot"] = pilot
    del plan["instruments"]["mtf.30"]
    with pytest.raises(ValueError, match="instrument settings"):
        _lock(matching)


def test_unsupported_cannot_publish_values(matching):
    matching["unsupported"] = {"dose": "no rate law"}
    with pytest.raises(ValueError, match="unsupported"):
        _assess(matching)
    matching["observations"] = {}
    result = _assess(matching)
    assert result["status"] == "unsupported"
    assert not result["metrics_passed"]
    assert not result["metrics"]


def test_missing_metric_or_target_rejects_both_outputs(matching):
    del matching["observations"]["roll-c"]["values"]["mtf.20"]
    result = _assess(matching)
    assert not result["metrics_passed"]
    assert any("mtf.20" in r for r in result["reasons"])
    assert "mtf.20" not in result["metrics"]["dose"]["export"]


@pytest.mark.parametrize(
    "flag", ["clipping_matches", "polarity_matches", "detail_preserved", "registration_ok"]
)
def test_unscorable_controls(matching, flag):
    matching["observations"]["roll-c"][flag] = False
    result = _assess(matching)
    assert not result["metrics_passed"]
    assert any(flag in r for r in result["reasons"])


def test_reject_unregistered_record_and_duplicate_data(matching):
    obs = matching["observations"]
    obs["roll-c"]["record_hash"] = obs["roll-d"]["record_hash"]
    with pytest.raises(ValueError, match="duplicate physical"):
        _assess(matching)
    obs["roll-a"] = obs.pop("roll-c")
    with pytest.raises(ValueError, match="unexpected roll"):
        _assess(matching)


def test_protocol_digest_is_stable_and_sensitive_to_predeclared_settings(matching):
    plan = matching["protocol"]
    plan["instruments"] = dict(reversed(plan["instruments"].items()))
    assert _assess(matching)["protocol_hash"] == matching["protocol_hash"]
    plan["instruments"]["mtf.30"]["floor"] = 1
    with pytest.raises(ValueError, match="protocol hash"):
        _assess(matching)


@pytest.mark.parametrize("value", [None, True, "1", -1, 1.1, float("nan"), float("inf")])
def test_bad_transmission(matching, value):
    matching["observations"]["roll-c"]["values"]["transmission.shadow"][0] = value
    with pytest.raises(ValueError):
        _assess(matching)


def test_duplicate_keys_fail(tmp_path):
    source = tmp_path / "bad.json"
    source.write_text('{"observations": {"roll":1, "roll":2}}')
    with pytest.raises(ValueError, match="duplicate JSON key"):
        mobile.assess_file(source)


def test_in_memory_edit_requires_relocking(matching):
    sheet = mobile.Worksheet.model_validate(matching)
    sheet.protocol.instruments["speed"].floor = 20
    with pytest.raises(ValueError, match="protocol hash"):
        mobile.assess(sheet)


def test_extreme_inputs_raise_readable_error(matching):
    for row in matching["observations"].values():
        row["values"]["speed"] = [1e308] * 3
    with pytest.raises(ValueError, match="numerical range"):
        _assess(matching)
