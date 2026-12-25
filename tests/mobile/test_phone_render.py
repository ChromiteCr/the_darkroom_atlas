"""Rendering bounds include both edges of the editor's input rounding cells."""

import json
import shutil

import numpy as np
import pytest

from tools.check_phone_editor import continuous_readout, local_readout
from tools.check_phone_render import INPUTS, MOBILE, OUTPUT, STOPS, envelope, javascript
from tools.phone_photo_reference import PLAN, sha


def curve(ev):
    table = json.loads((MOBILE / "trix.json").read_bytes())
    return {**table, "curve": table["grid"][2][2][0], "ev": ev}


@pytest.mark.skipif(not shutil.which("node"), reason="requires Node")
def test_continuous_render_includes_both_rounding_edges():
    record = curve(0)
    (actual,) = javascript([record["curve"]], 0)
    peaks = envelope(record, actual)
    assert set(peaks) == {"input", "png16", "rgba16f", "rgba8"}
    assert all(peaks[label]["pct"] < 0.8 for label in ("input", "png16", "rgba16f"))
    assert peaks["rgba8"]["pct"] > 0.8
    for label, peak in peaks.items():
        code = peak["code"]
        assert abs(peak["input_y"] * 65535 - code) <= 0.5
        target = continuous_readout(record, np.array([peak["input_y"]]))[0]
        assert target == peak["target_y"]
        value = (
            continuous_readout(record, np.array([code / 65535]))[0]
            if label == "input"
            else OUTPUT[label][actual[code]]
        )
        assert value == peak["decoded_y"]
        assert 100 * abs(value / target - 1) == pytest.approx(peak["pct"], abs=1e-12)
    # Cross-check the extremum with independent interior samples, plus black,
    # white, the first boundary and the last boundary.
    for offset in [-0.5, -0.438, 0, 0.18, 0.5]:
        y = np.clip((INPUTS + offset) / 65535, 0, 1)
        target = continuous_readout(record, y)
        for label, decoded in OUTPUT.items():
            assert 100 * np.max(abs(decoded[actual] / target - 1)) <= peaks[label]["pct"] + 1e-12
    corrupted = actual.copy()
    corrupted[4105] -= 1
    with pytest.raises(AssertionError):
        envelope(record, corrupted)


def test_local_render_bound_rejects_clipping_or_reversed_strip():
    # Stock D-76 at +3 EV reaches white. Never present its clipped interval
    # as evidence for a screen requiring the entire curve to be below white.
    record = curve(3)
    codes, linear = local_readout(record, INPUTS)
    assert linear[-1] > 1
    with pytest.raises(ValueError, match="clipping"):
        envelope(record, codes)
    record = curve(0)
    record["curve"].reverse()
    with pytest.raises(ValueError, match="invalid"):
        envelope(record, codes)


def test_archived_input_bound_covers_each_shown_curve_and_ev():
    results = json.loads(PLAN.with_name("editor-results-v4.json").read_bytes())
    bound = json.loads(PLAN.with_name("editor-render-v4.json").read_bytes())
    assert bound["editorSha256"] == results["editorSha256"]
    assert bound["manifestSha256"] == json.loads(PLAN.read_bytes())["files"]["phone.json"]
    assert bound["drawSha256"] == sha(PLAN.read_bytes())
    assert bound["curves"] == results["numerical"]["shown"]["curves"]
    assert bound["stops"] == len(STOPS) == 61
    assert bound["bins"] == bound["curves"] * bound["stops"] * 65536
    maximum = bound["maximum"]
    assert set(maximum) == {"input", *OUTPUT}
    for label, point in maximum.items():
        assert point["ev"] in STOPS
        assert 0 < point["decoded_y"] <= 1 and 0 < point["target_y"] < 1
        assert point["pct"] == pytest.approx(100 * abs(point["decoded_y"] / point["target_y"] - 1))
        assert 0 <= point["code"] <= 65535
        assert abs(point["input_y"] * 65535 - point["code"]) <= 0.5
        assert (point["pct"] < 0.8) == (label != "rgba8")
