"""Guard the denominator, precision and revision identity of the live replay."""

import json

import numpy as np
import pytest

from tools.check_phone_editor import decode, gray8_limit
from tools.check_phone_slider import plan, trace
from tools.phone_photo_reference import PLAN


def test_8bit_bound_compares_all_possible_grayscale_outputs():
    values = np.geomspace(1e-5, 1, 65536)
    expected = np.full_like(values, np.inf)
    for v in decode(np.arange(256), 255):
        np.minimum(expected, 100 * np.abs(v / values - 1), out=expected)
    result = gray8_limit(values)
    assert result["worst_input"] == np.argmax(expected)
    assert result["over_0_8_pct"] == np.count_nonzero(expected > 0.8)
    assert result["best_possible_pct"] == expected.max()
    assert result["best_possible_pct"] == min(result["adjacent_errors_pct"])
    exact = np.resize(decode(np.arange(1, 256), 255), 65536)
    assert gray8_limit(exact)["best_possible_pct"] == 0
    values[42] = np.nan
    with pytest.raises(ValueError, match="positive"):
        gray8_limit(values)


def test_sweep_has_a_separate_probe_seed_and_preserves_both_boundaries():
    selection = plan()
    assert selection["seed"] != json.loads(PLAN.read_bytes())["seed"]
    pairs = selection["metol_kbr_g_per_l"]
    assert len(pairs) == len(set(map(tuple, pairs.values()))) == 451
    assert [pairs[f"met-{i}"] for i in range(300, 501)] == [[x / 200, 0] for x in range(300, 501)]
    assert [pairs["met-325"], *(pairs[f"br-{i}"] for i in range(1, 251))] == [
        [1.625, x / 1000] for x in range(251)
    ]


def test_cancelled_superseded_and_repeated_frames_do_not_inflate_fps():
    keys = [f"met-{i}" for i in range(300, 305)]
    pairs = {k: [i / 200, 0] for i, k in enumerate(keys, 300)}
    records = {(k, 480): {"checksum": k} for k in keys}
    images = dict(zip(keys, [(1, 1), (2, 2), (3, 3), (4, 3), (5, 4)], strict=True))
    rows = [
        {"key": k, "met": pairs[k][0], "br": 0, "start": i * 25, "id": 50 + i}
        for i, k in enumerate(keys)
    ]
    group = {
        "axis": "met",
        "hz": 40,
        "elapsed": 125,
        "cancelled": 1,
        "discarded": 1,
        "preview": {"error": 0, "revision": 54, "w": 1100, "h": 825, "storage": "rgba16f"},
        "rows": rows,
    }
    for i in range(1, 5):
        rows[i].update(checksum=keys[i], workerMs=9, readyMs=15)
        if i > 1:
            rows[i].update(frameMs=23, stored=True, coarse=i != 3)
    result = trace(group, pairs, records, images)
    assert result["sent"] == 5 and result["completed"] == 4
    assert result["cancelled"] == result["superseded"] == 1
    assert result["opportunities"] == result["changed16f"] == 3
    assert result["changedBoth"] == 2
    assert result["fps"] == result["nonoverlap_fps"] == 16
    longer = rows.copy()
    longer[2] = {**rows[2], "frameMs": 25}
    overlapped = trace({**group, "rows": longer}, pairs, records, images)
    assert overlapped["opportunities"] == 3 and overlapped["overlapping_tasks"] == 1
    assert overlapped["frame_ms"]["worst"] == 25
    longer[3] = {**rows[3], "frameMs": 26}
    overlapped = trace({**group, "rows": longer}, pairs, records, images)
    assert overlapped["overlapping_tasks"] == 2
    # With both intermediate images excluded the last frame restores
    # exactly the starting image and cannot count as a change.
    assert overlapped["fps"] == 16 and overlapped["nonoverlap_fps"] == 0
    with pytest.raises(ValueError, match="incomplete"):
        trace({**group, "cancelled": 0}, pairs, records, images)
    with pytest.raises(ValueError, match="incomplete"):
        trace({**group, "hz": 0}, pairs, records, images)
    with pytest.raises(ValueError, match="missing"):
        trace({**group, "rows": rows[1:]}, pairs, records, images)
    for index, patch, message in [
        (0, {"stored": True}, "without a frame"),
        (2, {"checksum": keys[3]}, "changed between sweeps"),
        (2, {"readyMs": 24}, "without completed"),
        (2, {"id": 51}, "stale"),
        (3, {"coarse": True}, "miscounted"),
        (4, {"met": 2}, "stale"),
    ]:
        items = rows.copy()
        items[index] = {**rows[index], **patch}
        with pytest.raises(ValueError, match=message):
            trace({**group, "rows": items}, pairs, records, images)
