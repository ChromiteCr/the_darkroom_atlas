from copy import deepcopy

import pytest

from tools.d1_reciprocity import compare


def test_lifetime_delta_is_relative_to_unmodified_start():
    data = {"a": {"film": "kodak/t-max-100", "x": [10.0], "ref": [0.5], "sim": [0.59]}}
    changed = deepcopy(data)
    changed["a"]["sim"] = [0.48]
    (result,) = compare(data, changed, {"a": 0.6})
    assert result[1:] == pytest.approx((10.0, 0.5, 0.09, -0.02, 0.01))
    changed["a"]["x"] = [1.0]
    with pytest.raises(ValueError, match="conditions"):
        list(compare(data, changed))


def test_unreachable_criterion_is_not_a_scored_exposure_error():
    control = {"a": {"film": "kodak/tri-x-400", "x": [0.0001], "ref": [0.5], "sim": [0.4]}}
    updated = deepcopy(control)
    updated["a"].update(sim=[None], penalised=[0])
    (row,) = compare(control, updated)
    assert row[4] is None
    updated["a"]["penalised"] = []
    with pytest.raises(ValueError, match="without an objective penalty"):
        list(compare(control, updated))
