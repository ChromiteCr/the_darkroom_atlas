"""Small synthetic checks for the D-76 training diagnostic."""

import json
import math

import pytest

from tools import d1_ci_study as study


def cell(name, temperature=20.0, seconds=375, error=0.04, n_class=1):
    sigma = 0.02 * math.sqrt(n_class)
    return {
        "id": name,
        "dev": "d-76",
        "kind": "table_ci",
        "film": study.TM,
        "agitation": "rotary",
        "tank": 250.0,
        "dilution": "stock",
        "temp": temperature,
        "format": "135",
        "x": [seconds],
        "sim": [0.56 + error],
        "ref": [0.56],
        "weight": [1.0],
        "sigma": [sigma],
        "chi2": (error / sigma) ** 2,
    }


def test_only_repeated_20c_cell_loses_weight_when_other_classes_are_recounted():
    cells = [
        cell("roll"),
        cell("sheet"),
        cell("warm roll", 22, 300, n_class=2),
        cell("warm sheet", 22, 300, n_class=2),
    ]
    assert sum(row["chi2"] for row in cells) == pytest.approx(12)
    distinct, chi2 = study.sensitivity(cells)
    assert len(distinct) == 2
    assert chi2 == pytest.approx(8)


def test_match_requires_identical_time_and_consistent_predictions():
    assert len(study.unique_cells([cell("roll"), cell("sheet", seconds=360)])) == 2
    with pytest.raises(ValueError, match="non-equivalent"):
        study.unique_cells([cell("roll"), cell("sheet", error=0.03)])


def test_common_aim_lower_bounds_use_mean_for_rms_and_midrange_for_max():
    cells = [cell("a", error=-0.04), cell("b", error=0.08), cell("c", error=0.08)]
    rms, maximum = study.common_aim_bounds(cells)
    assert rms == pytest.approx(math.sqrt((0.08**2 + 2 * 0.04**2) / 3))
    assert maximum == pytest.approx(0.06)


def test_invalid_prediction_and_cost_fail_before_reporting(tmp_path):
    path = tmp_path / "ledger.json"
    path.write_text(json.dumps([dict(cell("roll"), sim=[None], penalised=[0])]))
    with pytest.raises(ValueError, match="missing prediction for roll"):
        study.load(path)
    path.write_text(json.dumps([dict(cell("roll"), chi2=0)]))
    with pytest.raises(ValueError, match="invalid residuals in roll"):
        study.load(path)
