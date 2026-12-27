"""Fast checks on the T-Max experiment design and recorded estimates."""

import csv
import math
from pathlib import Path

import pytest

from tools import tmax_granularity as study


def test_grain_sweep_changes_one_coordinate_and_records_sampling_uncertainty():
    csv_file = Path(__file__).resolve().parents[2] / "docs/research/d1/tmax_granularity.csv"
    with csv_file.open() as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 14
    baseline = {}
    for row, (inputs, case, values) in zip(rows, study.experiments(study.STAGE_A), strict=True):
        assert (row["inputs"], row["case"]) == (inputs, case)
        if case == "baseline":
            baseline[inputs] = values
        else:
            key = {"t": study.THICKNESS, "AR": study.ASPECT, "sigma": study.SIGMA}[
                case.split("_")[0]
            ]
            assert {k for k in values if values[k] != baseline[inputs][k]} == {key}
        assert float(row["d50_um"]) == pytest.approx(values[study.ASPECT] * values[study.THICKNESS])
        assert float(row["sample_se"]) == pytest.approx(
            float(row["g_sampled"]) / math.sqrt(2 * (int(row["apertures"]) - 1))
        )
        assert float(row["d_rmse"]) ** 2 == pytest.approx(
            sum(float(row[f"d_rmse_{s}s"]) ** 2 for s in (360, 450, 600)) / 3
        )
        assert bool(row["warnings"]) == (float(row["truncated_fraction"]) > 1e-3)
