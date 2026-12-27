"""Small synthetic regressions for D1 residual aggregation."""

import numpy as np
import pytest

from tools.d1_residuals import summarize


def test_summary_pools_points_and_sums_weighted_cost_without_deduplication():
    row = {
        "film": "f",
        "dev": "d",
        "kind": "table_ci",
        "id": "shared",
        "ref": [0.56],
        "sim": [0.56],
        "chi2": 0.0,
    }
    result = summarize([row, {**row, "sim": [0.66], "chi2": 6.25}])
    summary = result["f", "d", "table_ci"]
    assert summary == pytest.approx((2, 6.25, 0.05, np.sqrt(0.005), 0.1))


def test_summary_rejects_invalid_simulation():
    row = {"film": "f", "dev": "d", "kind": "density", "ref": [1.0], "sim": [np.nan], "chi2": 0.0}
    with pytest.raises(ValueError, match="Nonfinite"):
        summarize([row])


def test_explicit_penalty_preserves_cost_and_count_but_cannot_give_a_finite_rms():
    row = {
        "film": "film",
        "dev": "d",
        "kind": "ci",
        "ref": [0.5, 0.7],
        "sim": [0.5, None],
        "penalised": [1],
        "chi2": 625.0,
    }
    n, cost, mean, rms, maximum = summarize([row])["film", "d", "ci"]
    assert (n, cost) == (2, 625.0)
    assert np.isnan([mean, rms, maximum]).all()
