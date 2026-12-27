"""Fast checks for the training MTF diagnostic without fitting or developing film."""

import json
from types import SimpleNamespace

import numpy as np
import pytest

from darkroom_atlas.optics.halation import halation_fraction, halation_otf
from darkroom_atlas.optics.stack import BaseOptics
from tools.d1_mtf import compare, panel_otf


def test_panel_otf_recovers_fraction_and_oscillatory_tail():
    base = BaseOptics(127, 1.48, 0.1, 0)
    assert panel_otf(0, base, 24) == pytest.approx(halation_fraction(base), abs=1e-13)
    assert panel_otf(0.05, base, 24) == pytest.approx(halation_otf([0.05], base)[0], abs=1e-13)
    assert panel_otf(0.15, base, 24) == pytest.approx(panel_otf(0.15, base, 12), abs=1e-13)


def test_mtf_comparison_rejects_shifted_frequency_grid(tmp_path):
    obs = SimpleNamespace(
        item_id="example",
        x=np.array([30]),
        y=np.array([75]),
        sigma=np.array([2]),
        weight=np.array([1]),
    )
    row = {
        "id": "example",
        "dev": "d-76",
        "kind": "mtf",
        "x": [30],
        "ref": [75],
        "sim": [73],
        "sigma": [2],
        "weight": [1],
        "chi2": 1,
    }
    a, b = tmp_path / "a.json", tmp_path / "b.json"
    a.write_text(json.dumps([row]))
    b.write_text(json.dumps([{**row, "sim": [77]}]))
    np.testing.assert_array_equal(compare(obs, [a, b]), [77])
    b.write_text(json.dumps([{**row, "x": [40]}]))
    with pytest.raises(AssertionError):
        compare(obs, [a, b])
