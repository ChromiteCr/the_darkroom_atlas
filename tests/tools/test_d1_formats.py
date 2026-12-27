"""Regression checks on the training diagnostics, independent of real data."""

import numpy as np
import pytest

from tools.d1_formats import compare, load


def test_match_formats_on_common_exposures_only():
    # Parallel linear curves sampled over different exposures. Only [0, 1] overlaps.
    small = np.array([[-1, 0, 0.1], [0, 1, 1.1], [1, 2, 2.1]])
    roll = np.array([[0, 0.8, 0.7], [0.4, 1.2, 1.1], [2, 2.8, 2.7]])
    gap = compare(small, roll)
    assert gap.shape == (101, 2)
    np.testing.assert_allclose(gap[:, 0], 0.2)
    np.testing.assert_allclose(gap[:, 1], 0.4)
    with pytest.raises(ValueError, match="common exposure"):
        compare(small, roll + [1, 0, 0])


def test_incomplete_simulation_fails_instead_of_dropping_missing_points(tmp_path):
    (tmp_path / "csv").mkdir()
    f = tmp_path / "csv/kodak_tri_x_400_char_35mm_d76_08min.csv.csv"
    f.write_text("log_h,reference,simulated\n-1,0.2,0.3\n0,1,NaN\n")
    with pytest.raises(ValueError, match="finite"):
        load(tmp_path)


def test_overlay_keeps_start_values_and_only_requests_training_densities(monkeypatch, tmp_path):
    from darkroom_atlas.calibrate.fit import load_start_values, write_start_values
    from darkroom_atlas.validate import report
    from tools.d1_formats import generate

    overlay = tmp_path / "overlay.json"
    write_start_values(overlay, {"calibration:delta_cc": 0.125})
    calls = []

    def capture(material, context, directory, **kwargs):
        calls.append((material, directory, kwargs))

    monkeypatch.setattr(report, "validation_report", capture)
    generate(tmp_path / "report", overlay)
    ((material, directory, options),) = calls
    assert material == "kodak/tri-x-400" and directory == tmp_path / "report"
    values = load_start_values(options.pop("start"))
    assert values["calibration:delta_cc"] == 0.125
    assert "calibration:kodak/tri-x-400/s_abs" in values
    assert options == {"pairs": ["d-76", "t-max-dev"], "only": ["char-"]}
