"""Validation report (spec D1 8.1-8.4): generation, the NaN rule and the held-out freeze."""

import math

import numpy as np
import pytest
from scipy.interpolate import PchipInterpolator

from darkroom_atlas.data.library import Library
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.validate import report
from darkroom_atlas.validate.sensitometer import StripResult

TX = "kodak/tri-x-400"
CURVE = f"{TX}/char-35mm-d76-08min.csv"


@pytest.fixture(scope="module")
def library() -> Library:
    return Library()


@pytest.fixture
def ctx(library) -> RunContext:
    return RunContext(library=library)


def _fake_strips(library, *, nan=False):
    curve = library.reference_curve(CURVE)
    pchip = PchipInterpolator(curve.x, curve.y, extrapolate=False)
    grid = np.arange(-4.0, 1.0001, 0.05)

    def density() -> np.ndarray:
        d = np.where(grid < curve.x[0], curve.y[0], np.where(grid > curve.x[-1], curve.y[-1], 0.0))
        inside = (grid >= curve.x[0]) & (grid <= curve.x[-1])
        d[inside] = pchip(grid[inside])
        return d

    def run(conditions, ctx):
        out = []
        for cond in conditions:
            n = len(cond.times_s)
            d = np.tile(density(), (n, 1))
            if nan:
                d[:] = np.nan
            fog = np.full(n, float(curve.y[0]))
            out.append(StripResult(cond, grid, np.array(cond.times_s), d, d, fog, fog))
        return out

    return run


def _partial(ctx, out, **kw):
    return report.validation_report(
        TX, ctx, out, pairs=["d-76"], only=["char-35mm-d76-08min"], **kw
    )


def test_report_generates(tmp_path, monkeypatch, ctx, library):
    monkeypatch.setattr(report, "_run_strips", _fake_strips(library))
    path = _partial(ctx, tmp_path)
    assert path == tmp_path / "report.md" and path.is_file()
    text = path.read_text(encoding="utf-8")
    assert "# 验证报告" in text and "validated" in text
    assert "density_rms" in text and "left_end_density" in text
    assert list(tmp_path.glob("*.svg")) and list((tmp_path / "csv").glob("*.csv"))
    assert (tmp_path / "data_hashes.csv").is_file()


def test_status_validated_for_exact_model(tmp_path, monkeypatch, ctx, library):
    monkeypatch.setattr(report, "_run_strips", _fake_strips(library))
    text = _partial(ctx, tmp_path).read_text(encoding="utf-8")
    row = [ln for ln in text.splitlines() if ln.startswith("| kodak/tri-x-400 x d-76 |")]
    assert row and "validated（训练拟合）（部分）" in row[0]


def test_nan_metric_fails_pair(tmp_path, monkeypatch, ctx, library):
    monkeypatch.setattr(report, "_run_strips", _fake_strips(library, nan=True))
    text = _partial(ctx, tmp_path).read_text(encoding="utf-8")
    row = next(ln for ln in text.splitlines() if ln.startswith("| kodak/tri-x-400 x d-76 |"))
    assert "| failed" in row and "density_rms" in row
    assert "NaN" in text


def test_pair_status_rule():
    pair = report._PairReport("m", "d", "training")
    pair.rows.append(report._row("m x d", "density_rms", "c", math.nan, "training", "D"))
    assert pair.status == "failed" and "density_rms:c" in pair.failed_metrics()[0]
    ok = report._PairReport("m", "d", "training")
    ok.rows.append(report._row("m x d", "density_rms", "c", 0.01, "training", "D"))
    assert ok.status == "validated"
    assert report._PairReport("m", "d", "predicted").status == "predicted"


def test_held_out_refuses_without_frozen_record(tmp_path, ctx):
    with pytest.raises(report.FreezeError, match="no frozen calibration record"):
        report.validation_report(TX, ctx, tmp_path, held_out=True)
    assert not (tmp_path / "report.md").exists()


def test_unknown_material(tmp_path, ctx):
    with pytest.raises(ValueError, match="unknown material"):
        report.validation_report("nope/none", ctx, tmp_path)


def test_thresholds_hash_is_stable():
    assert report.thresholds_sha256() == report.thresholds_sha256()
    assert len(report.metrics_code_sha256()) == 64


def _frozen_record(run_id="t1", **over):
    from datetime import UTC, datetime

    from darkroom_atlas.data.models import CalibrationRecord

    h = "ab" * 32
    base = {
        "schema_version": 1,
        "run_id": run_id,
        "created_utc": datetime(2026, 12, 1, tzinfo=UTC),
        "model_version": "D1e",
        "git_commit": "c" * 40,
        "profile": "calibration",
        "stages": [],
        "parameters": [],
        "singular_values": {},
        "training_set_sha256": h,
        "thresholds": {"x": 1},
        "split_registry_sha256": h,
        "metrics_code_sha256": h,
        "frozen": True,
    }
    return CalibrationRecord(**{**base, **over})


@pytest.fixture
def data_copy(tmp_path):
    import shutil

    root = tmp_path / "data"
    shutil.copytree(Library().root, root)
    return Library(root)


def test_held_out_refuses_mismatched_freeze(tmp_path, data_copy):
    report.write_record(data_copy, _frozen_record())
    ctx = RunContext(library=data_copy)
    with pytest.raises(report.FreezeError, match="differs"):
        report.validation_report(TX, ctx, tmp_path / "r", held_out=True)


def _logistic_strips(conditions, ctx):
    grid = np.arange(-4.0, 1.0001, 0.05)
    out = []
    for c in conditions:
        d = np.array(
            [0.1 + 2.2 / (1 + np.exp(-3 * (grid + 1.5))) * (0.5 + t / 900) for t in c.times_s]
        )
        out.append(StripResult(c, grid, np.array(c.times_s), d, d, d[:, 0], d[:, 0]))
    return out


@pytest.mark.slow
def test_held_out_evaluates_once_and_marks_record(tmp_path, monkeypatch, data_copy):
    from darkroom_atlas.validate.splits import registry_sha256

    monkeypatch.setattr(report, "_run_strips", _logistic_strips)
    monkeypatch.setattr(report, "_git_state", lambda: ("c" * 40, True))
    # other people edit validate/metrics.py while the suite runs: pin its hash
    monkeypatch.setattr(report, "metrics_code_sha256", lambda: "ab" * 32)
    record = _frozen_record(split_registry_sha256=registry_sha256())
    report.write_record(data_copy, record)
    ctx = RunContext(library=data_copy)
    tm = "kodak/t-max-100"
    path = report.validation_report(tm, ctx, tmp_path / "r", held_out=True)
    assert "主指标：留出预测误差" in path.read_text(encoding="utf-8")
    saved = data_copy.calibration_record("t1")
    assert saved.held_out_evaluated
    held = {s.developer_id: s for s in saved.pair_statuses if s.tier == "held_out"}
    assert set(held) == {"xtol", "hc-110-pre2019", "t-max-dev"}
    assert all(s.status == "failed" and s.failed_metrics for s in held.values())
    assert all(s.headline is not None for s in held.values())
    with pytest.raises(report.FreezeError, match="already evaluated"):
        report.validation_report(tm, ctx, tmp_path / "r2", held_out=True)
    report.validation_report(tm, ctx, tmp_path / "r3", held_out=True, after_unblinding=True)
    assert "解盲后" in (tmp_path / "r3" / "report.md").read_text(encoding="utf-8")
