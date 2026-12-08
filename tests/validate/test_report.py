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
TM = "kodak/t-max-100"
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
    # nothing scored is never validated
    assert report._PairReport("m", "d", "training").status == "not_scored"
    unscored = report._PairReport("m", "d", "training")
    unscored.rows.append(report._row("m x d", "toe_density", "c", 0.01, "training", "D"))
    assert unscored.rows[0].passed is None and unscored.status == "not_scored"


def test_only_matching_nothing_is_not_validated(tmp_path, monkeypatch, ctx, library):
    monkeypatch.setattr(report, "_run_strips", _fake_strips(library))
    path = report.validation_report(TX, ctx, tmp_path, pairs=["d-76"], only=["no-such-item"])
    row = next(
        ln
        for ln in path.read_text(encoding="utf-8").splitlines()
        if ln.startswith("| kodak/tri-x-400 x d-76 |")
    )
    assert "validated" not in row and "未评分" in row


def test_held_out_refuses_without_frozen_record(tmp_path, ctx):
    with pytest.raises(report.FreezeError, match="no frozen calibration record"):
        report.validation_report(TM, ctx, tmp_path, held_out=True)
    assert not (tmp_path / "report.md").exists()


def test_unknown_material(tmp_path, ctx):
    with pytest.raises(ValueError, match="unknown material"):
        report.validation_report("nope/none", ctx, tmp_path)


def test_reciprocity_scored_under_kodaks_development(tmp_path, monkeypatch, ctx):
    """Spec 6.8: the scored stops use each row's development change, the same percentages as
    the objective; rows with a change also show the stops at standard development."""
    from types import SimpleNamespace

    from darkroom_atlas.validate import metrics

    calls = []

    def fake(condition, times, ctx, *, development_change=True, development_percent=None, **kw):
        calls.append((float(times[0]), development_percent, development_change))
        pct = (
            np.zeros(len(times)) if development_percent is None else np.asarray(development_percent)
        )
        stops = np.log2(1.0 + np.asarray(times) / 0.1) - np.log2(1.0 + pct / 100.0)
        return SimpleNamespace(stops=stops[:, None] + np.zeros((1, 2)))

    monkeypatch.setattr(metrics, "reciprocity", fake)
    path = report.validation_report(TX, ctx, tmp_path, pairs=["d-76"], only=["reciprocity"])
    paired = {t: p[0] for t, p, _ in calls if p is not None}
    assert paired == {1e-4: 15.0, 1e-3: 10.0, 0.01: 0.0, 0.1: 0.0, 1.0: -10.0, 10.0: -20.0}
    standard = sorted(t for t, p, change in calls if p is None and change is False)
    assert standard == [1e-4, 1e-3, 1.0, 10.0]  # only the rows with a change
    text = path.read_text(encoding="utf-8")
    assert "## 倒易律与 Kodak 表" in text
    row = next(ln for ln in text.splitlines() if ln.startswith("| 10 |"))
    cells = [c.strip() for c in row.strip("|").split("|")]
    assert cells[2:] == ["训练", "2", "-20 %", f"{math.log2(101) + math.log2(1.25):.3g}",
                         f"{math.log2(101):.3g}"]  # fmt: skip
    row = next(ln for ln in text.splitlines() if ln.startswith("| 0.1 |"))
    assert row.rstrip().endswith("| 无 | 1 | — |")
    table = (tmp_path / "csv" / "reciprocity.csv").read_text(encoding="utf-8").splitlines()
    assert table[0].startswith("indicated_time_s,kodak_stops,development_change_percent")
    assert len(table) == 7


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
        # later than any packaged record: "the newest record" is this one
        "created_utc": datetime(2100, 1, 1, tzinfo=UTC),
        "model_version": "D1e",
        "git_commit": "c" * 40,
        "profile": "calibration",
        "stages": [],
        "parameters": [],
        "singular_values": {},
        "training_set_sha256": h,
        "thresholds": report.thresholds_payload(),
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


def _pin_freeze(monkeypatch, *, commit="c" * 40, clean=True, metrics="ab" * 32):
    monkeypatch.setattr(report, "_git_state", lambda ignore=None: (commit, clean))
    # other people edit validate/metrics.py while the suite runs: pin its hash
    monkeypatch.setattr(report, "metrics_code_sha256", lambda: metrics)


@pytest.mark.parametrize(
    ("pin", "over", "match"),
    [
        ({"clean": False}, {}, "work tree is not clean"),
        ({"commit": "d" * 40}, {}, "commit dddddddddd differs"),
        ({}, {"split_registry_sha256": "ef" * 32}, "split_registry_sha256 differs"),
        ({"metrics": "12" * 32}, {}, "metrics_code_sha256 differs"),
        ({}, {"thresholds": {"x": 1}}, "thresholds differ"),
    ],
)
def test_held_out_refuses_mismatched_freeze(tmp_path, monkeypatch, data_copy, pin, over, match):
    from darkroom_atlas.validate.splits import registry_sha256

    _pin_freeze(monkeypatch, **pin)
    rec = _frozen_record(**{"split_registry_sha256": registry_sha256(), **over})
    report.write_record(data_copy, rec)
    ctx = RunContext(library=data_copy)
    with pytest.raises(report.FreezeError, match="spec 8.4 step 4") as err:
        report.validation_report(TM, ctx, tmp_path / "r", held_out=True)
    assert match in str(err.value) and ";" not in str(err.value)  # exactly one problem
    assert not data_copy.calibration_record("t1").held_out_evaluated


@pytest.mark.parametrize(
    ("material", "kw", "match"),
    [
        (TM, {"pairs": ["xtol"]}, "cannot be partial"),
        (TM, {"only": ["char"]}, "cannot be partial"),
        (TX, {}, "no held-out pairs"),
    ],
)
def test_held_out_refusals_leave_record_unchanged(
    tmp_path, monkeypatch, data_copy, material, kw, match
):
    from darkroom_atlas.validate.splits import registry_sha256

    _pin_freeze(monkeypatch)
    rec = _frozen_record(split_registry_sha256=registry_sha256())
    report.write_record(data_copy, rec)
    ctx = RunContext(library=data_copy)
    with pytest.raises(ValueError, match=match):
        report.validation_report(material, ctx, tmp_path / "r", held_out=True, **kw)
    assert data_copy.calibration_record("t1") == rec
    assert not (tmp_path / "r" / "report.md").exists()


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
    _pin_freeze(monkeypatch)
    record = _frozen_record(split_registry_sha256=registry_sha256())
    report.write_record(data_copy, record)
    ctx = RunContext(library=data_copy)
    tm = TM
    # refused partial and Tri-X runs do not use up the one evaluation
    for material, kw in ((TX, {}), (tm, {"pairs": ["xtol"]})):
        with pytest.raises(ValueError):
            report.validation_report(material, ctx, tmp_path / "x", held_out=True, **kw)
    assert data_copy.calibration_record("t1") == record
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


def _parameter(name, value):
    from darkroom_atlas.data.models import ParameterResult

    return ParameterResult(
        name=name,
        value=value,
        unit="1",
        transform="linear",
        sigma_transformed=0.1,
        interval=None,
        method="covariance",
        at_bound=False,
        identifiable=True,
    )


def _git_answers(status, *, head="c" * 40, diff=""):
    """A stand-in for ``report._git`` in a checkout whose top is ``/repo``."""

    def git(*args):
        if args[:2] == ("rev-parse", "HEAD"):
            return head + "\n"
        if args[:2] == ("rev-parse", "--show-toplevel"):
            return "/repo\n"
        if args[0] == "status":
            return status
        if args[0] == "diff":
            return diff
        raise AssertionError(args)

    return git


@pytest.mark.parametrize(
    ("status", "clean"),
    [
        ("", True),
        (" M data/calibration/t1.yaml\n", True),
        ("?? data/calibration/t1.yaml\n", True),
        (" M data/calibration/t1.yaml\n M src/x.py\n", False),
        ("?? data/calibration/other.yaml\n", False),
    ],
)
def test_git_state_leaves_the_record_out(monkeypatch, status, clean):
    from pathlib import Path

    monkeypatch.setattr(report, "_git", _git_answers(status))
    record = Path("/repo/data/calibration/t1.yaml")
    assert report._git_state(record) == ("c" * 40, clean)
    assert report._git_state() == ("c" * 40, status == "")


def test_changed_since_leaves_the_record_out(monkeypatch):
    from pathlib import Path

    record = Path("/repo/data/calibration/t1.yaml")
    monkeypatch.setattr(report, "_git", _git_answers("", diff="data/calibration/t1.yaml\n"))
    assert report._changed_since("c" * 40, record) == []
    assert report._changed_since("c" * 40) == ["data/calibration/t1.yaml"]
    monkeypatch.setattr(report, "_git", lambda *args: None)
    assert report._changed_since("c" * 40, record) is None


@pytest.mark.parametrize(("changed", "refused"), [([], False), (["src/x.py"], True), (None, True)])
def test_check_freeze_accepts_a_later_commit_of_the_record_alone(monkeypatch, changed, refused):
    """After the freeze only the record may be committed: nothing else may differ."""
    from darkroom_atlas.validate.splits import registry_sha256

    _pin_freeze(monkeypatch, commit="d" * 40)
    monkeypatch.setattr(report, "_changed_since", lambda commit, ignore=None: changed)
    rec = _frozen_record(split_registry_sha256=registry_sha256())
    if refused:
        with pytest.raises(report.FreezeError, match="commit dddddddddd differs"):
            report._check_freeze(rec, after_unblinding=False)
    else:
        assert report._check_freeze(rec, after_unblinding=False) is rec


def test_freeze_record_writes_thresholds_hashes_and_commit(monkeypatch, data_copy):
    from darkroom_atlas.validate.splits import registry_sha256

    _pin_freeze(monkeypatch, commit="e" * 40)
    open_record = _frozen_record(
        frozen=False, thresholds={}, split_registry_sha256=None, metrics_code_sha256=None
    )
    report.write_record(data_copy, open_record)
    frozen = report.freeze_record(data_copy)
    assert frozen == data_copy.calibration_record("t1")
    assert frozen.frozen and frozen.git_commit == "e" * 40
    assert frozen.thresholds == report.thresholds_payload()
    assert frozen.split_registry_sha256 == registry_sha256()
    assert frozen.metrics_code_sha256 == "ab" * 32
    # the frozen record passes the check of the held-out evaluation at the same commit
    assert report._check_freeze(frozen, after_unblinding=False) is frozen
    with pytest.raises(report.FreezeError, match="already frozen"):
        report.freeze_record(data_copy, "t1")


@pytest.mark.parametrize(
    ("pin", "over", "match"),
    [
        ({"clean": False}, {}, "clean and committed"),
        ({"commit": None}, {}, "clean and committed"),
        (
            {},
            {"parameters": [("chemistry/kinetics:barriers.u_gel", 1.234)]},
            "not in the data files",
        ),
    ],
)
def test_freeze_record_refusals_leave_the_record_open(monkeypatch, data_copy, pin, over, match):
    _pin_freeze(monkeypatch, **pin)
    over = dict(over)
    over["parameters"] = [_parameter(n, v) for n, v in over.get("parameters", [])]
    open_record = _frozen_record(
        frozen=False, thresholds={}, split_registry_sha256=None, metrics_code_sha256=None, **over
    )
    report.write_record(data_copy, open_record)
    with pytest.raises(report.FreezeError, match=match):
        report.freeze_record(data_copy)
    assert data_copy.calibration_record("t1") == open_record


def test_freeze_record_needs_a_record(data_copy):
    import shutil

    shutil.rmtree(data_copy.root / "calibration", ignore_errors=True)  # packaged records
    with pytest.raises(report.FreezeError, match="no calibration record"):
        report.freeze_record(data_copy)


def test_freeze_record_accepts_written_values(monkeypatch, data_copy):
    from darkroom_atlas.calibrate.parameters import parameter_value

    _pin_freeze(monkeypatch)
    name = "chemistry/kinetics:barriers.u_gel"
    open_record = _frozen_record(
        frozen=False,
        thresholds={},
        split_registry_sha256=None,
        metrics_code_sha256=None,
        parameters=[_parameter(name, parameter_value(data_copy, name))],
    )
    report.write_record(data_copy, open_record)
    assert report.freeze_record(data_copy).frozen
