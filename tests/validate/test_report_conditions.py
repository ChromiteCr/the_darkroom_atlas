"""Synthetic validation reports with shared rows, shared strips and different snapshots."""

import csv
import math
from datetime import UTC, datetime
from types import SimpleNamespace

import numpy as np
import pytest

from darkroom_atlas.data.library import Library
from darkroom_atlas.data.models import Agitation, CalibrationRecord, Tank
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.validate import metrics, reference, report, splits
from darkroom_atlas.validate.conditions import Condition, ConditionedItem
from darkroom_atlas.validate.reference import Observation
from darkroom_atlas.validate.sensitometer import StripResult

TM = "kodak/t-max-100"
TX = "kodak/tri-x-400"


def _condition(dev, seconds, *, temp=20.0, film=TM, ml=473.0, dilution="stock"):
    return Condition(
        material_id=film,
        film_format="135",
        developer=dev,
        dilution=dilution,
        temperature_c=temp,
        agitation=Agitation(method="inversion", interval_s=30, duration_s=5),
        times_s=seconds,
        tank=Tank(volume_ml=ml),
    )


def _cell(t, *, name="row", aim=0.56, dev="xtol", **kwargs):
    condition = _condition(dev, (t,), **kwargs)
    return Observation("table_ci", name, condition, [t], [aim], [0.01], [1], 1)


@pytest.fixture
def strips(monkeypatch):
    """CI is time in seconds / 1000. No physical simulation or reference files."""
    calls = []

    def simulate(conditions, ctx):
        calls.extend(conditions)
        return [
            SimpleNamespace(
                times_s=c.times_s,
                log_h=np.array([0.0, 1.0]),
                visual=np.array([[0.0, t / 1000] for t in c.times_s]),
                base_fog_visual=np.zeros(len(c.times_s)),
            )
            for c in conditions
        ]

    monkeypatch.setattr(report, "_run_strips", simulate)
    monkeypatch.setattr(report, "_plot", lambda *args: False)
    monkeypatch.setattr(
        metrics, "contrast_index_detail", lambda x, d, fog: SimpleNamespace(value=d[1], reason="")
    )
    return calls


@pytest.mark.parametrize("reverse", [False, True])
def test_same_publication_row_scores_every_cell(tmp_path, strips, reverse):
    cells = [_cell(560, temp=20), _cell(660, temp=18)]
    if reverse:
        cells.reverse()
    ctx = RunContext(library=Library(tmp_path))
    ev = report._Evaluator(ctx, None, {})
    ev.prepare(cells)
    results = {}
    pair = report._PairReport(TM, "xtol", "training")
    report._pair_rows(pair, ["table_ci:synthetic"], cells, ev, results, None)
    assert pair.status == "failed"
    assert {row.metric: row.value for row in pair.rows} == pytest.approx(
        {"table_ci/rms": 0.1 / math.sqrt(2), "table_ci/max": 0.1}
    )
    headline = report._PairReport(TM, "xtol", "held_out")
    report._headline(headline, cells, [], results, ev)
    assert headline.headline == pytest.approx(0.1 / math.sqrt(2))
    report._write_outputs(tmp_path, [pair], results, cells, ctx)
    (path,) = (tmp_path / "csv").glob("table_ci_*.csv")
    with path.open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 2
    assert {float(r["temperature_c"]): float(r["ci_simulated"]) for r in rows} == {
        20: 0.56,
        18: 0.66,
    }


def test_extending_cached_strip_invalidates_shifted_ci_indices(tmp_path, strips):
    ev = report._Evaluator(RunContext(library=Library(tmp_path)), None, {})
    late, early = _cell(560), _cell(440)
    ev.prepare([late])
    assert ev.evaluate(late).sim[0] == pytest.approx(0.56)
    ev.prepare([early])
    ev.prepare([late, early])
    assert [c.times_s for c in strips] == [(560,), (440, 560)]
    assert ev.evaluate(early).sim[0] == pytest.approx(0.44)
    assert ev.evaluate(late).sim[0] == pytest.approx(0.56)


def _one_pair(monkeypatch, developer, tier):
    key = TM, developer
    monkeypatch.setattr(splits, "PAIR_TIERS", {key: tier})
    monkeypatch.setattr(splits, "PAIR_METRICS", {key: ("table_ci:synthetic",)})


def test_report_prepares_internal_times_together_without_scoring_checks(
    tmp_path, monkeypatch, strips
):
    _one_pair(monkeypatch, "d-76", "training")
    # Same five small-tank temperatures, different development times (spec 7.6).
    training = [450, 360, 330, 300, 255]
    internal = [468, 390, 351, 312, 273]
    scored = [
        _cell(t, dev="d-76", name=f"train-{i}", temp=18 + i, aim=t / 1000)
        for i, t in enumerate(training)
    ]
    checks = [
        _cell(t, dev="d-76", name=f"check-{i}", temp=18 + i, aim=0.8)
        for i, t in enumerate(internal)
    ]
    monkeypatch.setattr(reference, "training_observations", lambda lib: scored)
    monkeypatch.setattr(reference, "within_check_observations", lambda lib: checks)
    ctx = RunContext(library=Library(tmp_path))
    path = report.validation_report(TM, ctx, tmp_path / "report")
    assert [c.times_s for c in strips] == list(zip(training, internal, strict=True))
    md = path.read_text()
    assert "| training | validated" in md
    assert md.count("| `check-") == 5
    assert "NaN" not in md and "not in the simulated times" not in md


def test_baseline_falls_back_to_small_tank_for_missing_trix_tank_only():
    def training(ml, xtol_time):
        c = _condition("d-76", (300, 600), ml=ml)
        return [
            _cell(300, dev="d-76", film=TX, ml=ml),
            _cell(xtol_time, film=TX, ml=ml),
            Observation("ci", "d76", c, c.times_s, [0.3, 0.6], [1, 1], [1, 1], 1),
        ]

    train = training(473, 400) + training(3785, 300)
    rotary = _condition("xtol", (600,), ml=250)
    large = _condition("xtol", (600,), ml=3785)
    assert report._baseline_ci(train, rotary, 600) == pytest.approx(0.45)
    assert report._baseline_ci(train, large, 600) == pytest.approx(0.60)
    # The interpolation range of a matching curve remains binding.
    assert math.isnan(report._baseline_ci(train, large, 700))


def _frozen_record(lib, monkeypatch):
    digest = "ab" * 32
    monkeypatch.setattr(splits, "registry_sha256", lambda: digest)
    monkeypatch.setattr(report, "_git_state", lambda ignore=None: ("c" * 40, True))
    rec = CalibrationRecord(
        schema_version=1,
        run_id="synthetic",
        created_utc=datetime.now(UTC),
        model_version="D1e",
        git_commit="c" * 40,
        profile="calibration",
        stages=[],
        parameters=[],
        singular_values={},
        training_set_sha256=digest,
        split_registry_sha256=digest,
        metrics_code_sha256=report.metrics_code_sha256(),
        thresholds=report.thresholds_payload(),
        frozen=True,
    )
    report.write_record(lib, rec)
    return rec


def test_synthetic_repeat_preserves_first_scores(tmp_path, strips, monkeypatch):
    _one_pair(monkeypatch, "xtol", "held_out")
    lib = Library(tmp_path)
    ctx = RunContext(library=lib)
    monkeypatch.setattr(reference, "training_observations", lambda lib: [])
    monkeypatch.setattr(reference, "within_check_observations", lambda lib: [])
    cells = [_cell(560), _cell(660, temp=18)]
    monkeypatch.setattr(reference, "held_out_observations", lambda lib, record: cells)
    rec = _frozen_record(lib, monkeypatch)
    report.validation_report(TM, ctx, tmp_path / "first", held_out=True)
    first = lib.calibration_record(rec.run_id)
    assert first.held_out_evaluated
    assert first.pair_statuses[0].status == "failed"
    assert first.pair_statuses[0].headline == pytest.approx(0.1 / math.sqrt(2))
    cells.pop()
    rerun = report.validation_report(
        TM, ctx, tmp_path / "repeat", held_out=True, after_unblinding=True
    )
    text = rerun.read_text()
    assert "解盲后" in text and "validated" in text
    assert lib.calibration_record(rec.run_id) == first


def test_held_out_pipeline_finite_on_synthetic(tmp_path, monkeypatch):
    """Exercise every registered held-out metric and all baselines without Kodak data (8.3).

    A smooth toe and slope increasing linearly with development give a known model,
    including a speed crossing between 7 and 10 minutes. The training time ratios are 1.
    """
    held = {key: tier for key, tier in splits.PAIR_TIERS.items() if tier == "held_out"}
    monkeypatch.setattr(splits, "PAIR_TIERS", held)
    lib = Library(tmp_path)
    rec = _frozen_record(lib, monkeypatch)
    x = np.linspace(-4, 1, 101)

    def density(t):
        return 0.1 + (0.1 + t / 900) * np.logaddexp(0, 4 * (x + 2.6)) / 4

    def simulate(conditions, ctx):
        for c in conditions:
            d = np.array([density(t) for t in c.times_s])
            yield StripResult(c, x, np.array(c.times_s), d, d, d[:, 0], d[:, 0])

    times = (360, 420, 600)
    ci = [metrics.contrast_index(x, density(t), density(t)[0]) for t in times]

    def series(item, dev, **kwargs):
        cond = _condition(dev, times, **kwargs)
        return Observation("ci", item, cond, times, ci, [1] * 3, [1] * 3, 3)

    train = [
        _cell(360, name=f"{dev}-{dilution}", film=TX, dev=dev, dilution=dilution)
        for dev, dilution in (
            ("d-76", "stock"),
            ("xtol", "stock"),
            ("xtol", "1+1"),
            ("hc-110-pre2019", "1+31"),
            ("t-max-dev", "1+4"),
        )
    ]
    train.append(series("d76", "d-76"))
    curves, items, obs = {}, [], []
    for developer, minutes in (("d76", (6, 7.5, 10)), ("tmax-dev", (6, 7, 10, 12))):
        scoring = developer == "tmax-dev"
        for m in minutes:
            item_id = f"{TM}/char-{developer}-{m:02}min.csv"
            curves[item_id] = SimpleNamespace(x=x, y=density(60 * m), conditions=None)
            cond = _condition(
                "t-max-dev" if scoring else "d-76",
                (60 * m,),
                dilution="1+4" if scoring else "stock",
            )
            item = ConditionedItem(item_id, "density", cond, None)
            row = reference._density(item, curves[item_id], held_out=scoring)
            if scoring:
                items.append(item)
                obs.append(row)
            else:
                train.append(row)
    obs.append(reference._speed(items, curves))
    for key in held:
        dev = key[1]
        default = {"t-max-dev": "1+4", "hc-110-pre2019": "1+31"}.get(dev, "stock")
        for mid in splits.PAIR_METRICS[key]:
            metric, _, item_id = mid.partition(":")
            if metric == "ci_at_time":
                ml = next(
                    (
                        vol
                        for tank, vol in (("rotary", 250), ("tray", 1000), ("large", 3785))
                        if tank in item_id
                    ),
                    473,
                )
                dilution = "1+1" if "-1-1" in item_id else default
                obs.append(series(item_id, dev, ml=ml, dilution=dilution))
        obs.append(_cell(times[1], dev=dev, name=dev, aim=ci[1], dilution=default))

    monkeypatch.setattr(lib, "reference_curve", curves.__getitem__)
    monkeypatch.setattr(reference, "training_observations", lambda lib: train)
    monkeypatch.setattr(reference, "within_check_observations", lambda lib: [])
    monkeypatch.setattr(reference, "held_out_observations", lambda lib, record: obs)
    monkeypatch.setattr(report, "_run_strips", simulate)
    monkeypatch.setattr(report, "_plot", lambda *args: False)
    path = report.validation_report(TM, RunContext(library=lib), tmp_path / "report", held_out=True)
    scores = lib.calibration_record(rec.run_id).pair_statuses
    assert {s.developer_id for s in scores} == {"xtol", "hc-110-pre2019", "t-max-dev"}
    assert "NaN" not in path.read_text()
    for score in scores:
        assert score.status == "validated", score.failed_metrics
        assert score.headline == pytest.approx(0, abs=1e-8)
        assert score.baseline_headline == pytest.approx(0, abs=1e-8)
