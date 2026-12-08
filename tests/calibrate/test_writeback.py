"""Write-back of calibration results into a copy of the data files (spec D1 7.8, 7.3 F)."""

import math
import shutil
from datetime import UTC, datetime
from pathlib import Path

import pytest

from darkroom_atlas.calibrate.parameters import (
    ParameterSpec,
    _quantity,
    parameter_specs,
    parameter_value,
)
from darkroom_atlas.calibrate.writeback import write_back
from darkroom_atlas.data import Library
from darkroom_atlas.data.models import CalibrationRecord, ParameterResult
from darkroom_atlas.data.provenance import Source

TX = "films/kodak/tri-x-400:emulsion"
TM = "films/kodak/t-max-100:emulsion"
TX_BASE = "films/kodak/tri-x-400:base"
TM_BASE = "films/kodak/t-max-100:base"
KIN = "chemistry/kinetics"
SHA = "a" * 64
FILMS = ("kodak/tri-x-400", "kodak/t-max-100")
STAGES = ("A", "B", "C", "D")


def _result(name, value, *, transform="linear", sigma=0.01, unit="1", **kw) -> ParameterResult:
    base = {
        "name": name,
        "value": value,
        "unit": unit,
        "transform": transform,
        "sigma_transformed": sigma,
        "interval": None,
        "method": "covariance",
        "at_bound": False,
        "identifiable": True,
    }
    base.update(kw)
    return ParameterResult(**base)


def _record(parameters, run_id="wb-test") -> CalibrationRecord:
    return CalibrationRecord(
        schema_version=1,
        run_id=run_id,
        created_utc=datetime(2026, 12, 7, tzinfo=UTC),
        model_version="D1e",
        git_commit=None,
        profile="calibration",
        stages=[],
        parameters=parameters,
        singular_values={},
        training_set_sha256=SHA,
    )


@pytest.fixture
def root(tmp_path) -> Path:
    src = Library().root
    dst = tmp_path / "data"
    shutil.copytree(src, dst, ignore=shutil.ignore_patterns("reference"))
    (dst / "reference").symlink_to(src / "reference")
    return dst


def _layer(library, material):
    (layer,) = library.material(material).emulsion_layers
    return layer


def _inside(spec: ParameterSpec, current: float) -> float:
    """A value inside the box of ``spec`` that differs from ``current``: a quarter of the way
    (in transform space for log10) to the bound that is further away, or half a prior sigma
    up when the prior is a normal distribution without a box."""
    if not math.isfinite(spec.upper):
        return current + 0.5 * spec.prior_tau
    if spec.transform == "log10":
        lo, hi, x = math.log10(spec.lower), math.log10(spec.upper), math.log10(current)
        return 10.0 ** (x + 0.25 * ((hi if hi - x >= x - lo else lo) - x))
    target = spec.upper if spec.upper - current >= current - spec.lower else spec.lower
    return current + 0.25 * (target - current)


def full_record(library: Library, run_id: str = "wb-test") -> CalibrationRecord:
    """A record with an in-bounds value for every parameter of stages A to D.

    Every seventh parameter is not identifiable and every eleventh is prior dominated, so the
    record exercises the ``fitted`` and the ``assumed`` branch of the write-back (spec D1 7.3
    stage F).
    """
    results = []
    specs = [spec for stage in STAGES for spec in parameter_specs(library, stage)]
    for i, spec in enumerate(specs):
        results.append(
            _result(
                spec.name,
                _inside(spec, parameter_value(library, spec.name)),
                transform=spec.transform,
                sigma=0.05,
                unit=spec.unit,
                identifiable=i % 7 != 3,
                prior_dominated=i % 11 == 5,
            )
        )
    return _record(results, run_id)


def test_writeback_marks_fitted(root) -> None:
    before = Library(root)
    alpha0 = float(_layer(before, "kodak/tri-x-400").optics.intrinsic_absorption.alpha0.value)
    amp = float(_layer(before, "kodak/tri-x-400").optics.dye_bands[1].amplitude.value)
    old_upper = _layer(before, "kodak/t-max-100").grain.mean_diameter.bounds[1]
    record = _record(
        [
            _result(f"{TX}.latent.efficiency", 0.6, transform="logit", sigma=0.2),
            _result(f"{TX}.development.covering_power", 0.55, sigma=0.03, unit="1/(g/m2)"),
            _result(f"{TX}.grain.sigma_log", 0.4, identifiable=False, method="prior"),
            _result(
                "chemistry/kinetics:activity.delta_eps.borate",
                0.1,
                sigma=0.2,
                unit="kg/mol",
                prior_dominated=True,
            ),
            _result(
                "developers/d-76:components.boric-oxide.amount",
                1.5,
                sigma=0.4,
                unit="g/L",
                method="profile",
                interval=(0.8, 2.3),
            ),
            _result(
                f"{TX}.optics.dye_bands[0].amplitude",
                0.06,
                sigma=0.005,
            ),
            _result("calibration:delta_cc", 0.2),
            _result("calibration:kodak/tri-x-400/s_abs", 0.1, sigma=0.05),
            _result(
                "calibration:kodak/t-max-100/aspect_ratio",
                19.0,
                transform="log10",
                sigma=0.02,
                interval=(17.0, 21.0),
            ),
            _result(f"{TM}.grain.thickness", 0.15, unit="um"),
        ]
    )
    film_path = root / "films/kodak/tri-x-400.yaml"
    comments = [line for line in film_path.read_text().splitlines() if line.startswith("#")]
    written = write_back(record, root)
    assert root / "calibration/wb-test.yaml" in written
    assert film_path in written and root / "developers/d-76.yaml" in written

    lib = Library(root)
    layer = _layer(lib, "kodak/tri-x-400")
    eff = layer.latent.efficiency
    assert eff.source is Source.FITTED and eff.value == 0.6
    assert eff.fit.run_id == "wb-test" and eff.fit.transform == "logit"
    assert eff.fit.sigma_transformed == 0.2 and eff.uncertainty is None  # logit: sigma in fit
    cp = layer.development.covering_power
    assert cp.source is Source.FITTED and cp.uncertainty == pytest.approx(0.03)
    sl = layer.grain.sigma_log
    assert sl.source is Source.ASSUMED and sl.fit is None and sl.value == 0.4
    assert "not identifiable in calibration wb-test" in sl.note
    borate = lib.kinetics().activity.delta_eps["borate"]
    assert borate.source is Source.ASSUMED and "prior dominated" in borate.note
    boric = next(c for c in lib.bath("d-76").components if c.species == "boric-oxide").amount
    assert boric.source is Source.FITTED and boric.fit.method == "profile"
    assert boric.fit.interval == (0.8, 2.3)
    # s_abs is folded into alpha0 and every dye amplitude (spec D1 7.1).
    factor = 10.0**0.1
    assert float(layer.optics.intrinsic_absorption.alpha0.value) == pytest.approx(alpha0 * factor)
    a0 = layer.optics.dye_bands[0].amplitude
    assert a0.value == pytest.approx(0.06 * factor) and a0.source is Source.FITTED
    assert a0.uncertainty == pytest.approx(0.005 * factor)
    assert a0.fit.sigma_transformed == pytest.approx(0.005 * factor)  # linear: same unit
    assert a0.value > 0.06 * factor - 1e-12 and a0.bounds[1] >= a0.value  # widened if needed
    assert float(layer.optics.dye_bands[1].amplitude.value) == pytest.approx(amp * factor)
    # The T-Max aspect ratio becomes mean_diameter = AR * t_g, outside the [0.6, 1.5] box.
    tm = _layer(lib, "kodak/t-max-100").grain
    assert tm.mean_diameter.value == pytest.approx(19.0 * 0.15)
    assert tm.mean_diameter.source is Source.FITTED
    # The AR interval is carried in um; the log10 sigma is unchanged by the factor t_g.
    assert tm.mean_diameter.fit.interval == pytest.approx((17.0 * 0.15, 21.0 * 0.15))
    assert tm.mean_diameter.fit.sigma_transformed == pytest.approx(0.02)
    assert tm.mean_diameter.bounds[1] == pytest.approx(max(old_upper, 19.0 * 0.15))
    assert ("bounds widened" in tm.mean_diameter.note) == (old_upper < 19.0 * 0.15)
    # Calibration-only names are not written; comments survive; the record loads.
    assert "delta_cc" not in (root / "chemistry/kinetics.yaml").read_text()
    after = [line for line in film_path.read_text().splitlines() if line.startswith("#")]
    assert after == comments
    assert lib.calibration_record("wb-test") == record
    assert lib.validate() == []


def test_writeback_restores_files_on_failure(root) -> None:
    path = root / "films/kodak/tri-x-400.yaml"
    text = path.read_text()
    # A fitted value outside its file box is not widened: the reload fails (spec D1 5.1).
    bad = _record(
        [
            _result(f"{TX}.latent.efficiency", 0.5, transform="logit"),
            _result(f"{TX}.grain.sigma_log", -5.0, identifiable=False),
        ]
    )
    with pytest.raises(Exception, match="sigma_log|bounds|outside"):
        write_back(bad, root)
    assert path.read_text() == text
    assert not (root / "calibration/wb-test.yaml").exists()


def test_failed_writeback_keeps_the_record_of_the_calibration(root) -> None:
    """``atlas calibrate`` has written ``calibration/<run_id>.yaml`` before the write-back; a
    write-back that fails puts that file back as it was (it is the only copy of the run)."""
    target = root / "calibration/wb-test.yaml"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("as written by the calibration\n", encoding="utf-8")
    bad = _record([_result(f"{TX}.grain.sigma_log", -5.0, identifiable=False)])
    with pytest.raises(Exception, match="sigma_log|bounds|outside"):
        write_back(bad, root)
    assert target.read_text(encoding="utf-8") == "as written by the calibration\n"


def test_writeback_rejects_bad_input(root) -> None:
    with pytest.raises(TypeError):
        write_back({"run_id": "x"}, root)
    with pytest.raises(ValueError, match="unknown parameter"):
        write_back(_record([_result("nowhere:x.y", 1.0)]), root)


def test_writeback_writes_the_d0f_parameters(root) -> None:
    """The names D0f added: the efficiency spread, the base densities (below the base layer,
    one of them under the quoted format key "135") and the size exponent of the hazard."""
    before = Library(root)
    untouched = {
        film: before.material(film).layers[2].formats["120"].model_dump() for film in FILMS
    }
    tmax_grey = before.material("kodak/t-max-100").layers[2].formats["135"].grey_density
    record = _record(
        [
            _result(f"{TX}.latent.efficiency_sigma", 0.7, sigma=0.1),
            _result(f"{TX_BASE}.clear_density", 0.06, sigma=0.004),
            _result(
                f"{TX_BASE}.formats.135.grey_density",
                0.13,
                sigma=0.02,
                method="profile",
                interval=(0.09, 0.17),
            ),
            _result(f"{KIN}:latent.size_exponent", 0.9, sigma=0.2),
            _result(f"{TM}.latent.efficiency_sigma", 1.3, identifiable=False, method="prior"),
            _result(f"{TM_BASE}.clear_density", 0.05, sigma=0.003, prior_dominated=True),
        ]
    )
    written = write_back(record, root)
    assert set(written) == {
        root / "films/kodak/tri-x-400.yaml",
        root / "films/kodak/t-max-100.yaml",
        root / "chemistry/kinetics.yaml",
        root / "calibration/wb-test.yaml",
    }

    lib = Library(root)
    assert lib.validate() == []
    tx = lib.material("kodak/tri-x-400")
    sigma = _layer(lib, "kodak/tri-x-400").latent.efficiency_sigma
    assert sigma.source is Source.FITTED and sigma.value == 0.7
    assert sigma.fit.run_id == "wb-test" and sigma.fit.transform == "linear"
    assert sigma.uncertainty == pytest.approx(0.1) and sigma.bounds == (0.0, 2.0)
    assert sigma.prior == "uniform"
    clear = tx.layers[2].clear_density
    assert clear.source is Source.FITTED and clear.value == 0.06
    assert clear.uncertainty == pytest.approx(0.004) and clear.bounds == (0.0, 0.15)
    grey = tx.layers[2].formats["135"].grey_density
    assert grey.source is Source.FITTED and grey.value == 0.13
    assert grey.fit.method == "profile" and grey.fit.interval == (0.09, 0.17)
    assert grey.bounds == (0.0, 0.2) and grey.prior == "uniform"
    assert tx.base_density("135") == pytest.approx(0.19) and tx.base_density("120") == 0.06
    exponent = lib.kinetics().latent.size_exponent
    assert exponent.source is Source.FITTED and exponent.value == 0.9
    assert exponent.fit.sigma_transformed == 0.2 and exponent.bounds == (0.0, 1.5)
    # Not identifiable or prior dominated: assumed at the stage E value (spec D1 7.3 stage F).
    tm = lib.material("kodak/t-max-100")
    tm_sigma = _layer(lib, "kodak/t-max-100").latent.efficiency_sigma
    assert tm_sigma.source is Source.ASSUMED and tm_sigma.value == 1.3 and tm_sigma.fit is None
    assert "not identifiable in calibration wb-test" in tm_sigma.note
    tm_clear = tm.layers[2].clear_density
    assert tm_clear.source is Source.ASSUMED and tm_clear.value == 0.05
    assert "prior dominated in calibration wb-test" in tm_clear.note
    # Nothing else in the base layers changed, and the format keys are still quoted strings.
    assert tm.layers[2].formats["135"].grey_density == tmax_grey
    for film in FILMS:
        assert lib.material(film).layers[2].formats["120"].model_dump() == untouched[film]
        text = (root / f"films/{film}.yaml").read_text()
        assert '\n      "135":\n' in text and '\n      "120":\n' in text
    # The written names are still parameters of their stages.
    names = {s.name for stage in ("C", "D") for s in parameter_specs(lib, stage)}
    assert {r.name for r in record.parameters} <= names


def test_writeback_of_every_stage_parameter_reloads(root) -> None:
    """A record with every parameter of stages A to D: the files load, pass the library check
    and still give the same parameter table, with the written values."""
    before = Library(root)
    specs_before = {s.name: s for stage in STAGES for s in parameter_specs(before, stage)}
    record = full_record(before)
    results = {r.name: r for r in record.parameters}
    assert set(results) == set(specs_before)
    write_back(record, root)

    lib = Library(root)
    assert lib.validate() == []
    assert lib.calibration_record("wb-test") == record
    specs_after = {s.name: s for stage in STAGES for s in parameter_specs(lib, stage)}
    assert list(specs_after) == list(specs_before)
    derived = {  # s_abs and the aspect ratio are folded into these (spec D1 7.1)
        f"{prefix}.optics.{field}"
        for prefix in (TX, TM)
        for field in (
            "intrinsic_absorption.alpha0",
            "dye_bands[0].amplitude",
            "dye_bands[1].amplitude",
        )
    }
    for name, spec in specs_after.items():
        old = specs_before[name]
        assert (spec.unit, spec.transform, spec.prior, spec.block, spec.stage) == (
            old.unit,
            old.transform,
            old.prior,
            old.block,
            old.stage,
        ), name
        if name.startswith("calibration:"):
            continue  # not written: delta_cc is dropped, s_abs and the aspect ratio are folded
        if spec.prior == "normal":
            # A normal prior keeps its centre and width: value and uncertainty are now fitted.
            assert (spec.prior_mu, spec.prior_tau) == (old.prior_mu, old.prior_tau), name
            assert parameter_value(lib, name) != old.prior_mu, name
        result = results[name]
        value = parameter_value(lib, name)
        if name in derived:
            film = name.split(":")[0].removeprefix("films/")
            factor = 10.0 ** results[f"calibration:{film}/s_abs"].value
            assert value == pytest.approx(result.value * factor, rel=1e-12), name
            assert spec.lower <= old.lower and spec.upper >= old.upper, name
        else:
            assert value == pytest.approx(result.value, rel=1e-12), name
            assert (spec.lower, spec.upper) == (old.lower, old.upper), name
        assert spec.lower <= value <= spec.upper, name
    # The aspect ratio and the written thickness give the T-Max grain diameter.
    grain = _layer(lib, "kodak/t-max-100").grain
    ratio = results["calibration:kodak/t-max-100/aspect_ratio"].value
    assert grain.mean_diameter.value == pytest.approx(ratio * grain.thickness.value, rel=1e-12)
    assert parameter_value(lib, "calibration:kodak/t-max-100/aspect_ratio") == pytest.approx(ratio)
    # Every written quantity is fitted with this run's record, or assumed with a note naming it.
    for name, result in results.items():
        if name.startswith("calibration:"):
            continue
        quantity, _, _ = _quantity(lib, name)
        if result.identifiable and not result.prior_dominated:
            assert quantity.source is Source.FITTED and quantity.fit.run_id == "wb-test", name
        else:
            assert quantity.source is Source.ASSUMED and quantity.fit is None, name
            assert "in calibration wb-test; fixed at the stage E value" in quantity.note, name
