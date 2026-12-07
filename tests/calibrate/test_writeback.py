"""Write-back of calibration results into a copy of the data files (spec D1 7.8, 7.3 F)."""

import shutil
from datetime import UTC, datetime
from pathlib import Path

import pytest

from darkroom_atlas.calibrate.writeback import write_back
from darkroom_atlas.data import Library
from darkroom_atlas.data.models import CalibrationRecord, ParameterResult
from darkroom_atlas.data.provenance import Source

TX = "films/kodak/tri-x-400:emulsion"
TM = "films/kodak/t-max-100:emulsion"
SHA = "a" * 64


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


def _record(parameters) -> CalibrationRecord:
    return CalibrationRecord(
        schema_version=1,
        run_id="wb-test",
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


def test_writeback_marks_fitted(root) -> None:
    before = Library(root)
    alpha0 = float(_layer(before, "kodak/tri-x-400").optics.intrinsic_absorption.alpha0.value)
    amp = float(_layer(before, "kodak/tri-x-400").optics.dye_bands[1].amplitude.value)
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
    assert tm.mean_diameter.bounds[1] == pytest.approx(19.0 * 0.15)
    assert "bounds widened" in tm.mean_diameter.note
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


def test_writeback_rejects_bad_input(root) -> None:
    with pytest.raises(TypeError):
        write_back({"run_id": "x"}, root)
    with pytest.raises(ValueError, match="unknown parameter"):
        write_back(_record([_result("nowhere:x.y", 1.0)]), root)
