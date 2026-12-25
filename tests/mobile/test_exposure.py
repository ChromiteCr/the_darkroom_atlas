"""Frozen inputs, JS PCHIP and two direct published controls (no measured densities)."""

import copy
import json
import shutil

import numpy as np
import pytest
from scipy.interpolate import PchipInterpolator

from darkroom_atlas.mobile import response
from darkroom_atlas.mobile.response import TABLE, StripSolver, exposure_hash, read_optics
from tools.check_exposure import javascript, metrics
from tools.mobile_reference import START, measure, metol_only, probes, setup


def test_frozen_inputs_bind_every_bit_and_complete_configuration(
    tmp_path, monkeypatch, packaged_root
):
    table = json.loads(TABLE.read_bytes())
    solver = StripSolver(response.Library(packaged_root), START)
    assert solver.exposure_source == "frozen"
    config = solver._configuration()
    assert not solver.ev.flags.writeable and not solver.es.flags.writeable
    assert solver.metadata()["exposureHash"] == exposure_hash(solver.ev, solver.es)
    for k in config:
        assert read_optics(table, {**config, k: "stale"}, solver.ev.shape) is None
    broken = copy.deepcopy(table)
    broken["optics"][0][0][0] = np.nextafter(solver.ev[0, 0], np.inf)
    with pytest.raises(ValueError, match="checksum"):
        read_optics(broken, config, solver.ev.shape)
    broken["optics"][1].pop()
    with pytest.raises(ValueError, match="invalid"):
        read_optics(broken, config, solver.ev.shape)
    # A changed native numerical result must never acquire the pack's identity.
    other = solver.ev.copy()
    other[0, 0] = np.nextafter(other[0, 0], np.inf)
    monkeypatch.setattr(response.sen, "_column_exposures", lambda *a, **kw: (other, solver.es))
    native = StripSolver(response.Library(packaged_root), START, native_exposure=True)
    assert native.exposure_source == "native"
    np.testing.assert_array_equal(native.ev, other)
    assert native.metadata()["exposureHash"] != table["exposureHash"]
    changed = tmp_path / "start.json"
    changed.write_bytes(START.read_bytes() + b" ")
    different_data = StripSolver(response.Library(packaged_root), changed)
    assert different_data.exposure_source == "native"
    assert different_data.metadata()["startHash"] != table["startHash"]


@pytest.mark.skipif(not shutil.which("node"), reason="requires Node")
def test_exposure_pchip_plateaus_endpoints_and_reversed_queries():
    x = np.array(json.loads(TABLE.read_bytes())["logH"])
    q = np.r_[x[:-1], np.linspace(x[0] - 3, x[-1] - 1e-6, 1024)[::-1]]
    curve = np.r_[0.02, 0.04 + np.floor(np.arange(x.size) ** 1.4 / 3) * 0.01]
    (result,) = javascript([{"settings": None, "control": [curve.tolist()], "x": q.tolist()}])
    expected = PchipInterpolator(x, curve[1:])(np.maximum(x[0], q))
    expected[q < x[0]] = curve[0] + (curve[1] - curve[0]) * 10 ** (q[q < x[0]] - x[0])
    np.testing.assert_allclose(result[0]["probes"], expected, atol=2e-14, rtol=0)


@pytest.mark.slow
@pytest.mark.skipif(not shutil.which("node"), reason="requires Node")
@pytest.mark.parametrize("edited", [False, True])
def test_direct_probe_regression(edited, packaged_root):
    solver = StripSolver(response.Library(packaged_root), START)
    edits = metol_only(1.625, 0.250) if edited else []
    q = probes(solver.log_h, 150305)
    ctx, cond = setup(solver, edits)
    data = measure(solver, ctx, cond, q)
    d = np.array(solver.response(edits)["curves"])
    np.testing.assert_allclose(data["scan"][:, [35, *range(35)]], d, atol=1e-10, rtol=0)
    (records,) = javascript([{"settings": None, "control": d.tolist(), "x": q.tolist()}])
    measured = [
        metrics(solver.log_h, q, row, probes_, row, np.array(out["probes"]), solver.base)
        for row, probes_, out in zip(d, data["scan"][:, 36:], records, strict=True)
    ]
    assert measured[3]["linear_quarters_pct"] == pytest.approx(
        0.43605 if edited else 1.11803, abs=5e-6
    )
    assert measured[3]["cubic_quarters_pct"] == pytest.approx(
        0.05584 if edited else 0.09750, abs=5e-6
    )


def test_development_plan_is_locked_and_cannot_qualify_physical_output():
    from hashlib import sha256

    from darkroom_atlas.validate.mobile import METRICS
    from tools.mobile_reference import ROOT

    raw = (ROOT / "docs/research/d1.5/experiment-v1.json").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "b05cf5c2e7373ba519188b5ebab16c5d490039f19dac20e9b07976e317fc36fa"
    )
    plan = json.loads(raw)
    sets = plan["simulation_only"]
    assert set(map(tuple, sets["solver_development_metol_kbr"])).isdisjoint(
        map(tuple, sets["numerical_estimator_metol_kbr"])
    )
    assert plan["physical"]["required_observables"] == len(METRICS) == 25
    assert plan["physical"]["verification_allowed"] is False
    assert not plan["physical"]["inventory"]
    assert plan["reference"]["values_sha256"] == sha256(START.read_bytes()).hexdigest()


def test_native_regeneration_is_an_independent_numerical_control(packaged_root):
    frozen = StripSolver(response.Library(packaged_root), START)
    native = StripSolver(response.Library(packaged_root), START, native_exposure=True)
    for a, b in ((native.ev, frozen.ev), (native.es, frozen.es)):
        np.testing.assert_allclose(a, b, rtol=1e-13, atol=0)
    # Identity remains exact regardless of numerical agreement.
    equal = all(
        a.tobytes() == b.tobytes() for a, b in ((native.ev, frozen.ev), (native.es, frozen.es))
    )
    assert (native.metadata() == frozen.metadata()) is equal


@pytest.mark.skipif(not shutil.which("node"), reason="requires Node")
def test_js_interpolation_refuses_stale_modes_reversals_and_out_of_range():
    import subprocess

    js = TABLE.with_name("tone.js").read_text()
    guard = """
        const assert = require("node:assert/strict");
        const curve = table.grid[2][2][1], d = exposureDensity(curve);
        assert.equal(d(0),curve[0]);
        assert.equal(d(10**table.logH.at(-1)),curve.at(-1));
        for (const bad of [-1,NaN,Infinity,13]) assert.throws(()=>d(bad),/range/);
        assert.throws(()=>exposureDensity(curve.slice().reverse()),/reverses/);
        table.interpolation = "linear";
        assert.throws(()=>exposureDensity(curve),/interpolation/);
    """
    subprocess.run(
        ["node", "-"],
        input="const table=" + TABLE.read_text() + ";" + js + guard,
        text=True,
        check=True,
    )
