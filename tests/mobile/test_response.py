import json
from pathlib import Path

import numpy as np
import pytest
from typer.testing import CliRunner

from darkroom_atlas.cli import app
from darkroom_atlas.mobile import response
from darkroom_atlas.mobile.response import (
    HQ,
    METOL,
    StripSolver,
    cubic_weights,
    evaluate_grid,
    grid_points,
)

ROOT = Path(__file__).resolve().parents[2]
START = ROOT / "docs/research/d1/d1-start-values.json"
TABLE = json.loads(Path(response.__file__).with_name("trix.json").read_text())


def test_grid_domain_and_splits():
    points = list(grid_points())
    assert len(points) == len({(i, j) for i, j, _ in points}) == 41
    for k, (i, j, edits) in enumerate(points):
        assert i % 2 == j % 2 == (k >= 25)
        assert [e.species for e in edits] == [METOL, HQ]
        assert [e.amount for e in edits] == [1.5 + i / 8, 4 + j / 4]
    assert np.shape(TABLE["grid"]) == (5, 5, 4, 36)
    assert TABLE["status"] == "experimental"
    # Reproduced over 16 independent recipe midpoints with Gaussian size classes.
    # The previous midpoint grain rule gave 0.00010724325 D (docs/d1.5-response.md).
    assert TABLE["validation"]["visual"]["max_density_error"] == pytest.approx(
        0.00010846916, abs=1e-10
    )
    assert TABLE["validation"]["scan"]["max_unclipped_scan_error_pct"] < 0.045
    assert HQ not in TABLE["variants"]["off"]["amounts"]
    assert METOL not in TABLE["variants"]["off-m"]["amounts"]
    assert TABLE["variants"]["kbr"]["amounts"]["potassium-bromide"] == 0.2
    for value in [*TABLE["variants"].values(), {"curves": TABLE["grid"][2][2]}]:
        assert np.min(np.diff(value["curves"], axis=1)) > 0


@pytest.mark.parametrize("x", [-1, 4.1, float("nan"), float("inf")])
def test_cubic_refuses_extrapolation(x):
    with pytest.raises(ValueError, match="outside"):
        cubic_weights(x)


def test_cubic_midpoints_are_tests_only():
    for x in np.linspace(0, 4, 65):
        assert cubic_weights(x) @ np.arange(5.0) ** 3 == pytest.approx(x**3)
    rows = {}
    for i, j, _ in grid_points():
        visual = (np.arange(35) + 1) * 0.02 + i**3 / 1000 + j**2 / 200
        rows[i, j] = {"fog": np.full(4, visual[0] - 0.02), "density": np.tile(visual, (4, 1))}
    h = np.array(TABLE["logH"])
    assert evaluate_grid(rows, h)["max_density_error"] < 1e-12
    rows[1, 1]["density"][1, 12] += 0.008
    assert evaluate_grid(rows, h)["max_density_error"] == pytest.approx(0.008)
    del rows[7, 7]
    with pytest.raises(ValueError, match="midpoints"):
        evaluate_grid(rows, h)


def test_pack_matches_model_and_process():
    solver = StripSolver(response.Library(ROOT / "data"), START)
    for key, value in solver.metadata().items():
        assert TABLE[key] == value
    assert TABLE["stock"] == solver.editor.prepare([]).amounts


@pytest.mark.slow
def test_cli_removed_agent_matches_direct_table():
    result = CliRunner().invoke(
        app, ["mobile-curve", "--start", str(START), "--set", "hydroquinone=0"]
    )
    assert result.exit_code == 0, result.output
    record = json.loads(result.stdout)
    assert record["amounts"] == TABLE["variants"]["off"]["amounts"]
    np.testing.assert_allclose(
        record["curves"], TABLE["variants"]["off"]["curves"], atol=1e-10, rtol=0
    )
    assert record["status"] == "experimental"


def test_response_cache_canonical_edits_and_eviction(monkeypatch):
    """Use a cheap instrumented strip to check reuse, stale data and independent copies."""
    from types import SimpleNamespace

    solver = StripSolver(response.Library(ROOT / "data"), START)
    calls = []

    def develop(*args):
        calls.append(args[1].developer)
        return [SimpleNamespace(index=i, grid=args[2].grid) for i in range(4)]

    def frame(idx):
        return np.full(36, 0.35 + idx.index * 0.1)

    monkeypatch.setattr(response.sen, "_developed", develop)
    monkeypatch.setattr(response.sen, "_read", lambda idx: (frame(idx), None))
    monkeypatch.setattr(response, "density_frame", lambda idx, product: ([frame(idx)], None))
    edit = response.IngredientEdit
    first = solver.solve([edit(species=HQ, amount=0), edit(species=METOL, amount=2.2)])
    first["scan"][0][0] = -1
    other = [edit(species=METOL, amount=2200, unit="mg/L"), edit(species=HQ, amount=0)]
    again = solver.solve(other)
    assert again["scan"][0][0] == 0.35
    assert len(calls) == 1
    solver.solve([])
    assert len(calls) == 2
    solver.solve(other)
    assert len(calls) == 2
    solver.ev = solver.ev * 1.01
    solver.solve(other)
    assert len(calls) == 3
    for i in range(8):
        solver.solve([edit(species=HQ, amount=4.1 + i / 10)])
    assert len(solver._responses) == 8
    assert solver.solve(other) == again
    assert len(calls) == 12
    solver.clear_responses()
    assert solver.solve(other) == again
    assert len(calls) == 13


def test_strip_envelope_binary64_and_field_order():
    """Independent wire vector with 20.0, a subnormal and a nested recipe."""
    from hashlib import sha256

    from darkroom_atlas.mobile.integrity import envelope

    payload = {"temperature": 20.0, "amounts": {"agent": 0.25}, "curve": [5e-324]}
    wire = (
        b'atlas-strip-v1\n{"amounts":{"agent":d3fd0000000000000},'
        b'"curve":[d0000000000000001],"temperature":d4034000000000000}'
    )
    assert envelope(payload)["integrity"] == {
        "format": "atlas-strip-v1",
        "sha256": sha256(wire).hexdigest(),
    }
    assert envelope(dict(reversed(payload.items()))) == envelope(payload)
    with pytest.raises(ValueError):
        envelope({"curve": [float("nan")]})
