"""Compare compiled chemistry with independent Python D1 operations and invariants."""

import shutil

import numpy as np
import pytest

from darkroom_atlas.chemistry.kinetics import surface_state
from darkroom_atlas.chemistry.speciation import buffer_capacity, fractions, solve_ph
from darkroom_atlas.data.library import Library
from darkroom_atlas.mobile.response import StripSolver
from tools.check_phone_chemistry import Bath, Speciation, Vector, cases, compare, library, vector
from tools.mobile_reference import START, metol_only
from tools.phone_model import RECIPE, header


@pytest.fixture(scope="module")
def solver(packaged_root):
    return StripSolver(Library(packaged_root), START)


@pytest.fixture(scope="module")
def kernel(tmp_path_factory, solver):
    if not shutil.which("cc"):
        pytest.skip("portable C kernel tests require a C11 compiler")
    return library(tmp_path_factory.mktemp("phone"), solver)


@pytest.mark.parametrize("met,br", list(cases()))
def test_all_chemistry_fields(kernel, solver, met, br):
    diff, _, g = compare(kernel, solver, met, br)
    assert max(diff["pH"], diff["fractions"], diff["buffer"]) < 1e-11
    assert diff["rate_per_s"] < 1e-15
    assert diff["totals"] < 1e-15
    b = Bath()
    assert kernel.prepare_bath(g, len(g), 20, b) == 0
    np.testing.assert_allclose(np.asarray(b.spec.fraction).sum(axis=1), 1, rtol=0, atol=5e-16)
    # Both Metol moieties from the sulfate and all four borates per borax.
    assert b.c[2] == 2 * b.sulfate == pytest.approx(2 * met / 344.39)
    assert b.c[1] == pytest.approx(4 * 1.53 / 291.29)
    assert b.c[4] == pytest.approx(br / 119)
    assert b.c[5] == b.c[6] == 0


@pytest.mark.parametrize(
    ("name", "value", "status"),
    [
        ("metol-sulfate", 0, 2),
        ("metol-sulfate", 1.499, 4),
        ("metol-sulfate", 2.501, 4),
        ("potassium-bromide", np.nextafter(0.25, 1), 4),
        ("potassium-bromide", -1e-10, 1),
        ("potassium-bromide", 5e-324, 1),
        ("hydroquinone", 1e-5, 3),
        ("sodium-sulfite", 99.999, 3),
        ("borax-pentahydrate", 0, 3),
        ("dtpa", 1.0, 3),
        ("boric-oxide", 1.0, 3),
        ("metol-sulfate", np.inf, 1),
        ("potassium-bromide", np.nan, 1),
    ],
)
def test_explicit_failures(kernel, solver, name, value, status):
    g = vector(solver.editor.prepare(metol_only(1.7, 0)).amounts)
    g[RECIPE.index(name)] = value
    assert kernel.prepare_bath(g, len(g), 20, Bath()) == status


def test_wrong_temperature_missing_ingredient_and_missing_constant(kernel, solver, monkeypatch):
    g = vector(solver.editor.prepare(metol_only(2, 0)).amounts)
    assert kernel.prepare_bath(g, len(g), 20.01, Bath()) == 3
    assert kernel.prepare_bath(g, len(g) - 1, 20, Bath()) == 1
    with pytest.raises(ValueError, match="unmodeled"):
        vector({"unknown": 2})
    missing = solver.editor.kfile.model_copy(update={"agents": {}})
    monkeypatch.setattr(solver.editor, "kfile", missing)
    with pytest.raises(ValueError, match="kinetic|class"):
        header(solver)


def test_finite_development_changes_rates_and_matches_reference(kernel, solver):
    prepared = solver.editor.prepare(metol_only(1.625, 0.0))
    g = vector(prepared.amounts)
    b = Bath()
    assert kernel.prepare_bath(g, len(g), 20, b) == 0
    initial = np.array(b.c)
    rates = kernel.surface(b, b.spec, b.c)
    assert rates.theta_halide == 0
    c = Vector(*initial)
    ph = b.spec.ph
    # Ten finite development, dissolution and redeposition increments. Each
    # liquid state has new concentrations and proton excess, fixed activity model.
    for _ in range(10):
        r = 0.0006
        dissolved = 0.000003
        deposited = 0.000002
        before = np.array(c)
        assert kernel.react(c, rates.sulfite_cost, r, dissolved, deposited) == 0
        delta = np.array(c) - before
        assert -2 * delta[2] == pytest.approx(r + deposited, abs=1e-16)
        assert delta[4] + delta[5] == pytest.approx(r + dissolved, abs=1e-16)
        assert delta[6] == pytest.approx(dissolved - deposited, abs=1e-16)
        assert delta[0] + 2 * delta[6] == pytest.approx(delta[7] - r - deposited, abs=1e-16)
        assert min(c[:7]) >= 0
        state = Speciation()
        assert kernel.speciate(b.eq, c, 0, ph, state) == 0
        ph = state.ph
        spec = prepared.solution.speciation
        expected = solve_ph(spec, np.array(c[:4]), np.array(c[7]))
        assert ph == pytest.approx(float(expected), abs=2e-12)
        assert state.beta == pytest.approx(float(buffer_capacity(spec, np.array(c[:4]), expected)))
        a = fractions(spec, expected)
        active = np.array([[a[2, 2] * c[2]]])
        surf = surface_state(active, np.array([c[4]]), np.array([c[5]]), prepared.kinetics, b.ionic)
        updated = kernel.surface(b, state, c)
        assert updated.kappa == pytest.approx(surf.kappa_tilde.item(), abs=1e-15)
        assert updated.lam == pytest.approx(surf.lambda_tilde.item(), abs=1e-15)
        assert updated.kappa < rates.kappa
        assert updated.theta_halide > rates.theta_halide
        rates = updated
    assert rates.deposition > 0 and rates.dissolution > 0
    assert c[1] == initial[1] and c[3] == initial[3]
    for demand in [(1, 0, 0), (0, 0, 1), (0, 1, 0)]:
        before = bytes(c)
        assert kernel.react(c, rates.sulfite_cost, *demand) == 6
        assert bytes(c) == before


def test_root_failures_and_gelatin_buffer(kernel, solver):
    from darkroom_atlas.develop.ensemble import _Setup
    from tools.mobile_reference import setup

    edits = metol_only(1.99, 0.095)
    g = vector(solver.editor.prepare(edits).amounts)
    _, cond = setup(solver, edits)
    st = _Setup(cond.film, cond.solution, cond.kin, False)
    b = Bath()
    assert kernel.prepare_bath(g, len(g), 20, b) == 0
    for gel in [0, *np.unique(st.gelatin)]:
        target = solve_ph(st.spec, np.r_[b.c[:4], gel], np.asarray(b.c[7]))
        for guess in [0, 5.5, 14.5]:
            s = Speciation()
            assert kernel.speciate(b.eq, b.c, gel, guess, s) == 0
            assert s.ph == pytest.approx(float(target), abs=2e-12)
            assert abs(s.residual) < 1e-12
    bad = Vector(*b.c)
    bad[7] = 1e8
    assert kernel.speciate(b.eq, bad, 0, 7, Speciation()) == 5
    bad[2] = -1
    assert kernel.speciate(b.eq, bad, 0, 7, Speciation()) == 1


def test_zero_bromide_continuity_and_counterion_balance(kernel, solver):
    start = 2.195
    measured = []
    for br in [0, 1e-12, 1e-6, 0.125, 0.25]:
        g = vector(solver.editor.prepare(metol_only(start, br)).amounts)
        b = Bath()
        assert kernel.prepare_bath(g, len(g), 20, b) == 0
        r = kernel.surface(b, b.spec, b.c)
        measured.append([b.cations, b.spec.ph, r.theta_halide, r.lam, r.saturation])
        np.testing.assert_allclose(b.cations, 2 * b.c[0] + b.c[1] / 2 + b.c[4], atol=1e-15, rtol=0)
    a = np.asarray(measured)
    np.testing.assert_allclose(a[0], a[1], atol=1e-12, rtol=0)
    assert np.all(np.diff(a[:, 2]) > 0)
    assert np.all(np.diff(a[:, 3]) < 0)
    assert a[0, 4] > a[-1, 4] > 0
