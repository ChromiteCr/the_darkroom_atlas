"""Portable solver regressions on independent training-only D1 calculations."""

import ctypes as ct
import shutil

import numpy as np
import pytest

from darkroom_atlas.data.library import Library
from darkroom_atlas.develop import ensemble
from darkroom_atlas.mobile.response import StripSolver
from tools.check_exposure import relative
from tools.check_phone_chemistry import vector
from tools.check_phone_strip import sample_response
from tools.mobile_reference import START, measure, metol_only, probes, setup
from tools.phone_film import Mesh, fixed_film
from tools.phone_strip import Native, Result


@pytest.fixture(scope="module")
def solver(packaged_root):
    return StripSolver(Library(packaged_root), START)


@pytest.fixture(scope="module")
def kernel(tmp_path_factory, solver):
    if not shutil.which("cc"):
        pytest.skip("requires a C11 compiler")
    return Native(tmp_path_factory.mktemp("strip"), solver)


def test_reuse_only_unreacted_inputs(kernel, solver):
    _, _, st, p, optical_hash = fixed_film(solver, Mesh())
    assert optical_hash == kernel.metadata["exposureHash"] == solver.metadata()["exposureHash"]
    # Independently prepare the opposite limits, including exactly zero bromide.
    for met, br in ((1.5, 0.25), (2.5, 0)):
        _, c = setup(solver, metol_only(met, br))
        separate = ensemble._Setup(c.film, c.solution, c.kin, False)
        np.testing.assert_array_equal(p, ensemble._latent(separate, solver.ev, solver.es))
        assert np.any(separate.h_n != st.h_n)
        assert np.any(separate.d_liq != st.d_liq)


@pytest.mark.parametrize(("met", "br"), [(1.625, 0.25), (2.5, 0)])
def test_direct_reference_including_independent_probes(kernel, solver, met, br):
    edits = metol_only(met, br)
    ctx, c = setup(solver, edits, (480,))
    amounts = solver.editor.prepare(edits).amounts
    # A fresh fraction in each interval, including linear H between fog and toe.
    q = probes(solver.log_h, 422990)[105:]
    ref = measure(solver, ctx, c, q, (480,))
    out = kernel.solve(amounts)
    pred, _ = sample_response(solver.log_h, np.array(out.density), q, "full")
    assert np.all(relative(pred - ref["scan"][0]) < 1)
    np.testing.assert_allclose(out.bulk, ref["bulk"][0], atol=1e-8, rtol=0)
    np.testing.assert_allclose(out.silver, ref["silver"][0, :36], atol=0.003, rtol=0)
    assert out.ph == pytest.approx(c.solution.ph, abs=1e-11, rel=0)
    assert out.bulk[2] < c.solution.totals[2]
    assert out.bulk[4] > c.solution.totals[4]
    assert out.bulk[5] > 0 and out.bulk[6] > 0
    coating = c.film.classes.silver_coverage_g_m2
    # Dissolved Ag includes the portion subsequently redeposited.
    np.testing.assert_allclose(
        np.array(out.silver) + out.halide + out.dissolved - out.physical,
        coating,
        atol=1e-12,
        rtol=0,
    )
    assert min(out.halide) > 0 and min(out.physical) > 0 and min(out.dissolved) > 0
    assert out.discontinuities == 16 and 0 < out.max_depletion <= 0.5
    assert out.min_concentration >= 0 and out.max_proton_residual <= 5e-12
    assert np.max(np.abs(out.residual)) < 1e-7


def test_refinement_failure_and_repeatability(kernel, solver):
    amounts = solver.editor.prepare(metol_only(1.5, 0)).amounts
    a = kernel.solve(amounts, 480)
    b = kernel.solve(amounts, 480, max_step=12, tolerance=1e-5)
    assert b.refinements > 0 and b.max_curvature <= 1e-5
    assert b.max_depletion <= 0.5
    assert b.steps < 480 * 2
    with pytest.raises(ValueError, match="unresolved"):
        kernel.solve(amounts, tolerance=1e-22)
    kernel.solve(solver.editor.prepare(metol_only(2.5, 0.25)).amounts)
    assert bytes(a) == bytes(kernel.solve(amounts, 480))


def test_reject_wrong_time_unsupported_formula_and_short_workspace(kernel, solver):
    amounts = solver.editor.prepare(metol_only(1.625, 0.25)).amounts
    with pytest.raises(ValueError, match="unsupported"):
        kernel.solve(amounts, 481)
    with pytest.raises(ValueError, match="unsupported"):
        kernel.solve({**amounts, "hydroquinone": 1e-8})
    with pytest.raises(ValueError, match="no developing agent"):
        kernel.solve({**amounts, "metol-sulfate": 0})
    with pytest.raises(ValueError, match="outside range"):
        kernel.solve({**amounts, "potassium-bromide": 0.250000000001})
    g = vector(amounts)
    assert (
        kernel.lib.strip_solve(
            kernel.memory, kernel.size - 1, g, 7, 20, 480, 3, 1e-5, ct.byref(Result())
        )
        == 1
    )


def test_all_times_and_boundary_continuity(kernel, solver):
    levels = []
    for br in (0, 1e-8, 0.025, 0.25):
        amounts = solver.editor.prepare(metol_only(2.083, br)).amounts
        strips = [kernel.solve(amounts, t) for t in (360, 480, 600, 720)]
        density = np.array([np.roll(out.density, 1) for out in strips])
        assert np.all(np.diff(density, axis=1) > 0)
        assert np.all(np.diff(density, axis=0) > 0)
        np.testing.assert_array_equal([out.discontinuities for out in strips], [12, 16, 20, 24])
        levels.append(density)
    assert np.all(np.diff(np.array(levels)[:, :, -1], axis=0) < 0)
    assert 0 < np.max(abs(levels[0] - levels[1])) < 1e-6


def test_conditional_initiation_matches_expm1_near_both_switches(tmp_path, solver):
    """Independent scalar check before taking moments over the 17 latent bins."""
    if not shutil.which("cc"):
        pytest.skip("requires C11")
    from tools.phone_film import film_header
    from tools.phone_model import native_build

    (tmp_path / "film.h").write_text(film_header(solver)[0])
    wrapper = tmp_path / "evaluate.c"
    wrapper.write_text(
        '#include "strip.c"\n'
        "void trace(unsigned int n, double *v) {\n"
        "    for (unsigned int i = 0; i < n; ++i) v[i] = initiated(v[i]);\n"
        "}\n"
    )
    lib = ct.CDLL(str(native_build(tmp_path, solver, extra=[wrapper])))
    lib.trace.argtypes = [ct.c_uint, ct.POINTER(ct.c_double)]
    lib.trace.restype = None
    points = np.r_[0, np.nextafter(0.0, 1), np.geomspace(1e-300, 1e3, 65536)]
    for switch in (0.075, 0.5):
        points = np.r_[points, switch, np.nextafter(switch, 0), np.nextafter(switch, 1)]
    points = np.r_[points, np.linspace(0.0, 1.0, 65537)]
    points.sort()
    expected = -np.expm1(-points)
    actual = points.copy()
    lib.trace(actual.size, actual.ctypes.data_as(ct.POINTER(ct.c_double)))
    np.testing.assert_array_max_ulp(actual, expected, maxulp=3)
    assert np.all(actual >= 0) and np.all(actual <= 1)
    assert np.all(np.diff(actual) >= 0)
