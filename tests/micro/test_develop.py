"""Per-grain development of the microscope mode (spec D1 2.7.2, steps 2 and 3; 10 D1f).

The film is the fixture ``test/bw-mechanistic`` in the packaged D-76 with the engine tests'
kinetics (``tests/develop/conftest.py`` TEST_RATES; the packaged placeholders hardly
develop). Engine numbers are never pinned: per-grain results are compared with the ensemble
moments of the same run.
"""

import dataclasses
import importlib.util
import math
import sys
from pathlib import Path

import numpy as np
import pytest

from darkroom_atlas.data.library import Library
from darkroom_atlas.data.models import ProcessStep, StepKind
from darkroom_atlas.data.provenance import Quantity
from darkroom_atlas.develop import step as dstep
from darkroom_atlas.develop.ensemble import CellHistories
from darkroom_atlas.develop.post import L_REF_UM
from darkroom_atlas.imaging.silver import class_silver_g_m2
from darkroom_atlas.micro import GrainSet, develop_grains, develop_patch, place_grains
from darkroom_atlas.micro import develop as mdev
from darkroom_atlas.pipeline import RunContext


def _load_helpers():
    # The engine-test helpers live in tests/develop/conftest.py; load it by path.
    name = "d1c_develop_conftest"
    if name not in sys.modules:
        path = Path(__file__).resolve().parents[1] / "develop" / "conftest.py"
        spec = importlib.util.spec_from_file_location(name, path)
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)
    return sys.modules[name]


_h = _load_helpers()
EXPOSURE_TIME_S = _h.EXPOSURE_TIME_S
ROLL_CM2 = _h.ROLL_AREA_UM2 * 1e-8
PROFILE = "calibration"  # n_z = 4, about 100 steps in 300 s: more steps than records
DEV_TIME_S = 300.0
GRAINS_PER_CELL = 20_000  # per (class, depth): sampling error ~ 0.35 % on F
SIGMAS = 4.0
THINNING_TOL = 1e-3  # spec D1 10, D1f test_cell_history_thinning


def develop_step(time_s=DEV_TIME_S):
    return ProcessStep(
        kind=StepKind.DEVELOP,
        bath="d-76",
        dilution="stock",
        time=time_s,
        temperature=Quantity(value=20.0, unit="C", source="assumed"),
        agitation=_h.SMALL_TANK,
        tank={"volume_ml": 300.0, "film_area_cm2": ROLL_CM2},
    )


@pytest.fixture(scope="module")
def patched():
    """The engine tests' kinetics for the whole module."""
    with pytest.MonkeyPatch.context() as mp:
        real = dstep.resolve_kinetics
        mp.setattr(dstep, "resolve_kinetics", lambda *a: _h.with_test_rates(real(*a)))
        yield


@pytest.fixture(scope="module")
def material():
    return Library(_h.FIXTURES).material(_h.FILM_ID)


@pytest.fixture(scope="module")
def ctx():
    return RunContext(Library(), profile=PROFILE)


def column_exposure(n_z, level=1.0):
    ev = np.full(n_z, level) * np.linspace(1.0, 0.6, n_z)  # less light deeper
    return ev, 0.01 * ev


@pytest.fixture(scope="module")
def run(patched, material, ctx):
    """One column with 64 records and the same column recorded on every step."""
    n_z = 4
    exposure = column_exposure(n_z)
    res, film = mdev._column_run(
        material, "135", exposure, EXPOSURE_TIME_S, develop_step(), ctx, 64
    )
    steps = res.bulk.times_s.size
    # Records go to the steps nearest equally spaced times: enough of them hit every step.
    full, _ = mdev._column_run(
        material, "135", exposure, EXPOSURE_TIME_S, develop_step(), ctx, 1000 * steps
    )
    return {"res": res, "full": full, "film": film, "exposure": exposure}


def first_cell(hist: CellHistories) -> CellHistories:
    return dataclasses.replace(
        hist, lambda_clock=hist.lambda_clock[:, :1], kappa_integral=hist.kappa_integral[:, :1]
    )


def grid_grains(n_classes, n_z, per_cell, seed=0) -> GrainSet:
    """``per_cell`` grains of every (class, depth) at distinct random positions."""
    rng = np.random.default_rng(seed)
    g = n_classes * n_z * per_cell
    cls = np.repeat(np.arange(n_classes), n_z * per_cell)
    z = np.tile(np.repeat(np.arange(n_z), per_cell), n_classes)
    return GrainSet(
        x_um=rng.uniform(0.0, 4000.0, g),
        y_um=rng.uniform(0.0, 4000.0, g),
        depth_index=z,
        size_class=cls,
        cluster_size=np.zeros(g, dtype=np.int64),
        init_time_s=np.full(g, np.inf),
        developed_fraction=np.zeros(g),
    )


# --- engine-backed tests ------------------------------------------------------------------


def test_record_cells_do_not_change_the_column(run, material, ctx):
    strip = dstep.develop_strip(
        material,
        "135",
        tuple(a[None, :] for a in run["exposure"]),
        EXPOSURE_TIME_S,
        develop_step(),
        ctx,
    )
    res = run["res"]
    np.testing.assert_array_equal(res.silver[:1], strip.silver)
    np.testing.assert_array_equal(res.initiated[:1], strip.initiated)
    hist = res.cell_history
    assert hist.times_s[0] == 0.0 and hist.times_s[-1] == res.bulk.times_s[-1]
    assert 2 <= hist.times_s.size <= 64
    full = run["full"].cell_history
    assert full.times_s.size == res.bulk.times_s.size > 64  # every step recorded
    np.testing.assert_array_equal(full.lambda_clock[-1], hist.lambda_clock[-1])


def test_per_grain_statistics_reproduce_ensemble_moments(run):
    """Initiated fraction, mean x and mean x^2 per size class (spec D1 2.4.10, 2.7.2)."""
    res, film = run["res"], run["film"]
    k, n_z = film.classes.count, film.grid.n_z
    grains = grid_grains(k, n_z, GRAINS_PER_CELL)
    out = develop_grains(grains, run["exposure"], first_cell(res.cell_history), film, seed=3)
    f_ens = np.asarray(res.initiated[0])
    x_ens = np.asarray(res.silver[0]) / class_silver_g_m2(film.classes)
    y_ens = np.asarray(res.silver_m2[0])
    assert np.all(f_ens > 0.02) and np.any(f_ens < 0.98)  # a test that can fail
    x = out.developed_fraction
    init = np.isfinite(out.init_time_s)
    assert np.all(x[~init] == 0.0) and np.all(x[init] > 0.0)
    for c in range(k):
        sel = out.size_class == c
        n = int(sel.sum())
        f = init[sel].mean()
        se_f = math.sqrt(max(f_ens[c] * (1.0 - f_ens[c]), 1e-12) / n)
        assert abs(f - f_ens[c]) <= SIGMAS * se_f, (c, f, f_ens[c])
        # x and x^2 integrate the interpolated histories: add the thinning tolerance.
        for est, ref in ((x[sel], x_ens[c]), (x[sel] ** 2, y_ens[c])):
            se = est.std() / math.sqrt(n)
            assert abs(est.mean() - ref) <= SIGMAS * se + THINNING_TOL, (c, est.mean(), ref)


def test_cell_history_thinning(run):
    """Spec D1 10 D1f: 64 records vs every step, per-grain developed fraction <= 1e-3."""
    film = run["film"]
    grains = grid_grains(film.classes.count, film.grid.n_z, 2000, seed=1)
    a = develop_grains(grains, run["exposure"], first_cell(run["res"].cell_history), film, 5)
    b = develop_grains(grains, run["exposure"], first_cell(run["full"].cell_history), film, 5)
    np.testing.assert_array_equal(a.cluster_size, b.cluster_size)
    np.testing.assert_array_equal(np.isfinite(a.init_time_s), np.isfinite(b.init_time_s))
    assert np.any(a.developed_fraction > 0.1)
    assert np.max(np.abs(a.developed_fraction - b.developed_fraction)) <= THINNING_TOL


def test_develop_patch_uniform_broadcasts(run, material, ctx):
    n_z = 4
    ev, es = run["exposure"]
    one = develop_patch(material, "135", (ev, es), EXPOSURE_TIME_S, develop_step(), ctx)
    hist = run["res"].cell_history
    assert one.lambda_clock.shape == (hist.times_s.size, 1, n_z)
    np.testing.assert_array_equal(one.lambda_clock[:, 0], hist.lambda_clock[:, 0])
    np.testing.assert_array_equal(one.kappa_integral[:, 0], hist.kappa_integral[:, 0])
    assert one.cell_spacing_um == 4.0
    tiled = (np.broadcast_to(ev, (3, 5, n_z)), np.broadcast_to(es, (3, 5, n_z)))
    many = develop_patch(material, "135", tiled, EXPOSURE_TIME_S, develop_step(), ctx, cell_um=2.0)
    assert many.lambda_clock.shape == (hist.times_s.size, 15, n_z)
    assert many.cell_spacing_um == 2.0
    for name in ("lambda_clock", "kappa_integral"):
        arr = getattr(many, name)
        assert not arr.flags.writeable
        np.testing.assert_array_equal(arr[:, 14], getattr(one, name)[:, 0])
    # The broadcast histories develop grains of any cell like the single column.
    grains = place_grains(film_classes(run), (10.0, 6.0), n_z, seed=2)
    a = develop_grains(grains, tiled, many, run["film"], 4)
    b = develop_grains(grains, (ev, es), one, run["film"], 4)
    np.testing.assert_array_equal(a.developed_fraction, b.developed_fraction)


def film_classes(run):
    return run["film"].classes


def non_uniform_patch(material):
    ctx = RunContext(Library(), profile="image")
    n_z = 2
    ev = np.full((2, 2, n_z), 0.3)
    ev[:, 1] = 30.0
    es = 0.01 * ev
    step = develop_step(60.0)
    hist = develop_patch(material, "135", (ev, es), EXPOSURE_TIME_S, step, ctx, record=16)
    return ctx, step, (ev, es), hist


def test_develop_patch_non_uniform(patched, material):
    """A 2 x 2 patch with lateral coupling: per-cell histories (Neumann-symmetric rows)."""
    ctx, step, (ev, es), hist = non_uniform_patch(material)
    r = hist.times_s.size
    assert 2 <= r <= 16 and hist.lambda_clock.shape == (r, 4, 2)
    assert hist.cell_spacing_um == 4.0
    np.testing.assert_allclose(hist.lambda_clock[:, 0], hist.lambda_clock[:, 2], rtol=1e-9)
    assert not np.allclose(hist.kappa_integral[-1, 1], hist.kappa_integral[-1, 0])
    bath = ctx.library.bath("d-76")
    film = dstep._conditions(material, "135", EXPOSURE_TIME_S, "image", step, bath, ctx.library)
    grains = place_grains(film.film.classes, (8.0, 8.0), 2, seed=1)
    out = develop_grains(grains, (ev, es), hist, film.film, 0)
    bright = np.floor(out.x_um / 4.0) == 1
    assert out.developed_fraction[bright].mean() > out.developed_fraction[~bright].mean()
    far = GrainSet(
        x_um=[9.0], y_um=[1.0], depth_index=[0], size_class=[0], cluster_size=[0],
        init_time_s=[np.inf], developed_fraction=[0.0],
    )  # fmt: skip
    with pytest.raises(ValueError, match="outside"):
        develop_grains(far, (ev, es), hist, film.film, 0)


@pytest.mark.xfail(
    strict=True,
    reason="engine: Lambda_z and K_z decrease between records when cells run against a given "
    "bulk trajectory (Lambda by ~0.03 with lateral coupling, ~2e-5 without); spec 2.7.2 calls "
    "them monotone",
)
def test_non_uniform_cell_histories_are_monotone(patched, material):
    _, _, _, hist = non_uniform_patch(material)
    assert np.all(np.diff(hist.lambda_clock, axis=0) >= 0.0)
    assert np.all(np.diff(hist.kappa_integral, axis=0) >= 0.0)


# --- synthetic histories ------------------------------------------------------------------


def linear_histories(rate_lam, rate_k, t_end, n_z, records=9) -> CellHistories:
    t = np.linspace(0.0, t_end, records)
    lam = np.repeat((rate_lam * t)[:, None, None], n_z, axis=2)
    kap = np.repeat((rate_k * t)[:, None, None], n_z, axis=2)
    return CellHistories(times_s=t, lambda_clock=lam, kappa_integral=kap, cell_spacing_um=4.0)


def test_develop_grains_exact_on_linear_histories(run):
    """PCHIP reproduces linear clocks: t0 = E / (h_n a), x = 1 - exp(-s_c b (T - t0))."""
    film = run["film"]
    n_z = film.grid.n_z
    a, b, t_end = 0.02, 0.01, 200.0
    grains = grid_grains(film.classes.count, n_z, 500, seed=7)
    out = develop_grains(grains, run["exposure"], linear_histories(a, b, t_end, n_z), film, 9)
    e = -np.log1p(-mdev.grain_uniforms(grains, 9, mdev.INITIATION_STREAM))
    h = np.asarray(film.hazards)[out.cluster_size]
    with np.errstate(divide="ignore"):
        t0 = np.where(h > 0.0, e / (h * a), np.inf)
    init = t0 <= t_end
    np.testing.assert_array_equal(np.isfinite(out.init_time_s), init)
    np.testing.assert_allclose(out.init_time_s[init], t0[init], rtol=1e-9, atol=1e-9)
    s_c = L_REF_UM * film.classes.surface_um2 / film.classes.volume_um3
    x = -np.expm1(-s_c[out.size_class[init]] * b * (t_end - t0[init]))
    np.testing.assert_allclose(out.developed_fraction[init], x, rtol=1e-9, atol=1e-12)
    assert np.all(out.developed_fraction[~init] == 0.0)
    assert np.all((out.cluster_size == 0) | (out.cluster_size >= 2))


def test_cluster_sizes_follow_the_latent_table(run):
    film = run["film"]
    n_z = film.grid.n_z
    grains = grid_grains(film.classes.count, n_z, GRAINS_PER_CELL // 4, seed=11)
    out = develop_grains(grains, run["exposure"], linear_histories(0.0, 0.0, 1.0, n_z), film, 2)
    ev, es = run["exposure"]
    cap = film.hazards.size - 1
    for c in (0, film.classes.count - 1):
        for z in range(n_z):
            sel = (out.size_class == c) & (out.depth_index == z)
            m = film.classes.volume_um3[c] * ev[z] + film.classes.surface_um2[c] * es[z]
            p = film.latent.lookup(np.array(m), c)
            freq = np.bincount(out.cluster_size[sel], minlength=cap + 1) / sel.sum()
            se = np.sqrt(p * (1.0 - p) / sel.sum())
            assert np.all(np.abs(freq - p) <= SIGMAS * se + 1e-12)
    assert np.all(np.isinf(out.init_time_s)) and np.all(out.developed_fraction == 0.0)


def test_develop_grains_deterministic(run):
    """Same seed: bit-identical; the same grain gets the same draws in any patch."""
    film = run["film"]
    n_z = film.grid.n_z
    hist = linear_histories(0.05, 0.02, 100.0, n_z)
    exp = run["exposure"]
    g1 = place_grains(film.classes, (40.0, 40.0), n_z, seed=4)
    g2 = place_grains(film.classes, (40.0, 40.0), n_z, seed=4, origin_um=(18.0, 22.0))
    a = develop_grains(g1, exp, hist, film, 6)
    a2 = develop_grains(g1, exp, hist, film, 6)
    b = develop_grains(g2, exp, hist, film, 6)
    for name in ("cluster_size", "init_time_s", "developed_fraction"):
        np.testing.assert_array_equal(getattr(a, name), getattr(a2, name))
    ka = {(x, y): i for i, (x, y) in enumerate(zip(a.x_um, a.y_um, strict=True))}
    common = [(ka[(x, y)], j) for j, (x, y) in enumerate(zip(b.x_um, b.y_um, strict=True))
              if (x, y) in ka]  # fmt: skip
    assert len(common) > 100
    ia, ib = (np.array(v) for v in zip(*common, strict=True))
    for name in ("cluster_size", "init_time_s", "developed_fraction"):
        np.testing.assert_array_equal(getattr(a, name)[ia], getattr(b, name)[ib])
    # Positions and development are the only changes; another seed changes the draws.
    np.testing.assert_array_equal(a.x_um, g1.x_um)
    other = develop_grains(g1, exp, hist, film, 7)
    assert not np.array_equal(other.cluster_size, a.cluster_size)


def test_develop_rejects_bad_input(run, material, ctx):
    film = run["film"]
    n_z = film.grid.n_z
    hist = linear_histories(0.05, 0.02, 100.0, n_z)
    exp = run["exposure"]
    grains = grid_grains(film.classes.count, n_z, 2)
    with pytest.raises(ValueError, match="exposure"):
        develop_grains(grains, (exp[0], exp[1][:-1]), hist, film, 0)
    with pytest.raises(ValueError, match="n_z"):
        develop_grains(grains, (exp[0][:-1], exp[1][:-1]), hist, film, 0)
    with pytest.raises(ValueError, match="non-negative"):
        develop_grains(grains, (-exp[0], exp[1]), hist, film, 0)
    with pytest.raises(ValueError, match="seed"):
        develop_grains(grains, exp, hist, film, -1)
    with pytest.raises(ValueError, match="cells"):
        tiled = tuple(np.broadcast_to(a, (2, 2, n_z)) for a in exp)
        develop_grains(grains, tiled, hist, film, 0)
    with pytest.raises(TypeError):
        develop_grains("grains", exp, hist, film, 0)
    bad = dataclasses.replace(grains, depth_index=np.full(grains.count, n_z))
    with pytest.raises(ValueError, match="depth"):
        develop_grains(bad, exp, hist, film, 0)
    step = develop_step()
    with pytest.raises(ValueError, match="cell_um"):
        develop_patch(material, "135", exp, EXPOSURE_TIME_S, step, ctx, cell_um=0.0)
    with pytest.raises(ValueError, match="record"):
        develop_patch(material, "135", exp, EXPOSURE_TIME_S, step, ctx, record=1)
    with pytest.raises(ValueError, match="exposure"):
        develop_patch(material, "135", (exp[0][None], exp[1][None]), EXPOSURE_TIME_S, step, ctx)
    with pytest.raises(ValueError, match="n_z"):
        develop_patch(material, "135", (exp[0][:2], exp[1][:2]), EXPOSURE_TIME_S, step, ctx)
