"""Microscope-mode RMS granularity and the cross-mode test (spec D1 6.6, 2.7.2; 10 D1f).

The films are the packaged Kodak files at prior (uncalibrated) parameters. They hardly
develop with the packaged kinetics, so the engine tests' kinetics are patched in
(``tests/develop/conftest.py`` TEST_RATES) and the granularity conditions of spec 6.6 are
developed for 15 min instead of 6.5 / 3.75 min: then T-Max 100 reaches net visual density
1.3 and Tri-X 0.57. The statistical comparator is ``rms_granularity(sample=False)``, the
closed form ``G_exp`` of the same column, so the ratio's sampling error is the microscope
side's alone.
"""

import dataclasses
import importlib.util
import math
import sys
import warnings
from pathlib import Path

import pytest

from darkroom_atlas.data.library import Library
from darkroom_atlas.develop import step as dstep
from darkroom_atlas.micro.measure import micro_granularity
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.validate import sensitometer as sen
from darkroom_atlas.validate.conditions import conditions_for


def _load_helpers():
    name = "d1c_develop_conftest"
    if name not in sys.modules:
        path = Path(__file__).resolve().parents[1] / "develop" / "conftest.py"
        spec = importlib.util.spec_from_file_location(name, path)
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)
    return sys.modules[name]


_h = _load_helpers()
T_MAX = ("kodak/t-max-100", "train")
TRI_X = ("kodak/tri-x-400", "within")
DEV_TIME_S = 900.0  # long enough to reach net density 1.0 (module docstring)
RATIO_BOUNDS = (0.94, 1.06)  # spec D1 10, D1f test_micro_vs_statistical_granularity
PATCH_UM = 1000.0  # one patch: ~3.5e6 T-Max grains, peak memory ~1.9 GB, 400 apertures
SEEDS = (1, 2, 3, 4)  # four independent patches pooled: 1600 apertures, SE ~1.8 %


@pytest.fixture(scope="module")
def patched():
    with pytest.MonkeyPatch.context() as mp:
        real = dstep.resolve_kinetics
        mp.setattr(dstep, "resolve_kinetics", lambda *a: _h.with_test_rates(real(*a)))
        yield


@pytest.fixture(scope="module")
def ctx():
    return RunContext(Library(), profile="image")


def granularity_condition(film, ctx):
    material_id, split = film
    (c,) = [
        c
        for c in conditions_for(material_id, ctx.library, split=split)
        if c.source.endswith("#facts/rms-granularity")
    ]
    return dataclasses.replace(c, times_s=(DEV_TIME_S,))


# --- default tests (fixed exposure, small patches) ----------------------------------------


@pytest.fixture
def fixed_exposure(monkeypatch):
    """Skip the strip solve: a fixed exposure in lux*s (T-Max reaches net D ~ 0.3 there)."""
    monkeypatch.setattr(sen, "exposure_for_net_density", lambda *a, **k: 0.05)


def test_micro_granularity_deterministic(patched, ctx, fixed_exposure):
    c = granularity_condition(T_MAX, ctx)
    a = micro_granularity(c, ctx, net_density=0.3, patch_um=150.0, seed=5)
    b = micro_granularity(c, ctx, net_density=0.3, patch_um=150.0, seed=5)
    other = micro_granularity(c, ctx, net_density=0.3, patch_um=150.0, seed=6)
    assert (a.rms, a.standard_error, a.net_density, a.n_apertures) == (
        b.rms, b.standard_error, b.net_density, b.n_apertures,
    )  # fmt: skip
    assert a.rms != other.rms
    assert a.n_apertures == 9  # floor((150 - 2 r_max) / 48)^2
    assert a.rms > 0.0 and math.isfinite(a.rms)
    assert a.standard_error == pytest.approx(a.rms / math.sqrt(2.0 * 8))
    assert math.isnan(a.expected_rms) and math.isnan(a.b_ap)
    assert 0.0 < a.net_density < 2.0


def test_micro_granularity_unreachable_density_is_nan(patched, ctx, monkeypatch):
    monkeypatch.setattr(sen, "exposure_for_net_density", lambda *a, **k: math.nan)
    g = micro_granularity(granularity_condition(T_MAX, ctx), ctx, net_density=9.0)
    assert math.isnan(g.rms) and math.isnan(g.net_density) and g.n_apertures == 0


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"net_density": 0.0}, "net_density"),
        ({"net_density": math.nan}, "net_density"),
        ({"net_density": True}, "net_density"),
        ({"net_density": 1.0, "patch_um": 0.0}, "patch_um"),
        ({"net_density": 1.0, "patch_um": 2500.0}, "patch_um"),
        ({"net_density": 1.0, "patch_um": 40.0}, "aperture"),
        ({"net_density": 1.0, "seed": -1}, "seed"),
        ({"net_density": 1.0, "seed": 1.5}, "seed"),
    ],
)
def test_micro_granularity_rejects_bad_input(ctx, kwargs, match):
    with pytest.raises(ValueError, match=match):
        micro_granularity(granularity_condition(T_MAX, ctx), ctx, **kwargs)


def test_micro_granularity_rejects_bad_condition(ctx):
    with pytest.raises(TypeError):
        micro_granularity("tmax", ctx, net_density=1.0)


# --- cross-mode test ----------------------------------------------------------------------


def _unreachable(film: str, top: float):
    return pytest.mark.xfail(
        strict=True,
        reason=f"{film} at prior parameters tops out at net density ~{top} even with the test "
        "kinetics and 15 min development; needs the calibrated film (D1e)",
    )


@pytest.mark.slow
@pytest.mark.parametrize(
    ("film", "density"),
    [
        (T_MAX, 0.3),
        (T_MAX, 1.0),
        pytest.param(T_MAX, 2.0, marks=_unreachable("T-Max", 1.3)),
        (TRI_X, 0.3),
        pytest.param(TRI_X, 1.0, marks=_unreachable("Tri-X", 0.57)),
        pytest.param(TRI_X, 2.0, marks=_unreachable("Tri-X", 0.57)),
    ],
)
def test_micro_vs_statistical_granularity(patched, ctx, film, density):
    """sigma_D of the microscope mode over that of the statistical mode (spec 10 D1f).

    Four independent 1 mm patches are pooled (1600 apertures): the ratio's standard error
    (~1.8 %) is small enough that the spec window [0.94, 1.06] is the test.
    """
    from darkroom_atlas.validate.metrics import rms_granularity

    c = granularity_condition(film, ctx)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        stat = rms_granularity(c, ctx, net_density=density, sample=False)
    assert math.isfinite(stat.expected_rms), "the condition does not reach the density"
    runs = [
        micro_granularity(c, ctx, net_density=density, patch_um=PATCH_UM, seed=s) for s in SEEDS
    ]
    assert all(r.net_density == pytest.approx(stat.net_density, abs=1e-12) for r in runs)
    n = sum(r.n_apertures for r in runs)
    pooled = math.sqrt(sum(r.n_apertures * r.rms**2 for r in runs) / n)
    ratio = pooled / stat.expected_rms
    se = ratio / math.sqrt(2.0 * (n - 1))
    print(f"{c.material_id} D={density}: micro {pooled:.3f}, statistical {stat.expected_rms:.3f}, "
          f"ratio {ratio:.4f} +- {se:.4f} ({n} apertures)")  # fmt: skip
    assert 3.0 * se < RATIO_BOUNDS[1] - 1.0  # the window, not the sampling error, decides
    assert RATIO_BOUNDS[0] <= ratio <= RATIO_BOUNDS[1]
