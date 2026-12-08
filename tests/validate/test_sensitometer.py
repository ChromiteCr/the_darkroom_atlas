"""Virtual sensitometer (spec D1 6.1, 6.2): real films from data/ with real developers."""

import dataclasses
import math
import time

import numpy as np
import pytest

from darkroom_atlas.data.library import Library
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.validate import metrics as vm
from darkroom_atlas.validate import sensitometer as vs
from darkroom_atlas.validate.conditions import conditions_for

TRI_X = "kodak/tri-x-400"
# A short wedge (every other step of spec 6.1) keeps the tests fast.
SHORT_WEDGE = np.arange(-4.0, 0.51, 0.3)


@pytest.fixture(scope="module")
def lib() -> Library:
    return Library()


@pytest.fixture(scope="module")
def ctx(lib: Library) -> RunContext:
    return RunContext(lib, profile="calibration", workers=1, memory_budget_gb=3.0)


@pytest.fixture(scope="module")
def d76(lib: Library):
    """Tri-X 35 mm in D-76 stock, large tank (a training condition), times 4 and 8 min."""
    (c,) = [
        c
        for c in conditions_for(TRI_X, lib, split="train")
        if c.source.endswith("char-35mm-d76-08min.csv")
    ]
    return dataclasses.replace(c, times_s=(240.0, 480.0))


@pytest.fixture(scope="module")
def strip(d76, ctx):
    return vs.sensitometric_strip(d76, ctx, log_h=SHORT_WEDGE)


# ---------------------------------------------------------------------------------------
# Wedge and light
# ---------------------------------------------------------------------------------------


def test_default_wedge_spans_spec_range():
    x = vs.wedge_log_h()
    assert x[0] == -4.0 and 1.0 - 1e-9 <= x[-1] < 1.15 and x.size == 35
    np.testing.assert_allclose(np.diff(x), 0.15, rtol=0, atol=1e-12)


def test_reference_wedge_covers_curve_with_margin():
    x = vs.wedge_log_h(np.array([-3.0, -1.1, 0.2]))
    assert x[0] == pytest.approx(-3.3) and x[-1] >= 0.5 - 1e-9 and x[-1] < 0.5 + 0.15


def test_wedge_rejects_bad_reference():
    for bad in (np.array([]), np.array([0.0, np.nan]), np.zeros((2, 2))):
        with pytest.raises(ValueError):
            vs.wedge_log_h(bad)


def test_lens_transmittance_anchors():
    wl = np.array([300.0, 350.0, 380.0, 400.0, 440.0, 500.0, 640.0, 690.0, 750.0])
    np.testing.assert_allclose(
        vs.lens_transmittance(wl), [0, 0, 0.42, 0.74, 0.94, 0.97, 0.97, 0.94, 0.94], atol=1e-12
    )


def test_illuminant_normalised_to_one_lux(ctx):
    from darkroom_atlas.spectral import cmf_xyz

    for name in ("iso_daylight", "A"):
        s = vs.sensitometric_spectrum(name, ctx.grid)
        assert float(np.sum(s * cmf_xyz(ctx.grid)[:, 1])) == pytest.approx(1.0, rel=1e-12)
    with pytest.raises(ValueError):
        vs.sensitometric_spectrum("D65", ctx.grid)


# ---------------------------------------------------------------------------------------
# Strip
# ---------------------------------------------------------------------------------------


def test_strip_shapes_and_read_only(strip, d76):
    assert strip.condition is d76
    assert strip.visual.shape == strip.type2.shape == (2, SHORT_WEDGE.size)
    assert strip.base_fog_visual.shape == strip.base_fog_type2.shape == (2,)
    np.testing.assert_array_equal(strip.times_s, [240.0, 480.0])
    with pytest.raises(ValueError):
        strip.visual[0, 0] = 1.0
    assert np.all(np.isfinite(strip.visual)) and np.all(np.isfinite(strip.type2))


def test_strip_monotone_in_exposure(strip):
    for d in (strip.visual, strip.type2):
        assert np.all(np.diff(d, axis=1) >= -1e-9)
        assert np.all(d[:, -1] > d[:, 0])


def test_zero_patch_is_base_plus_fog(strip, d76, ctx):
    # The unexposed patch lies below every exposed step and is the limit of the wedge at
    # vanishing exposure; it is above the clear base (fog plus base density).
    assert np.all(strip.base_fog_visual <= strip.visual[:, 0] + 1e-12)
    low = vs.sensitometric_strip(d76, ctx, log_h=np.array([-9.0, -8.5]))
    np.testing.assert_allclose(low.visual[:, 0], low.base_fog_visual, atol=1e-6)
    np.testing.assert_allclose(low.base_fog_visual, strip.base_fog_visual, atol=1e-6)
    assert np.all(strip.base_fog_visual > 0.0)


def test_longer_development_gives_more_density(strip):
    net = strip.visual - strip.base_fog_visual[:, None]
    assert np.all(net[1, 2:] > net[0, 2:])


def test_strip_deterministic(strip, d76, ctx):
    again = vs.sensitometric_strip(d76, ctx, log_h=SHORT_WEDGE)
    np.testing.assert_array_equal(again.visual, strip.visual)
    np.testing.assert_array_equal(again.type2, strip.type2)


def test_more_development_gives_higher_contrast_index(lib, ctx):
    (c,) = [
        c
        for c in conditions_for(TRI_X, lib, split="train")
        if c.source.endswith("char-35mm-d76-08min.csv")
    ]
    c = dataclasses.replace(c, times_s=(360.0, 600.0))
    s = vs.sensitometric_strip(c, ctx)
    ci = [vm.contrast_index(s.log_h, s.visual[i], s.base_fog_visual[i]) for i in range(2)]
    assert math.isfinite(ci[0]) and ci[1] > ci[0]


def test_batch_matches_strip(d76, ctx):
    short = dataclasses.replace(d76, times_s=(240.0,))
    (b,) = vs.sensitometric_batch([short], ctx)
    a = vs.sensitometric_strip(short, ctx)
    np.testing.assert_array_equal(a.visual, b.visual)
    assert vs.sensitometric_batch([], ctx) == []


def test_strip_rejects_bad_input(d76, ctx):
    for bad in (
        np.array([0.0]),
        np.array([0.0, 0.0]),
        np.array([1.0, 0.0]),
        np.array([0.0, np.inf]),
        np.zeros((2, 2)),
    ):
        with pytest.raises(ValueError):
            vs.sensitometric_strip(d76, ctx, log_h=bad)
    with pytest.raises(TypeError):
        vs.sensitometric_strip("tri-x", ctx)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        vs.sensitometric_strip(d76, None)  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        vs.sensitometric_strip(dataclasses.replace(d76, film_format="4x5"), ctx)


# ---------------------------------------------------------------------------------------
# Exposure for a net density
# ---------------------------------------------------------------------------------------


def test_exposure_for_net_density_inverts_strip(strip, d76, ctx):
    # The real film at prior (uncalibrated) parameters reaches only ~0.013 D net, so
    # the target is half the strip's net range at the last time.
    last = dataclasses.replace(d76, times_s=(d76.times_s[-1],))
    net = strip.visual[-1] - strip.base_fog_visual[-1]
    target = 0.5 * float(net.max())
    h = vs.exposure_for_net_density(last, target, ctx)
    assert math.isfinite(h) and h > 0.0
    check = vs.sensitometric_strip(last, ctx, log_h=np.array([math.log10(h), math.log10(h) + 1]))
    got = check.visual[0, 0] - check.base_fog_visual[0]
    assert got == pytest.approx(target, abs=1e-4 * max(1.0, target) + 2e-3 * target)


def test_exposure_for_net_density_nan_when_unreachable(d76, ctx):
    assert math.isnan(vs.exposure_for_net_density(d76, 5.0, ctx))


def test_net_density_beyond_the_default_wedge(monkeypatch):
    """A density the default wedge (top log H +1.1) does not reach is solved on the long
    wedge; a density the default wedge brackets is solved exactly as before, without it."""
    strips = []

    def develop(ev, es, _mask, _area):  # D = 0.6 (log H + 2), between 0 and 3
        strips.append(ev.size)
        with np.errstate(divide="ignore"):
            return np.clip(0.6 * (np.log10(ev) + 2.0), 0.0, 3.0)

    monkeypatch.setattr(vs, "_exposures", lambda film, photons: (
        np.append(photons[:, 0], 0.0), None))  # fmt: skip
    unit = np.array([1.0])
    default = vs.wedge_log_h()
    assert default[-1] < 4.0 / 3.0  # net 2.0 lies above the default wedge
    (inside,) = vs.solve_net_density(develop, None, unit, (1.0,))
    assert max(strips) == default.size + 1  # no long strip for a bracketed density
    assert inside == vs._solve_log_scale(develop, None, unit, default, (1.0,))[0]
    strips.clear()
    x = vs.solve_net_density(develop, None, unit, (1.0, 2.0, 5.0))
    assert x[0] == inside
    assert x[1] == pytest.approx(4.0 / 3.0, abs=1e-9)
    assert math.isnan(x[2])  # above the film's maximum density: not reached on any wedge
    assert max(strips) == vs.wedge_log_h(np.array(vs.WEDGE_LONG) + [0.3, -0.3]).size + 1


def test_exposure_for_net_density_rejects_bad_target(d76, ctx):
    for bad in (0.0, -0.1, math.nan, math.inf, True):
        with pytest.raises(ValueError):
            vs.exposure_for_net_density(d76, bad, ctx)  # type: ignore[arg-type]


# ---------------------------------------------------------------------------------------
# Smoke: a real training condition on the full default wedge
# ---------------------------------------------------------------------------------------


@pytest.mark.slow
def test_smoke_tri_x_d76_training_strip(lib, ctx):
    cs = [
        c
        for c in conditions_for(TRI_X, lib, split="train")
        if c.developer == "d-76" and c.source.endswith("char-35mm-d76-08min.csv")
    ]
    assert cs
    t0 = time.perf_counter()
    s = vs.sensitometric_strip(cs[0], ctx)
    wall = time.perf_counter() - t0
    print(f"\n{cs[0].source}: one strip ({s.log_h.size} steps) in {wall:.2f} s")
    print(f"base+fog visual {s.base_fog_visual[-1]:.4f}")
    for x, d in zip(s.log_h, s.visual[-1], strict=True):
        print(f"  log H {x:+.2f}  D {d:.4f}")
    assert np.all(np.isfinite(s.visual))
    assert np.all(np.diff(s.visual[-1]) >= -1e-9)
