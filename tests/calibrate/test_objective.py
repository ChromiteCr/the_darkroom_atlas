"""Calibration objective: residual rows, penalties, leakage and the sparse Jacobian
(spec D1 7.2, 7.4, 7.5, 7.7).

The tests run against a cheap analytic stand-in for the sensitometer (:func:`fake_strip` and
friends) that reads its parameters through ``ctx.library`` exactly as the real chain does.
"""

import dataclasses
import math

import numpy as np
import pytest

from darkroom_atlas.calibrate.objective import (
    A550_BOUNDS,
    Objective,
    ResidualDetail,
    SensitometerSimulator,
    _agent_classes,
    layer_absorptance_550,
    residuals,
    residuals_detail,
    stage_observations,
)
from darkroom_atlas.calibrate.parameters import (
    LibraryOverlay,
    current_values,
    parameter_specs,
    to_theta,
)
from darkroom_atlas.data import Library
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.validate.reference import Observation, training_observations
from darkroom_atlas.validate.sensitometer import StripResult, wedge_log_h
from darkroom_atlas.validate.splits import LeakageError, TrainingLibrary

TX = "kodak/tri-x-400"
TM = "kodak/t-max-100"
TX_E = "films/kodak/tri-x-400:emulsion"


# ---- analytic stand-in for the chain -------------------------------------------------------


def _layer(library, material_id):
    (layer,) = library.material(material_id).emulsion_layers
    return layer


_CLASSES: dict[str, tuple[str, ...]] = {}


def _classes(developer):
    """Kinetic classes of the developing agents of a packaged bath (fixed by the data)."""
    if developer not in _CLASSES:
        _CLASSES[developer] = tuple(sorted(_agent_classes(Library())(developer)))
    return _CLASSES[developer]


def fake_strip(condition, ctx, *, log_h=None):
    """A smooth toe-and-line strip whose speed, contrast and fog follow the film and developer.

    Its rate follows ``k_et`` of the agents the developer contains, as the real chain does: a
    constant of an agent that a bath lacks does not reach that bath.
    """
    lib = ctx.library
    layer = _layer(lib, condition.material_id)
    eta = float(layer.latent.efficiency.value)
    cp = float(layer.development.covering_power.value)
    sl = float(layer.grain.sigma_log.value)
    fog = 0.2 + 100.0 * float(layer.development.fog_hazard_ratio.value)
    agents = lib.kinetics().agents
    k_et = float(np.mean([agents[c].k_et.value for c in _classes(condition.developer)]))
    bath = lib.bath(condition.developer)
    strength = sum(float(c.amount.value) for c in bath.components) / 100.0
    rate = 20.0 * k_et * strength * math.exp(0.07 * (condition.temperature_c - 20.0))
    x = wedge_log_h() if log_h is None else np.asarray(log_h, dtype=np.float64)
    times = np.asarray(condition.times_s, dtype=np.float64)
    gamma = 1.5 * cp * (1.0 - np.exp(-rate * times / 300.0))
    centre = -2.8 - math.log10(eta / 0.5)
    width = 0.2 + 0.2 * sl
    shape = width * np.logaddexp(0.0, (x - centre) / width)  # toe into a straight line
    visual = fog + gamma[:, None] * shape[None, :]
    base = np.full(times.size, fog)
    return StripResult(condition, x, times, visual, visual + 0.01, base, base + 0.01)


def fake_spectral(condition, ctx, *, exposure_time_s, criteria, bands_nm):
    layer = _layer(ctx.library, condition.material_id)
    peak = 1e3 / float(layer.optics.dye_bands[0].peak_wavenumber.value)
    b = np.asarray(bands_nm, dtype=np.float64)
    shape = -(((b - peak) / 80.0) ** 2)
    return np.stack([shape - 0.1 * c for c in criteria], axis=1)


def fake_mtf(condition, frequencies, ctx, *, method):
    layer = _layer(ctx.library, condition.material_id)
    a = float(layer.optics.psf_length.value)
    return 100.0 * np.exp(-np.asarray(frequencies, dtype=np.float64) * a / 50.0)


@dataclasses.dataclass(frozen=True)
class _Granularity:
    expected_rms: float


def fake_granularity(condition, ctx, *, net_density, sample):
    layer = _layer(ctx.library, condition.material_id)
    return _Granularity(10.0 * float(layer.grain.mean_diameter.value) * net_density)


@dataclasses.dataclass(frozen=True)
class _Reciprocity:
    stops: np.ndarray


def fake_reciprocity(
    condition, times, ctx, *, criteria, development_change=True, development_percent=None
):
    assert development_change is False  # the objective reads the stops only
    layer = _layer(ctx.library, condition.material_id)
    tau = float(layer.latent.tau0_median.value)
    t = np.asarray(times, dtype=np.float64)
    pct = np.zeros(t.shape) if development_percent is None else np.asarray(development_percent)
    stops = np.log2(1.0 + t / tau) - np.log2(1.0 + pct / 100.0)  # less development, more light
    return _Reciprocity(stops[:, None] + np.zeros((1, len(criteria))))


def fake_ph(library, bath_id, dilution, temperature_c):
    bath = library.bath(bath_id)
    eps = library.kinetics().activity.delta_eps
    return (
        8.0
        + 0.01 * sum(float(c.amount.value) for c in bath.components)
        + float(eps["borate"].value)
    )


FAKE = SensitometerSimulator(
    strip=fake_strip,
    spectral_sensitivity=fake_spectral,
    mtf=fake_mtf,
    granularity=fake_granularity,
    reciprocity=fake_reciprocity,
    ph=fake_ph,
)


# ---- fixtures -------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def training() -> TrainingLibrary:
    return TrainingLibrary(Library())


@pytest.fixture(scope="module")
def observations(training) -> list[Observation]:
    return training_observations(training)


@pytest.fixture(scope="module")
def ctx(training) -> RunContext:
    return RunContext(library=training, profile="calibration")


def _theta(library, specs):
    return to_theta(specs, current_values(library, specs))


# ---- stage selection ------------------------------------------------------------------------


def test_stage_observations_follow_spec_7_3(observations) -> None:
    a = stage_observations(observations, "A")
    assert a and all(o.kind == "ph" for o in a)
    b = stage_observations(observations, "B", films=[TX])
    assert b and all(o.kind == "spectral" and o.condition.material_id == TX for o in b)
    c = stage_observations(observations, "C_film", films=[TM])
    kinds = {o.kind for o in c}
    assert kinds == {"density", "mtf", "reciprocity", "granularity"}
    assert all(o.condition.material_id == TM for o in c)
    assert all(o.condition.developer == "d-76" for o in c if o.kind == "density")
    d = stage_observations(observations, "D")
    assert [o for o in d if o.kind == "ph"] == a
    assert {o.kind for o in d} == {"density", "ci", "table_ci", "ph", "mtf"}
    assert not any(o.kind == "speed" for o in d)  # speed is report-only (7.2)
    # The chemistry sets the adjacency amplitude, so its block fits the MTF tails too (6.7).
    tails = [o for o in d if o.kind == "mtf"]
    assert {o.condition.material_id for o in tails} == {TX, TM}
    assert all(o.condition.developer == "d-76" for o in tails)
    assert tails == [o for o in stage_observations(observations, "C") if o.kind == "mtf"]
    assert not [
        o
        for o in stage_observations(observations, "D", films=[TX])
        if (o.kind == "mtf" and o.condition.material_id == TM)
    ]
    e = stage_observations(observations, "E")
    assert len(e) == len({o.item_id for o in e})  # an observation of both blocks is listed once
    with pytest.raises(ValueError, match="unknown stage"):
        stage_observations(observations, "Z")


# ---- residual rows --------------------------------------------------------------------------


def test_real_ph_formula_variants_and_offset(training, observations, ctx) -> None:
    from darkroom_atlas.validate.reference import takes_delta_cc

    specs = parameter_specs(training, "A")
    obs = stage_observations(observations, "A")
    objective = Objective(specs, obs, training, ctx, include_prior=False)
    theta = _theta(training, specs)
    jac = objective.jacobian(theta)
    np.testing.assert_array_equal(jac, objective.jacobian(theta, sparse=False))
    assert jac.shape == (11, 8)
    assert np.linalg.matrix_rank(jac) == 7
    amine = next(i for i, s in enumerate(specs) if s.name.endswith(".amine"))
    assert np.linalg.matrix_rank(np.delete(jac, amine, axis=1)) == 7
    delta = next(i for i, s in enumerate(specs) if s.name == "calibration:delta_cc")
    np.testing.assert_allclose(jac[:, delta], [10 if takes_delta_cc(o) else 0 for o in obs])
    values = {
        o.item_id: float(v[0])
        for o, v in zip(obs, objective.evaluate(theta).simulated, strict=True)
    }
    # Dimezone S ionises in the model at pKa 8.5. The 10.76 in D1 12.4 assumes
    # non-ionising Dimezone S (see tests/chemistry/test_solution.py).
    assert values["bath:xtol#ph_anchors/stock#part-a"] == pytest.approx(10.439, abs=0.001)
    prefix = "bath:d-76-published#ph_anchors/stock"
    assert values[f"{prefix}#cc-12#delta_cc"] < values[f"{prefix}#delta_cc"]
    assert values[f"{prefix}#delta_cc"] < values[f"{prefix}#cc-11#delta_cc"]
    assert values[f"{prefix}#cc-11#delta_cc"] < values[f"{prefix}#cc-10#delta_cc"]


def test_prior_rows_only_with_include_prior(training, observations, ctx) -> None:
    specs = parameter_specs(training, "A")
    obs = stage_observations(observations, "A")
    theta = _theta(training, specs)
    with_prior = residuals_detail(theta, specs, obs, training, ctx, simulator=FAKE)
    data_only = residuals_detail(
        theta, specs, obs, training, ctx, include_prior=False, simulator=FAKE
    )
    n_prior = sum(math.isfinite(s.prior_tau) for s in specs)
    assert n_prior == 4  # the four delta_eps carry normal priors (spec D1 2.3.6)
    assert int(np.sum(with_prior.row_kind == "prior")) == n_prior
    assert int(np.sum(data_only.row_kind == "prior")) == 0
    assert set(data_only.row_kind) == {"data"}
    np.testing.assert_array_equal(with_prior.data, data_only.values)
    assert data_only.values.size == sum(o.y.size for o in obs)


def test_prior_row_value(training, observations, ctx) -> None:
    specs = parameter_specs(training, "A")
    obs = stage_observations(observations, "A")
    theta = _theta(training, specs)
    i = next(k for k, s in enumerate(specs) if s.name.endswith("delta_eps.borate"))
    theta[i] += 0.3
    detail = residuals_detail(theta, specs, obs, training, ctx, simulator=FAKE)
    row = detail.labels.index(f"prior:{specs[i].name}")
    assert detail.values[row] == pytest.approx(0.3 / specs[i].prior_tau, rel=1e-12)


def test_reciprocity_rows_pass_kodaks_development_change(training, observations, ctx) -> None:
    """Spec 6.8: one call per film with each row's development change (T-Max prints none)."""
    calls = []

    def recording(condition, times, ctx, **kw):
        calls.append((condition.material_id, list(times), list(kw["development_percent"])))
        return fake_reciprocity(condition, times, ctx, **kw)

    specs = parameter_specs(training, "C")
    obs = [o for o in stage_observations(observations, "C") if o.kind == "reciprocity"]
    sim = dataclasses.replace(FAKE, reciprocity=recording)
    detail = residuals_detail(_theta(training, specs), specs, obs, training, ctx, simulator=sim)
    got = {m: dict(zip(t, p, strict=True)) for m, t, p in calls}
    assert len(calls) == 2
    assert got[TX] == {1e-4: 15.0, 1e-3: 10.0, 0.01: 0.0, 0.1: 0.0, 1.0: -10.0, 10.0: -20.0}
    assert set(got[TM].values()) == {0.0} and len(got[TM]) == 6
    # Each row gets the simulated value of its own time and development change.
    for o, sim_value in zip(obs, detail.simulated, strict=True):
        tau = float(_layer(training, o.condition.material_id).latent.tau0_median.value)
        t = float(o.x[0])
        expect = math.log2(1.0 + t / tau) - math.log2(1.0 + o.development_percent / 100.0)
        assert float(sim_value[0]) == pytest.approx(expect, rel=1e-12)


def test_data_row_is_weighted_difference_over_sigma(training, observations, ctx) -> None:
    specs = parameter_specs(training, "C", films=[TX])
    obs = [o for o in stage_observations(observations, "C", films=[TX]) if o.kind == "density"]
    theta = _theta(training, specs)
    detail = residuals_detail(theta, specs, obs, training, ctx, simulator=FAKE)
    k = 0
    for o, sim in zip(obs, detail.simulated, strict=True):
        expect = np.sqrt(o.weight) * (sim - o.y) / o.sigma
        np.testing.assert_allclose(detail.values[k : k + o.y.size], expect, rtol=0, atol=0)
        k += o.y.size
    # The density is the strip's PCHIP at the reference log H (spec 7.2); the 0.15 wedge
    # interpolates the smooth stand-in to well under the 0.04 D sigma.
    o = obs[0]
    strip = fake_strip(o.condition, ctx, log_h=o.x)
    np.testing.assert_allclose(detail.simulated[0], strip.visual[0], atol=1e-4)


def test_penalty_rows_for_film_stages(training, observations, ctx) -> None:
    specs = parameter_specs(training, "C")
    obs = stage_observations(observations, "C")
    theta = _theta(training, specs)
    detail = residuals_detail(theta, specs, obs, training, ctx, simulator=FAKE)
    labels = [lab for lab, k in zip(detail.labels, detail.row_kind, strict=True) if k == "penalty"]
    assert labels == [f"penalty:A_550:{TM}", f"penalty:A_550:{TX}", f"penalty:d_50:{TM}"]
    # The prior centres lie inside both boxes, so the one-sided penalties are zero (7.1).
    assert np.all(detail.values[detail.row_kind == "penalty"] == 0.0)
    data_only = residuals_detail(
        theta, specs, obs, training, ctx, include_prior=False, simulator=FAKE
    )
    assert "penalty" not in set(data_only.row_kind)
    # No film parameter, no penalty rows (stages A and D).
    d = residuals_detail(
        _theta(training, parameter_specs(training, "A")),
        parameter_specs(training, "A"),
        stage_observations(observations, "A"),
        training,
        ctx,
        simulator=FAKE,
    )
    assert "penalty" not in set(d.row_kind)


def test_a550_matches_the_data_file_note(training, ctx) -> None:
    # data/films/kodak/tri-x-400.yaml: "A_550 is 0.51 (two-stream, 135)".
    assert layer_absorptance_550(training, TX, ctx) == pytest.approx(0.51, abs=0.005)


def test_a550_penalty_is_one_sided(training, observations, ctx) -> None:
    specs = parameter_specs(training, "C", films=[TX])
    obs = stage_observations(observations, "C", films=[TX])
    i = next(k for k, s in enumerate(specs) if s.name.endswith("/s_abs"))
    theta = _theta(training, specs)
    theta[i] = 1.0  # ten times the absorption: A_550 above 0.6
    detail = residuals_detail(theta, specs, obs, training, ctx, simulator=FAKE)
    lib = LibraryOverlay(training, {specs[i].name: 1.0})
    a550 = layer_absorptance_550(lib, TX, ctx)
    assert a550 > A550_BOUNDS[1]
    row = detail.labels.index(f"penalty:A_550:{TX}")
    assert detail.values[row] == pytest.approx((a550 - 0.6) / 0.02, rel=1e-12)


def test_residuals_always_finite(training, observations, ctx) -> None:
    specs = parameter_specs(training, "D")
    obs = [o for o in stage_observations(observations, "D") if o.kind == "ci"][:2]

    def flat_strip(condition, ctx, *, log_h=None):
        s = fake_strip(condition, ctx, log_h=log_h)
        if condition.developer == "xtol":  # no 0.2/2.2 construction on a flat curve
            flat = np.full_like(s.visual, 0.3)
            return dataclasses.replace(s, visual=flat, type2=flat)
        return s

    obs = [o for o in stage_observations(observations, "D") if o.kind == "ci"]
    xtol = [o for o in obs if o.condition.developer == "xtol"][:1]
    other = [o for o in obs if o.condition.developer == "d-76"][:1]
    sim = dataclasses.replace(FAKE, strip=flat_strip)
    detail = residuals_detail(
        _theta(training, specs),
        specs,
        xtol + other,
        training,
        ctx,
        include_prior=False,
        simulator=sim,
    )
    assert np.all(np.isfinite(detail.values))
    n = xtol[0].y.size
    assert detail.n_penalised == n
    np.testing.assert_allclose(detail.values[:n], 0.5 / xtol[0].sigma, rtol=1e-15)


def test_diverged_development_is_penalised_not_raised(training, observations, ctx) -> None:
    """A development that diverges at a parameter point (an unstable fixed step far from any
    working developer) is a failed simulation of that strip: its rows take the penalty and the
    other strips are unaffected. Any other error still stops the evaluation."""
    from darkroom_atlas.develop.ensemble import DevelopmentDiverged

    specs = parameter_specs(training, "D")

    def diverging(condition, ctx, *, log_h=None):
        if condition.developer == "xtol":
            raise DevelopmentDiverged("development diverged in the step from 3 s to 6 s")
        return fake_strip(condition, ctx, log_h=log_h)

    def broken(condition, ctx, *, log_h=None):
        raise ValueError("not a numerical failure")

    obs = [o for o in stage_observations(observations, "D") if o.kind == "ci"]
    xtol = [o for o in obs if o.condition.developer == "xtol"][:1]
    other = [o for o in obs if o.condition.developer == "d-76"][:1]
    theta = _theta(training, specs)
    kw = {"include_prior": False}
    detail = residuals_detail(
        theta,
        specs,
        xtol + other,
        training,
        ctx,
        simulator=dataclasses.replace(FAKE, strip=diverging),
        **kw,
    )
    clean = residuals_detail(theta, specs, other, training, ctx, simulator=FAKE, **kw)
    n = xtol[0].y.size
    assert detail.n_penalised == n and np.all(np.isnan(detail.simulated[0]))
    np.testing.assert_allclose(detail.values[:n], 0.5 / xtol[0].sigma, rtol=1e-15)
    np.testing.assert_array_equal(detail.values[n:], clean.values)
    with pytest.raises(ValueError, match="not a numerical failure"):
        residuals_detail(
            theta,
            specs,
            other,
            training,
            ctx,
            simulator=dataclasses.replace(FAKE, strip=broken),
            **kw,
        )


@pytest.mark.parametrize("stage", ["C", "D"])
def test_residuals_always_finite_at_sobol_starts(training, observations, ctx, stage) -> None:
    """Spec D1 10 (``test_residuals_always_finite``): finite at the 8 Sobol starts of 7.4."""
    from darkroom_atlas.calibrate.fit import sample_starts

    specs = parameter_specs(training, stage, films=[TX])
    obs = stage_observations(observations, stage, films=[TX])
    objective = Objective(specs, obs, training, ctx, simulator=FAKE)
    for theta in sample_starts(specs, 8, seed=0):
        assert np.all(np.isfinite(objective(theta)))


def test_residuals_from_non_training_library_raise(observations, ctx) -> None:
    plain = Library()
    specs = parameter_specs(plain, "A")
    theta = _theta(plain, specs)
    obs = stage_observations(observations, "A")
    with pytest.raises(LeakageError):
        residuals(theta, specs, obs, plain, ctx, simulator=FAKE)
    with pytest.raises(LeakageError):
        residuals(theta, specs, obs, LibraryOverlay(plain, {}), ctx, simulator=FAKE)


def test_held_out_observation_raises(training, observations, ctx) -> None:
    specs = parameter_specs(training, "C", films=[TM])
    base = next(o for o in observations if o.kind == "density" and o.condition.material_id == TM)
    held = dataclasses.replace(base, item_id=f"{TM}/char-tmax-dev-06min.csv")
    with pytest.raises(LeakageError):
        residuals(_theta(training, specs), specs, [held], training, ctx, simulator=FAKE)


def test_bad_inputs(training, observations, ctx) -> None:
    specs = parameter_specs(training, "A")
    obs = stage_observations(observations, "A")
    with pytest.raises(ValueError, match="theta must have shape"):
        residuals(np.zeros(3), specs, obs, training, ctx, simulator=FAKE)
    with pytest.raises(ValueError, match="specs must not be empty"):
        residuals(np.zeros(0), [], obs, training, ctx, simulator=FAKE)
    with pytest.raises(TypeError):
        residuals(_theta(training, specs), specs, obs, training, "ctx", simulator=FAKE)

    def short(observations, ctx):
        return []

    with pytest.raises(ValueError, match="returned 0 arrays"):
        residuals(_theta(training, specs), specs, obs, training, ctx, simulator=short)


def test_one_strip_per_condition(training, observations, ctx) -> None:
    calls = []

    def counting(condition, ctx, *, log_h=None):
        calls.append(condition)
        return fake_strip(condition, ctx, log_h=log_h)

    sim = dataclasses.replace(FAKE, strip=counting)
    obs = [o for o in stage_observations(observations, "C", films=[TX]) if o.kind == "density"]
    specs = parameter_specs(training, "C", films=[TX])
    residuals(_theta(training, specs), specs, obs, training, ctx, simulator=sim)
    # Tri-X D-76: 35 mm and 120 at 6/8/10/12 min are two conditions (spec 6.1).
    assert len(obs) == 8
    assert len(calls) == 2
    assert all(c.times_s == (360.0, 480.0, 600.0, 720.0) for c in calls)


def _second_difference(objective, theta, step):
    """f(t + s) - 2 f(t) + f(t - s) for f = sum r^2, without cancelling the large f(t).

    Algebraically equal to the plain form: sum (r+ - r0)^2 + (r- - r0)^2 + 2 r0 (r+ - 2 r0 + r-).
    The plain form loses ``eps * f(t) / |s|^2`` (about 3 for chi2 = 1e4 at |s| = 1e-6) to
    rounding, which says nothing about the forward model.
    """
    r0, rp, rm = objective(theta), objective(theta + step), objective(theta - step)
    dp, dm = rp - r0, rm - r0
    return float(np.sum(dp * dp) + np.sum(dm * dm) + 2.0 * np.sum(r0 * (dp + dm)))


# ---- Jacobian -------------------------------------------------------------------------------


def test_sparse_jacobian_matches_dense(training, observations, ctx) -> None:
    specs = parameter_specs(training, "A") + parameter_specs(training, "C", films=[TX])
    obs = stage_observations(observations, "A") + stage_observations(observations, "C")
    objective = Objective(specs, obs, training, ctx, simulator=FAKE)
    theta = _theta(training, specs)
    sparse = objective.jacobian(theta)
    dense = objective.jacobian(theta, sparse=False)
    np.testing.assert_array_equal(sparse, dense)
    assert np.any(sparse != 0.0)
    # T-Max rows do not move with Tri-X film parameters.
    tm_rows = [
        r
        for r, k in enumerate(objective.row_observation)
        if k >= 0
        and objective.observations[k].condition is not None
        and objective.observations[k].condition.material_id == TM
    ]
    tx_cols = [j for j, s in enumerate(specs) if s.name.startswith(TX_E)]
    assert tm_rows and tx_cols
    assert np.all(sparse[np.ix_(tm_rows, tx_cols)] == 0.0)


def test_agent_constants_reach_only_baths_with_that_agent(training, observations, ctx) -> None:
    """Spec D1 7.4 sparsity: ``agents.<class>.*`` reaches the developers that contain an agent
    of that class (and their pH anchors); every other kinetics constant reaches all."""
    classes = {
        "d-76": {"metol", "hydroquinone"},
        "d-76-published": {"metol", "hydroquinone"},  # a pH anchor only
        "t-max-dev": {"hydroquinone", "pyrazolidone"},
        "xtol": {"pyrazolidone", "ascorbate"},
        "hc-110-pre2019": {"hydroquinone", "pyrazolidone"},
    }
    found = _agent_classes(training)
    assert found("no-such-bath") is None  # unknown: treated as reached
    specs = parameter_specs(training, "D")
    obs = stage_observations(observations, "D")
    objective = Objective(specs, obs, training, ctx, simulator=FAKE)

    def bath_of(o):
        if o.condition is not None:
            return o.condition.developer
        return o.item_id.removeprefix("bath:").partition("#")[0]

    assert {bath: set(found(bath)) for bath in {bath_of(o) for o in obs}} == classes
    seen = set()
    for spec, depends in zip(objective.specs, objective._depends, strict=True):
        _, _, field = spec.name.partition(":")
        if not spec.name.startswith("chemistry/kinetics:"):
            continue
        if field.startswith("agents."):
            agent = field.split(".")[1]
            seen.add(agent)
            expected = [agent in classes[bath_of(o)] for o in obs]
            assert depends.tolist() == expected, spec.name
            assert any(expected) and not all(expected), spec.name
        else:
            assert depends.all(), spec.name
    assert seen == {"metol", "hydroquinone", "pyrazolidone", "ascorbate"}
    # The sparse Jacobian equals the dense one for the stand-in, which follows the same rule
    # (one contrast-index curve per developer and the four k_et keep this cheap).
    first: dict[str, Observation] = {}
    for o in obs:
        if o.kind == "ci":
            first.setdefault(o.condition.developer, o)
    assert len(first) == 4
    k_et = [s for s in specs if s.name.endswith(".k_et")]
    assert len(k_et) == 4
    small = Objective(k_et, list(first.values()), training, ctx, simulator=FAKE)
    theta = _theta(training, k_et)
    sparse = small.jacobian(theta)
    np.testing.assert_array_equal(sparse, small.jacobian(theta, sparse=False))
    assert np.count_nonzero(np.any(sparse != 0.0, axis=0)) == 4  # every k_et moves something


def test_jacobian_matches_central_difference(training, observations, ctx) -> None:
    specs = [s for s in parameter_specs(training, "C", films=[TX]) if "covering_power" in s.name]
    obs = [o for o in stage_observations(observations, "C", films=[TX]) if o.kind == "density"]
    objective = Objective(specs, obs, training, ctx, include_prior=False, simulator=FAKE)
    theta = _theta(training, specs)
    jac = objective.jacobian(theta)
    h = 1e-6
    central = (objective(theta + h) - objective(theta - h)) / (2 * h)
    np.testing.assert_allclose(jac[:, 0], central, rtol=2e-3, atol=1e-6)


def test_jacobian_steps_down_at_upper_bound(training, observations, ctx) -> None:
    specs = [s for s in parameter_specs(training, "C", films=[TX]) if s.name.endswith("/s_abs")]
    obs = stage_observations(observations, "C", films=[TX])[:1]
    objective = Objective(specs, obs, training, ctx, simulator=FAKE)
    jac = objective.jacobian(np.array([1.0]))  # s_abs at its upper bound 1
    assert np.all(np.isfinite(jac))


def test_jacobian_with_two_workers_matches_serial(training, observations, ctx) -> None:
    specs = parameter_specs(training, "A")[:3]
    obs = stage_observations(observations, "A")
    serial = Objective(specs, obs, training, ctx, simulator=FAKE)
    pooled = Objective(specs, obs, training, ctx, simulator=FAKE, workers=2)
    theta = _theta(training, specs)
    np.testing.assert_array_equal(serial.jacobian(theta), pooled.jacobian(theta))


def test_forward_model_smooth_stand_in(training, observations, ctx) -> None:
    """The spec 7.4 smoothness check on the analytic stand-in (fast unit test)."""
    specs = parameter_specs(training, "C", films=[TX])
    obs = stage_observations(observations, "C", films=[TX])
    objective = Objective(specs, obs, training, ctx, simulator=FAKE)
    theta = _theta(training, specs)
    direction = np.random.default_rng(0).standard_normal(len(specs))
    direction /= np.linalg.norm(direction)

    curvature = np.array(
        [_second_difference(objective, theta, h * direction) / h**2 for h in (1e-6, 3e-6, 1e-5)]
    )
    assert np.all(np.isfinite(curvature)) and abs(curvature[0]) > 0
    assert np.max(np.abs(curvature / curvature[0] - 1.0)) < 0.10


def test_objective_reads_parameters_through_ctx(training, observations, ctx) -> None:
    specs = [s for s in parameter_specs(training, "C", films=[TX]) if "efficiency" in s.name]
    obs = [o for o in stage_observations(observations, "C", films=[TX]) if o.kind == "density"]
    objective = Objective(specs, obs, training, ctx, include_prior=False, simulator=FAKE)
    theta = _theta(training, specs)
    assert np.any(objective(theta) != objective(theta + 0.1))
    assert isinstance(objective.evaluate(theta), ResidualDetail)


# ---- the real chain (slow) ------------------------------------------------------------------


@pytest.mark.slow
def test_forward_model_smooth(training, observations, ctx) -> None:
    """Spec 7.4 on the real sensitometer: second difference / step^2 of the objective agrees
    within 10 % at steps 1e-6, 3e-6, 1e-5 along covering power (one Tri-X D-76 strip).

    The reference is the chain's own strip at the file values plus sigma noise (seed 0), so
    |r| ~ 1 and rounding of r itself does not swamp a 1e-6 second difference.
    """
    obs = [
        o
        for o in stage_observations(observations, "C", films=[TX])
        if o.kind == "density" and o.item_id.endswith("char-35mm-d76-08min.csv")
    ]
    specs = [s for s in parameter_specs(training, "C", films=[TX]) if "covering_power" in s.name]
    theta = _theta(training, specs)
    sims = Objective(specs, obs, training, ctx, include_prior=False).evaluate(theta).simulated
    rng = np.random.default_rng(0)
    data = [
        dataclasses.replace(o, y=s + o.sigma * rng.standard_normal(o.y.size))
        for o, s in zip(obs, sims, strict=True)
    ]
    objective = Objective(specs, data, training, ctx, include_prior=False)
    detail = objective.evaluate(theta)
    assert np.all(np.isfinite(detail.values)) and detail.n_penalised == 0
    assert np.max(np.abs(detail.data)) < 5.0

    curvature = np.array(
        [_second_difference(objective, theta, np.array([h])) / h**2 for h in (1e-6, 3e-6, 1e-5)]
    )
    assert np.all(np.isfinite(curvature)) and abs(curvature[0]) > 0
    assert np.max(np.abs(curvature / curvature[0] - 1.0)) < 0.10
