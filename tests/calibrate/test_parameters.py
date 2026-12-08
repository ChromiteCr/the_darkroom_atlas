"""Calibration parameter table, transforms and library overlay (spec D1 7.1, 7.3, 7.5, 5.1)."""

import hashlib
import math
import shutil
from pathlib import Path

import numpy as np
import pytest
import yaml

from darkroom_atlas.calibrate.parameters import (
    LibraryOverlay,
    ParameterError,
    ParameterSpec,
    current_values,
    from_theta,
    parameter_specs,
    parameter_value,
    theta_bounds,
    to_theta,
)
from darkroom_atlas.data import DataError, Library
from darkroom_atlas.data.models import iter_quantities
from darkroom_atlas.data.provenance import Quantity, Source

TX = "films/kodak/tri-x-400:emulsion"
TM = "films/kodak/t-max-100:emulsion"
KIN = "chemistry/kinetics"

STAGE_A = [
    f"{KIN}:activity.delta_eps.sulfite",
    f"{KIN}:activity.delta_eps.borate",
    f"{KIN}:activity.delta_eps.organic",
    f"{KIN}:activity.delta_eps.amine",
    "developers/d-76:components.boric-oxide.amount",
    "developers/t-max-dev:components.sulfur-dioxide.amount",
    "developers/hc-110-pre2019:components.potassium-hydroxide.amount",
    "calibration:delta_cc",
]


def _spectral(prefix: str) -> list[str]:
    return [
        f"{prefix}.optics.intrinsic_absorption.alpha0",
        f"{prefix}.optics.intrinsic_absorption.edge_energy",
        f"{prefix}.optics.intrinsic_absorption.urbach_energy",
        f"{prefix}.optics.dye_bands[0].amplitude",
        f"{prefix}.optics.dye_bands[0].peak_wavenumber",
        f"{prefix}.optics.dye_bands[0].width",
        f"{prefix}.optics.dye_bands[1].amplitude",
        f"{prefix}.optics.dye_bands[1].peak_wavenumber",
        f"{prefix}.optics.dye_bands[1].width",
    ]


STAGE_B = _spectral(TX) + _spectral(TM)

STAGE_C_TRI_X = [
    f"{TX}.grain.mean_diameter",
    f"{TX}.grain.sigma_log",
    f"{TX}.latent.efficiency",
    f"{TX}.latent.efficiency_sigma",
    f"{TX}.development.covering_power",
    f"{TX}.grain.silver_coverage",
    f"{TX}.development.fog_hazard_ratio",
    f"{TX}.optics.scattering_550",
    "calibration:kodak/tri-x-400/s_abs",
    f"{TX}.optics.psf_weight",
    f"{TX}.optics.psf_length",
    f"{TX}.latent.tau0_median",
    f"{TX}.latent.tau0_sigma_ln",
    f"{TX}.latent.ionic_time",
    "films/kodak/tri-x-400:base.clear_density",
    "films/kodak/tri-x-400:base.formats.135.grey_density",
]
STAGE_C_T_MAX = [
    "calibration:kodak/t-max-100/aspect_ratio",
    f"{TM}.grain.sigma_log",
    f"{TM}.latent.efficiency",
    f"{TM}.latent.efficiency_sigma",
    f"{TM}.development.covering_power",
    f"{TM}.grain.silver_coverage",
    f"{TM}.development.fog_hazard_ratio",
    f"{TM}.optics.scattering_550",
    "calibration:kodak/t-max-100/s_abs",
    f"{TM}.optics.psf_weight",
    f"{TM}.optics.psf_length",
    f"{TM}.latent.tau0_median",
    f"{TM}.latent.tau0_sigma_ln",
    f"{TM}.latent.ionic_time",
    f"{TM}.grain.thickness",
    "films/kodak/t-max-100:base.clear_density",
]
STAGE_C = STAGE_C_TRI_X + STAGE_C_T_MAX

STAGE_D = [
    f"{KIN}:agents.metol.k_et",
    f"{KIN}:agents.metol.K_ads",
    f"{KIN}:agents.metol.lambda0",
    f"{KIN}:agents.metol.k_des",
    f"{KIN}:agents.metol.activation_energy",
    f"{KIN}:agents.hydroquinone.k_et",
    f"{KIN}:agents.hydroquinone.K_ads",
    f"{KIN}:agents.hydroquinone.lambda0",
    f"{KIN}:agents.hydroquinone.k_reg",
    f"{KIN}:agents.hydroquinone.activation_energy",
    f"{KIN}:agents.pyrazolidone.k_et",
    f"{KIN}:agents.pyrazolidone.K_ads",
    f"{KIN}:agents.pyrazolidone.lambda0",
    f"{KIN}:agents.pyrazolidone.k_des",
    f"{KIN}:agents.pyrazolidone.pka",
    f"{KIN}:agents.ascorbate.k_et",
    f"{KIN}:agents.ascorbate.K_ads",
    f"{KIN}:agents.ascorbate.lambda0",
    f"{KIN}:agents.ascorbate.k_reg",
    f"{KIN}:halides.K_Br",
    f"{KIN}:barriers.u_gel",
    f"{KIN}:barriers.u_halide",
    f"{KIN}:latent.u_li",
    f"{KIN}:latent.size_exponent",
    f"{KIN}:solvent.latent_attrition",
    f"{KIN}:solvent.k_diss",
    f"{KIN}:solvent.c_sat_ref",
    f"{KIN}:solvent.sulfite_exponent",
    f"{KIN}:solvent.k_pd",
    f"{KIN}:transport.delta_max",
    f"{KIN}:transport.delta_agit",
    "developers/t-max-dev:components.hydroquinone.amount",
    "developers/t-max-dev:components.dimezone-s.amount",
    "developers/t-max-dev:components.sodium-bromide.amount",
    "developers/hc-110-pre2019:components.hydroquinone.amount",
    "developers/hc-110-pre2019:components.methylphenidone.amount",
    "developers/hc-110-pre2019:components.potassium-bromide.amount",
]


@pytest.fixture(scope="module")
def lib() -> Library:
    return Library()


def _by_name(specs: list[ParameterSpec]) -> dict[str, ParameterSpec]:
    return {s.name: s for s in specs}


def _data_hashes(root: Path) -> dict[str, str]:
    return {
        p.relative_to(root).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(root.rglob("*"))
        if p.is_file()
    }


def _copy_library(tmp_path: Path) -> Path:
    src = Library().root
    root = tmp_path / "data"
    for part in ("films", "chemistry", "developers"):
        shutil.copytree(src / part, root / part)
    return root


def _replace_in(path: Path, old: str, new: str) -> None:
    text = path.read_text(encoding="utf-8")
    assert text.count(old) == 1, old
    path.write_text(text.replace(old, new), encoding="utf-8")


def _drop_key(path: Path, keys: list[str | int], key: str) -> None:
    """Remove ``key`` from the mapping at ``keys`` of the YAML file ``path``."""
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    node = data
    for step in keys:
        node = node[step]
    del node[key]
    path.write_text(yaml.safe_dump(data, sort_keys=False), encoding="utf-8")


def _written(quantity: Quantity) -> bool:
    """Whether a calibration has written ``quantity`` back (spec D1 7.8, 7.3 stage F): it is
    fitted, or its note names the calibration that fixed or scaled it. The values pinned below
    are those of the data files before any calibration."""
    note = quantity.note or ""
    return (
        quantity.source is Source.FITTED or " in calibration " in note or " by calibration " in note
    )


def _shifted_theta(lib: Library, specs: list[ParameterSpec], step: float) -> np.ndarray:
    """``theta`` of the current values moved by ``step`` and kept inside the box: a value that
    a calibration wrote back may lie on its bound."""
    lo, hi = theta_bounds(specs)
    return np.clip(to_theta(specs, current_values(lib, specs)) + step, lo, hi)


# ---- stage lists (spec D1 7.1, 7.3) --------------------------------------------------------


@pytest.mark.parametrize(
    ("stage", "expected"),
    [
        ("A", STAGE_A),
        ("B", STAGE_B),
        ("C", STAGE_C),
        ("D", STAGE_D),
        ("E", STAGE_C + STAGE_D),
    ],
)
def test_stage_parameter_list(lib: Library, stage: str, expected: list[str]) -> None:
    specs = parameter_specs(lib, stage)
    assert [s.name for s in specs] == expected
    expected_stage = {"A": "A", "B": "B", "C": "C", "D": "D"}
    for spec in specs:
        if stage != "E":
            assert spec.stage == expected_stage[stage]


def test_stage_counts_match_spec(lib: Library) -> None:
    # Spec D1 7.1: A 4 + 4; B 9 per film (two dye bands); C Tri-X 13, T-Max 14; D 19 + 11 + 6.
    # Added to the spec's rows: in C the efficiency spread and the base densities that carry a
    # prior (the clear film; for Tri-X also the 135 grey dye), in D the size exponent.
    assert len(STAGE_A) == 8
    assert len(STAGE_B) == 18
    assert (len(STAGE_C_TRI_X), len(STAGE_C_T_MAX)) == (13 + 1 + 2, 14 + 1 + 1)
    assert len(STAGE_D) == 36 + 1
    films = parameter_specs(lib, "C", films=["kodak/tri-x-400"])
    assert [s.name for s in films] == STAGE_C_TRI_X


def test_stage_record_names_are_accepted(lib: Library) -> None:
    for short, long in [("A", "A_activity"), ("B", "B_spectral"), ("C", "C_film")]:
        assert parameter_specs(lib, long) == parameter_specs(lib, short)
    assert parameter_specs(lib, "D_chemistry") == parameter_specs(lib, "D")
    assert parameter_specs(lib, "E_polish") == parameter_specs(lib, "E")


@pytest.mark.parametrize("stage", ["F", "G", "a", "", None, "C_chemistry"])
def test_unknown_stage_raises(lib: Library, stage: object) -> None:
    with pytest.raises(ValueError, match="unknown stage"):
        parameter_specs(lib, stage)  # type: ignore[arg-type]


def test_blocks(lib: Library) -> None:
    a = _by_name(parameter_specs(lib, "A"))
    assert {s.block for s in a.values()} == {"A"}
    assert {s.block for s in parameter_specs(lib, "B")} == {"B"}
    assert {s.block for s in parameter_specs(lib, "C")} == {"F"}
    assert {s.block for s in parameter_specs(lib, "D")} == {"C"}


# ---- spec fields read from the data files ------------------------------------------------


def test_spec_fields_from_data(lib: Library) -> None:
    specs = _by_name(parameter_specs(lib, "A") + parameter_specs(lib, "C"))
    specs.update(_by_name(parameter_specs(lib, "D")))

    # Unit, transform, prior shape and box are the spec's. The prior centre is the transformed
    # file value and a normal prior's width the file's `uncertainty`; the numbers of the spec
    # are pinned while the file holds its pre-calibration value.
    tau0 = specs[f"{TX}.latent.tau0_median"]
    tau0_q = lib.material("kodak/tri-x-400").layers[1].latent.tau0_median
    assert (tau0.unit, tau0.transform, tau0.prior) == ("s", "log10", "lognormal")
    assert (tau0.lower, tau0.upper) == (0.01, 2.0)
    assert tau0.prior_mu == pytest.approx(math.log10(tau0_q.value), rel=1e-15)
    if not _written(tau0_q):
        assert tau0_q.value == 0.22
    assert tau0.prior_tau == math.inf
    assert (tau0.block, tau0.stage) == ("F", "C")

    eps = specs[f"{KIN}:activity.delta_eps.sulfite"]
    eps_q = lib.kinetics().activity.delta_eps["sulfite"]
    assert (eps.transform, eps.prior) == ("linear", "normal")
    # The prior survives a write-back (prior_mean, prior_sd), whatever the fitted value is.
    assert (eps.prior_mu, eps.prior_tau) == (0.0, 0.15)
    if not _written(eps_q):
        assert (eps_q.value, eps_q.uncertainty, eps_q.prior_mean) == (0.0, 0.15, None)
    else:
        assert (eps_q.prior_mean, eps_q.prior_sd) == (0.0, 0.15)
    assert (eps.lower, eps.upper) == (-0.45, 0.45)

    # Spec D1 2.4.11 gives the metol activation energy a normal prior and no box.
    ea = specs[f"{KIN}:agents.metol.activation_energy"]
    ea_q = lib.kinetics().agents["metol"].activation_energy
    assert ea.prior == "normal"
    assert (ea.prior_mu, ea.prior_tau) == (61.8, 10.0)
    if _written(ea_q):
        assert (ea_q.prior_mean, ea_q.prior_sd) == (61.8, 10.0)
    assert (ea.lower, ea.upper) == (-math.inf, math.inf)

    efficiency = specs[f"{TX}.latent.efficiency"]
    assert efficiency.transform == "logit"
    assert specs[f"{TX}.optics.psf_weight"].transform == "logit"
    assert specs[f"{KIN}:solvent.sulfite_exponent"].transform == "linear"
    assert specs[f"{TM}.grain.thickness"].transform == "linear"

    # Bath nuisances: uniform inside the SDS bounds (spec D1 5.5).
    boric = specs["developers/d-76:components.boric-oxide.amount"]
    assert (boric.unit, boric.prior, boric.lower, boric.upper) == ("g/L", "uniform", 0.0, 3.8)

    cc = specs["calibration:delta_cc"]
    assert (cc.transform, cc.lower, cc.upper, cc.prior, cc.prior_mu) == (
        "linear",
        -0.5,
        0.5,
        "uniform",
        0.0,
    )
    s_abs = specs["calibration:kodak/tri-x-400/s_abs"]
    assert (s_abs.transform, s_abs.lower, s_abs.upper, s_abs.prior_mu) == ("linear", -1, 1, 0)
    ar = specs["calibration:kodak/t-max-100/aspect_ratio"]
    assert (ar.transform, ar.lower, ar.upper, ar.block, ar.stage) == ("log10", 8, 19, "F", "C")
    grain = lib.material("kodak/t-max-100").layers[1].grain
    ratio = grain.mean_diameter.value / grain.thickness.value
    assert ar.prior_mu == pytest.approx(math.log10(ratio), rel=1e-15)
    assert 8.0 <= ratio <= 19.0
    if not (_written(grain.mean_diameter) or _written(grain.thickness)):
        assert ratio == pytest.approx(math.sqrt(8 * 19), rel=1e-12)


def test_every_lognormal_prior_is_log10(lib: Library) -> None:
    for spec in parameter_specs(lib, "A") + parameter_specs(lib, "B") + parameter_specs(lib, "E"):
        if spec.prior == "lognormal":
            assert spec.transform == "log10", spec.name


def test_missing_prior_raises_naming_file_and_field(tmp_path: Path) -> None:
    root = _copy_library(tmp_path)
    film = root / "films" / "kodak" / "tri-x-400.yaml"
    _drop_key(film, ["layers", 1, "latent", "tau0_median"], "prior")
    library = Library(root)
    with pytest.raises(DataError, match=r"tri-x-400\.yaml: emulsion\.latent\.tau0_median.*prior"):
        parameter_specs(library, "C")
    assert len(parameter_specs(library, "B")) == 18  # other stages are unaffected


def test_missing_bounds_raises_naming_file_and_field(tmp_path: Path) -> None:
    root = _copy_library(tmp_path)
    kinetics = root / "chemistry" / "kinetics.yaml"
    _drop_key(kinetics, ["solvent", "k_diss"], "bounds")
    with pytest.raises(DataError, match=r"kinetics\.yaml: solvent\.k_diss.*bounds"):
        parameter_specs(Library(root), "D")


def test_missing_nuisance_listing_raises(tmp_path: Path) -> None:
    root = _copy_library(tmp_path)
    _replace_in(root / "developers" / "d-76.yaml", "nuisance: [boric-oxide]\n", "")
    with pytest.raises(DataError, match=r"d-76\.yaml: nuisance: 'boric-oxide'"):
        parameter_specs(Library(root), "A")


# ---- transforms ------------------------------------------------------------------------


def _sample_values(specs: list[ParameterSpec], rng: np.random.Generator) -> dict[str, float]:
    values = {}
    for spec in specs:
        lo, hi = spec.lower, spec.upper
        if not math.isfinite(lo) or not math.isfinite(hi):
            lo, hi = spec.prior_mu - 3 * spec.prior_tau, spec.prior_mu + 3 * spec.prior_tau
        if spec.transform != "linear":
            lo = max(lo, 1e-6)
        if spec.transform == "logit":
            hi = min(hi, 1 - 1e-6)
        if spec.transform == "log10":
            values[spec.name] = 10 ** rng.uniform(math.log10(lo), math.log10(hi))
        else:
            values[spec.name] = rng.uniform(lo, hi)
    return values


def test_parameter_transform_round_trip(lib: Library) -> None:
    specs = parameter_specs(lib, "A") + parameter_specs(lib, "B") + parameter_specs(lib, "E")
    rng = np.random.default_rng(0)
    cases = [current_values(lib, specs)] + [_sample_values(specs, rng) for _ in range(50)]
    for values in cases:
        back = from_theta(specs, to_theta(specs, values))
        assert list(back) == [s.name for s in specs]
        for name, v in values.items():
            assert abs(back[name] - v) <= 1e-14 * abs(v), (name, v, back[name])


def test_transform_values() -> None:
    def spec(transform: str, lo: float, hi: float) -> ParameterSpec:
        return ParameterSpec("x", "1", transform, lo, hi, "uniform", 0.0, math.inf, "F", "C")

    assert to_theta([spec("log10", 1e-3, 1e3)], {"x": 100.0})[0] == pytest.approx(2.0, abs=1e-15)
    assert to_theta([spec("logit", 0.0, 1.0)], {"x": 0.5})[0] == 0.0
    assert to_theta([spec("logit", 0.0, 1.0)], {"x": 0.75})[0] == pytest.approx(math.log(3))
    assert to_theta([spec("linear", -1.0, 1.0)], {"x": -0.25})[0] == -0.25
    small = from_theta([spec("logit", 0.0, 1.0)], np.array([-700.0]))["x"]
    assert small == pytest.approx(math.exp(-700.0), rel=1e-12)


def test_logit_ends_round_trip() -> None:
    """A fit that ends on the end of a logit box can be read back as a start."""
    spec = ParameterSpec("x", "1", "logit", 0.0, 1.0, "uniform", 0.0, math.inf, "F", "C")
    lo, hi = theta_bounds([spec])
    assert math.isfinite(lo[0]) and math.isfinite(hi[0])
    assert lo[0] == pytest.approx(-hi[0], rel=1e-6)
    assert 0.0 < from_theta([spec], lo)["x"] < from_theta([spec], hi)["x"] < 1.0
    for end, bound in ((0.0, lo[0]), (1.0, hi[0])):
        theta = to_theta([spec], {"x": end})
        assert theta[0] == bound
        back = from_theta([spec], theta)["x"]
        assert abs(back - end) <= 2e-9
        assert to_theta([spec], {"x": back})[0] == pytest.approx(bound, rel=1e-6)


def test_theta_bounds_round_trip(lib: Library) -> None:
    specs = parameter_specs(lib, "C")
    lo, hi = theta_bounds(specs)
    for spec, a, b in zip(specs, lo, hi, strict=True):
        assert a <= b
        at_end = spec.transform == "logit"
        for t, bound in ((a, spec.lower), (b, spec.upper)):
            assert math.isfinite(t), spec.name
            value = from_theta([spec], np.array([t]))[spec.name]
            assert spec.lower <= value <= spec.upper
            if at_end and bound in (0.0, 1.0):
                assert abs(value - bound) <= 2e-9
            else:
                assert value == pytest.approx(bound, rel=1e-14, abs=1e-300)


def test_to_theta_rejects_bad_values(lib: Library) -> None:
    specs = parameter_specs(lib, "A")
    values = current_values(lib, specs)
    missing = dict(values)
    missing.pop("calibration:delta_cc")
    with pytest.raises(ParameterError, match="missing"):
        to_theta(specs, missing)
    with pytest.raises(ParameterError, match="unknown"):
        to_theta(specs, {**values, "calibration:nope": 0.0})
    with pytest.raises(ParameterError, match="outside"):
        to_theta(specs, {**values, "calibration:delta_cc": 0.6})
    with pytest.raises(ParameterError, match="finite"):
        to_theta(specs, {**values, "calibration:delta_cc": math.nan})
    zero = ParameterSpec("x", "1", "log10", 0.0, 1.0, "uniform", 0.0, math.inf, "F", "C")
    with pytest.raises(ParameterError, match="not finite"):
        to_theta([zero], {"x": 0.0})


def test_from_theta_rejects_bad_theta(lib: Library) -> None:
    specs = parameter_specs(lib, "A")
    with pytest.raises(ParameterError, match="shape"):
        from_theta(specs, np.zeros(len(specs) + 1))
    with pytest.raises(ParameterError, match="finite"):
        from_theta(specs, np.full(len(specs), np.inf))


# ---- overlay -----------------------------------------------------------------------------


def _quantities(model: object) -> dict[str, object]:
    return {path: q.value for path, q in iter_quantities(model)}


def test_override_changes_exactly_the_target(lib: Library) -> None:
    before = _data_hashes(lib.root)
    name = f"{TX}.latent.tau0_median"
    file_value = lib.material("kodak/tri-x-400").layers[1].latent.tau0_median.value
    new = 0.5 if file_value != 0.5 else 0.6
    overlay = LibraryOverlay(lib, {name: new})
    base_q = _quantities(lib.material("kodak/tri-x-400"))
    over_q = _quantities(overlay.material("kodak/tri-x-400"))
    changed = {p for p in base_q if base_q[p] != over_q[p]}
    assert changed == {"layers[1].latent.tau0_median"}
    assert over_q["layers[1].latent.tau0_median"] == new
    assert parameter_value(overlay, name) == new
    assert parameter_value(lib, name) == file_value
    # Other files are the base's.
    assert overlay.material("kodak/t-max-100") == lib.material("kodak/t-max-100")
    assert overlay.kinetics() == lib.kinetics()
    assert overlay.bath("d-76") == lib.bath("d-76")
    # The rest of the quantity (bounds, prior, source, note) is unchanged.
    q = overlay.material("kodak/tri-x-400").layers[1].latent.tau0_median
    q0 = lib.material("kodak/tri-x-400").layers[1].latent.tau0_median
    assert q.model_dump(exclude={"value"}) == q0.model_dump(exclude={"value"})
    assert _data_hashes(lib.root) == before


def test_override_kinetics_and_bath(lib: Library) -> None:
    before = _data_hashes(lib.root)
    overrides = {
        f"{KIN}:agents.metol.k_et": 0.2,
        f"{KIN}:activity.delta_eps.borate": -0.1,
        f"{KIN}:agents.metol.activation_energy": 70.0,
        "developers/t-max-dev:components.dimezone-s.amount": 5.0,
    }
    overlay = LibraryOverlay(lib, overrides)
    kin, kin0 = overlay.kinetics(), lib.kinetics()
    changed = {p for p, v in _quantities(kin0).items() if _quantities(kin)[p] != v}
    assert changed == {
        "agents.metol.k_et",
        "activity.delta_eps.borate",
        "agents.metol.activation_energy",
    }
    for name, value in overrides.items():
        assert parameter_value(overlay, name) == value
    bath, bath0 = overlay.bath("t-max-dev"), lib.bath("t-max-dev")
    changed = {p for p, v in _quantities(bath0).items() if _quantities(bath)[p] != v}
    assert changed == {"components[4].amount"}
    assert bath.components[4].species == "dimezone-s"
    assert lib.kinetics() == kin0  # the base library still gives the file's values
    assert _data_hashes(lib.root) == before


def test_overlay_from_theta(lib: Library) -> None:
    specs = parameter_specs(lib, "E")
    values = current_values(lib, specs)
    theta = _shifted_theta(lib, specs, 0.01)
    overlay = LibraryOverlay(lib, from_theta(specs, theta))
    assert current_values(overlay, specs) == pytest.approx(from_theta(specs, theta), rel=1e-15)
    assert current_values(lib, specs) == values


def test_aspect_ratio_sets_mean_diameter(lib: Library) -> None:
    ar = "calibration:kodak/t-max-100/aspect_ratio"
    t_g = f"{TM}.grain.thickness"
    base = lib.material("kodak/t-max-100").layers[1].grain
    overlay = LibraryOverlay(lib, {ar: 18.0, t_g: 0.15})
    grain = overlay.material("kodak/t-max-100").layers[1].grain
    assert grain.thickness.value == 0.15
    assert grain.mean_diameter.value == pytest.approx(18.0 * 0.15, rel=1e-15)
    # 2.7 um lies outside the [0.6, 1.5] penalty box, which is not a hard bound (spec D1 7.1):
    # the overlay sets the value and leaves the file's bounds as they are.
    assert grain.mean_diameter.bounds == base.mean_diameter.bounds
    assert parameter_value(overlay, ar) == 18.0
    # Base thickness when only AR is given.
    grain = LibraryOverlay(lib, {ar: 10.0}).material("kodak/t-max-100").layers[1].grain
    assert grain.mean_diameter.value == pytest.approx(10.0 * base.thickness.value, rel=1e-15)
    # Without an overlay the aspect ratio is that of the file's diameter and thickness.
    ratio = base.mean_diameter.value / base.thickness.value
    assert parameter_value(lib, ar) == pytest.approx(ratio, rel=1e-15)
    if not (_written(base.mean_diameter) or _written(base.thickness)):
        assert base.mean_diameter.bounds == (0.6, 1.5)
        assert (base.mean_diameter.value, base.thickness.value) == (1.4794593607125541, 0.12)
        assert ratio == pytest.approx(math.sqrt(152), rel=1e-12)


def test_aspect_ratio_conflicts_with_mean_diameter(lib: Library) -> None:
    with pytest.raises(ParameterError, match="both set"):
        LibraryOverlay(
            lib,
            {"calibration:kodak/t-max-100/aspect_ratio": 10.0, f"{TM}.grain.mean_diameter": 1.0},
        )


def test_s_abs_scales_absorption(lib: Library) -> None:
    alpha0 = f"{TX}.optics.intrinsic_absorption.alpha0"
    overlay = LibraryOverlay(lib, {"calibration:kodak/tri-x-400/s_abs": 0.3, alpha0: 2.0})
    optics = overlay.material("kodak/tri-x-400").layers[1].optics
    optics0 = lib.material("kodak/tri-x-400").layers[1].optics
    factor = 10.0**0.3
    assert optics.intrinsic_absorption.alpha0.value == pytest.approx(2.0 * factor, rel=1e-15)
    for band, band0 in zip(optics.dye_bands, optics0.dye_bands, strict=True):
        assert band.amplitude.value == pytest.approx(band0.amplitude.value * factor, rel=1e-15)
        assert band.peak_wavenumber == band0.peak_wavenumber
        assert band.width == band0.width
    assert optics.scattering_550 == optics0.scattering_550
    assert overlay.material("kodak/t-max-100") == lib.material("kodak/t-max-100")
    assert parameter_value(lib, "calibration:kodak/tri-x-400/s_abs") == 0.0


def test_calibration_values(lib: Library) -> None:
    overlay = LibraryOverlay(lib, {"calibration:delta_cc": -0.2})
    assert dict(overlay.calibration_values) == {"calibration:delta_cc": -0.2}
    assert parameter_value(overlay, "calibration:delta_cc") == -0.2
    assert parameter_value(lib, "calibration:delta_cc") == 0.0
    nested = LibraryOverlay(overlay, {f"{TX}.grain.sigma_log": 0.3})
    assert parameter_value(nested, "calibration:delta_cc") == -0.2
    assert nested.material("kodak/tri-x-400").layers[1].grain.sigma_log.value == 0.3


def test_s_abs_values_read_back_unscaled(lib: Library) -> None:
    s_abs = "calibration:kodak/tri-x-400/s_abs"
    alpha0 = f"{TX}.optics.intrinsic_absorption.alpha0"
    amp = f"{TX}.optics.dye_bands[0].amplitude"
    overlay = LibraryOverlay(lib, {s_abs: 0.5})
    # The parameter's own value, not the derived alpha0 * 10**s_abs.
    assert parameter_value(overlay, alpha0) == parameter_value(lib, alpha0)
    assert parameter_value(overlay, amp) == parameter_value(lib, amp)
    assert parameter_value(overlay, s_abs) == 0.5


def test_current_values_round_trip_through_a_fresh_overlay(lib: Library) -> None:
    specs = parameter_specs(lib, "B") + parameter_specs(lib, "C")
    theta = _shifted_theta(lib, specs, 0.02)
    overlay = LibraryOverlay(lib, from_theta(specs, theta))
    again = LibraryOverlay(lib, current_values(overlay, specs))
    for film in ("kodak/tri-x-400", "kodak/t-max-100"):
        assert again.material(film) == overlay.material(film)
    assert current_values(again, specs) == current_values(overlay, specs)


def test_stacked_overlays_apply_derived_parametrisations_once(lib: Library) -> None:
    s_abs = "calibration:kodak/tri-x-400/s_abs"
    ar = "calibration:kodak/t-max-100/aspect_ratio"
    t_g = f"{TM}.grain.thickness"
    alpha0 = f"{TX}.optics.intrinsic_absorption.alpha0"
    inner = LibraryOverlay(lib, {s_abs: 0.5, ar: 12.0, alpha0: 2.0})
    outer = LibraryOverlay(inner, {s_abs: 0.5, t_g: 0.1})
    flat = LibraryOverlay(lib, {s_abs: 0.5, ar: 12.0, alpha0: 2.0, t_g: 0.1})
    for film in ("kodak/tri-x-400", "kodak/t-max-100"):
        assert outer.material(film) == flat.material(film)
    optics = outer.material("kodak/tri-x-400").layers[1].optics
    assert optics.intrinsic_absorption.alpha0.value == pytest.approx(2.0 * 10**0.5, rel=1e-15)
    assert parameter_value(outer, alpha0) == 2.0
    grain = outer.material("kodak/t-max-100").layers[1].grain
    assert grain.mean_diameter.value == pytest.approx(1.2, rel=1e-15)
    # The outer value of a calibration-only parameter wins.
    assert LibraryOverlay(inner, {s_abs: -0.2}).material("kodak/tri-x-400") == LibraryOverlay(
        lib, {s_abs: -0.2, alpha0: 2.0}
    ).material("kodak/tri-x-400")


def test_stacked_aspect_ratio_conflicts_with_mean_diameter(lib: Library) -> None:
    ar = "calibration:kodak/t-max-100/aspect_ratio"
    d = f"{TM}.grain.mean_diameter"
    with pytest.raises(ParameterError, match="both set"):
        LibraryOverlay(LibraryOverlay(lib, {ar: 10.0}), {d: 1.0})
    with pytest.raises(ParameterError, match="both set"):
        LibraryOverlay(LibraryOverlay(lib, {d: 1.0}), {ar: 10.0})


@pytest.mark.parametrize(
    "overrides",
    [
        {f"{KIN}:agents.metol.activation_energy": 75.0},
        {f"{KIN}:activity.delta_eps.sulfite": 0.1, "calibration:delta_cc": 0.2},
        {"calibration:kodak/tri-x-400/s_abs": 0.5, "calibration:kodak/t-max-100/aspect_ratio": 9.0},
        {f"{TX}.latent.tau0_median": 0.5, f"{TM}.grain.thickness": 0.1},
    ],
)
def test_parameter_specs_ignore_overlay_values(lib: Library, overrides: dict[str, float]) -> None:
    # Priors stay anchored at the data-file values (spec D1 7.1) whatever the overlay holds.
    overlay = LibraryOverlay(LibraryOverlay(lib, overrides), {f"{TX}.grain.sigma_log": 0.3})
    for stage in ("A", "B", "C", "D", "E"):
        assert parameter_specs(overlay, stage) == parameter_specs(lib, stage)


@pytest.mark.parametrize(
    "name",
    [
        "nonsense",
        "films/kodak/tri-x-400",
        "films/kodak/tri-x-400:",
        f"{TX}.latent.no_such_field",
        "films/kodak/tri-x-400:no-such-layer.latent.tau0_median",
        "films/kodak/no-such-film:emulsion.latent.tau0_median",
        "papers/kodak/tri-x-400:emulsion.latent.tau0_median",
        "chemistry/kinetics:agents.no-such-agent.k_et",
        "chemistry/kinetics:agents.metol",
        "chemistry/other:agents.metol.k_et",
        "developers/d-76:components.no-such-species.amount",
        f"{TX}.optics.dye_bands[5].amplitude",
        f"{TX}.optics.dye_bands[x].amplitude",
        f"{TX}.optics.intrinsic_absorption.alpha0.value",
        f"{KIN}:transport.water_viscosity.viscosity",
        "calibration:no_such",
        "calibration:s_abs",
        "calibration:kodak/tri-x-400/delta_cc",
        "calibration:kodak/no-such-film/s_abs",
        "calibration:kodak/tri-x-400/aspect_ratio",
    ],
)
def test_unknown_name_raises(lib: Library, name: str) -> None:
    with pytest.raises(ParameterError):
        LibraryOverlay(lib, {name: 1.0})


@pytest.mark.parametrize(
    ("name", "value"),
    [
        (f"{TX}.latent.tau0_median", 2.5),
        (f"{TX}.latent.tau0_median", 0.0),
        (f"{KIN}:activity.delta_eps.sulfite", 0.5),
        ("developers/d-76:components.boric-oxide.amount", -0.1),
        ("calibration:delta_cc", 0.51),
        ("calibration:kodak/tri-x-400/s_abs", -1.5),
        ("calibration:kodak/t-max-100/aspect_ratio", 7.9),
        (f"{TX}.latent.tau0_median", math.nan),
        (f"{TX}.latent.tau0_median", math.inf),
        (f"{TX}.latent.tau0_median", "0.5"),
        (f"{TX}.latent.tau0_median", True),
    ],
)
def test_out_of_bounds_or_bad_value_raises(lib: Library, name: str, value: object) -> None:
    with pytest.raises(ParameterError):
        LibraryOverlay(lib, {name: value})  # type: ignore[dict-item]


def test_overlay_sets_the_base_densities(lib: Library) -> None:
    """The base parameters of stage C reach the readout through Material.base_density."""
    clear = "films/kodak/tri-x-400:base.clear_density"
    grey = "films/kodak/tri-x-400:base.formats.135.grey_density"
    base = lib.material("kodak/tri-x-400")
    overlay = LibraryOverlay(lib, {clear: 0.06, grey: 0.15})
    film = overlay.material("kodak/tri-x-400")
    assert film.base_density("120") == 0.06
    assert film.base_density("135") == pytest.approx(0.21, rel=1e-15)
    assert parameter_value(overlay, clear) == 0.06 and parameter_value(overlay, grey) == 0.15
    assert lib.material("kodak/tri-x-400") == base  # the file is untouched
    layer = base.layers[2]
    if not (_written(layer.clear_density) or _written(layer.formats["135"].grey_density)):
        assert base.base_density("135") == pytest.approx(0.175, rel=1e-15)


def test_overlay_delegates_every_read_to_base(lib: Library) -> None:
    class Base(Library):
        def reference_tables(self, material_id: str) -> dict:
            return {"from": "base", "id": material_id}

        def developer_facts(self, developer: str) -> dict:
            return {"from": "base", "developer": developer}

        def reference_curve(self, relpath: str) -> tuple[str, str]:
            return ("base", relpath)

    overlay = LibraryOverlay(Base(lib.root), {f"{TX}.grain.sigma_log": 0.3})
    assert overlay.reference_tables("kodak/tri-x-400") == {"from": "base", "id": "kodak/tri-x-400"}
    assert overlay.developer_facts("d-76") == {"from": "base", "developer": "d-76"}
    assert overlay.reference_curve("x.csv") == ("base", "x.csv")
    assert overlay.root == lib.root
    assert overlay.ids("material") == lib.ids("material")
    assert overlay.species() == lib.species()


def test_overlay_needs_a_library() -> None:
    with pytest.raises(TypeError):
        LibraryOverlay("data", {})  # type: ignore[arg-type]
