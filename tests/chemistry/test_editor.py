"""D1.5c absolute edits, reaction membership and experimental replay."""

import json

import numpy as np
import pytest

from darkroom_atlas.calibrate.parameters import LibraryOverlay
from darkroom_atlas.chemistry.editor import (
    DeveloperEditor,
    DeveloperRecipe,
    IngredientEdit,
    prepare_developer,
)
from darkroom_atlas.chemistry.kinetics import surface_state
from darkroom_atlas.chemistry.solution import working_solution
from darkroom_atlas.data.library import Library
from darkroom_atlas.data.provenance import FormulaConfidence
from darkroom_atlas.validate.splits import TrainingLibrary


@pytest.fixture(scope="module")
def editor():
    return DeveloperEditor(TrainingLibrary(Library()), "d-76")


def set_amount(name, value, unit="g/L"):
    return IngredientEdit(species=name, amount=value, unit=unit)


def test_editor_uses_overlay_parameters():
    overlay = LibraryOverlay(
        TrainingLibrary(Library()),
        {
            "developers/d-76:components.metol-sulfate.amount": 2.5,
            "chemistry/kinetics:agents.metol.k_et": 1.25,
        },
    )
    result = prepare_developer(overlay, "d-76", [set_amount("hydroquinone", 0)])
    assert result.amounts["metol-sulfate"] == 2.5
    assert result.solution.total("metol") == pytest.approx(2 * 2.5 / 344.39)
    np.testing.assert_allclose(result.kinetics.k_et, [1.25])


def test_stock_and_editor_agree_without_mutation(editor):
    snapshot = editor.parent.model_dump_json()
    stock = working_solution(
        editor.parent, editor.species, editor.kfile, dilution="stock", temperature_c=20
    )
    prepared = editor.prepare()
    assert prepared.status == "experimental"
    assert prepared.bath.formula_confidence == FormulaConfidence.USER_DEFINED
    assert not prepared.bath.nuisance and not prepared.bath.ph_anchors
    assert prepared.bath.id.startswith("edited/")
    assert prepared.solution.ph == pytest.approx(stock.ph, abs=1e-12)
    np.testing.assert_allclose(prepared.solution.totals, stock.totals)
    assert prepared.solution.ph == pytest.approx(8.138540446336945, abs=1e-10)
    assert prepared.solution.ionic_strength == pytest.approx(2.3890788253354094)
    assert prepared.buffer_capacity == pytest.approx(0.06041377079297962)
    assert abs(prepared.charge_residual) < 1e-12
    assert "solubility" in prepared.warnings[0]
    editor.prepare([set_amount("boric-oxide", 0)])
    assert editor.parent.model_dump_json() == snapshot


@pytest.mark.parametrize("parent", ["d-76-published", "xtol"])
def test_ph_variants_match_editor_without_carrying_evidence(parent):
    editor = DeveloperEditor(TrainingLibrary(Library()), parent)
    snapshot = editor.parent.model_dump_json()
    standard = editor.prepare()
    variants = [a for a in editor.parent.ph_anchors if a.formula]
    assert variants
    for row in variants:
        overrides = row.formula.overrides(editor.parent.components)
        edits = [set_amount(key, value) for key, value in overrides.items()]
        result = editor.prepare(edits, temperature_c=25)
        solution = working_solution(
            editor.parent,
            editor.species,
            editor.kfile,
            dilution="stock",
            temperature_c=25,
            overrides=overrides,
        )
        assert result.solution.ph == pytest.approx(solution.ph, abs=1e-12)
        assert not result.bath.ph_anchors and result.status == "experimental"
        assert all(key not in result.amounts for key, value in overrides.items() if value == 0)
    assert editor.parent.model_dump_json() == snapshot
    assert editor.prepare().recipe == standard.recipe


@pytest.mark.parametrize(
    "amount,unit",
    [(1.19, "g/L"), (1190, "mg/L"), (0.01, "mol/L"), (10, "mmol/L"), (0.595, "g"), (595, "mg")],
)
def test_restrainer_mass_stock_and_dilution(editor, amount, unit):
    p = editor.prepare(
        [set_amount("potassium-bromide", amount, unit)], dilution="1+1", volume_l=1.0
    )
    assert p.solution.total("bromide") == pytest.approx(0.005)
    assert p.amounts["potassium-bromide"] == pytest.approx(1.19)
    assert abs(p.charge_residual) < 1e-12
    # Isolate surface adsorption by holding the active concentrations fixed.
    args = np.array([[0.02], [0.01]])

    def factor(br):
        return surface_state(
            args, np.array([br]), np.zeros(1), p.kinetics, p.solution.ionic_strength
        ).kappa_tilde[0]

    assert factor(p.solution.total("bromide")) < factor(0)


def test_regeneration_removed_and_restored(editor):
    original = editor.prepare()
    edited = editor.prepare([set_amount("hydroquinone", 0)])
    assert edited.kinetics.agent_ids == ("metol",)
    assert "hydroquinone" not in edited.solution.component_ids
    assert edited.solution.ph == pytest.approx(8.164622824211245)
    assert edited.solution.ionic_strength != original.solution.ionic_strength
    assert edited.buffer_capacity != original.buffer_capacity
    assert edited.bath.id != original.bath.id
    assert edited.status == "experimental"
    surface = surface_state(
        np.ones((1, 1)), np.zeros(1), np.zeros(1), edited.kinetics, edited.solution.ionic_strength
    )
    assert surface.regenerated[0, 0] == 0
    restored = editor.prepare([set_amount("hydroquinone", original.amounts["hydroquinone"])])
    assert restored.bath == original.bath
    assert restored.solution.ph == original.solution.ph
    assert editor.prepare([set_amount("potassium-bromide", 0)]).bath == original.bath


def test_no_added_buffer_or_sulfite(editor):
    edits = [
        set_amount(k, 0) for k in ("sodium-sulfite", "borax-pentahydrate", "boric-oxide", "dtpa")
    ]
    p = editor.prepare(edits)
    assert p.solution.total("sulfite") == 0
    assert "borate" not in p.solution.component_ids
    assert abs(p.charge_residual) < 1e-12
    # Acid/base states of the remaining developing agents still contribute.
    assert 0 < p.buffer_capacity < editor.prepare().buffer_capacity


def test_temperature_and_new_agent(editor):
    edits = [set_amount("phenidone", 0.2)]
    cold = editor.prepare(edits)
    warm = editor.prepare(edits, temperature_c=24)
    assert cold.kinetics.agent_ids == ("hydroquinone", "metol", "phenidone")
    assert warm.solution.ph != cold.solution.ph
    assert warm.solution.ionic_strength != cold.solution.ionic_strength
    assert np.all(warm.kinetics.k_et > cold.kinetics.k_et)
    assert warm.status == "experimental"


def test_catalog_and_hydrate_conversion(editor):
    info = editor.catalog["metol-sulfate"]
    assert info.species.dissolves_to == {"metol": 2}
    assert info.species.molar_mass.ref
    assert "metol" in info.rates
    base = [set_amount("borax-pentahydrate", 0)]
    p = editor.prepare(base + [set_amount("borax-decahydrate", 3.8137)])
    q = editor.prepare([set_amount("borax-pentahydrate", 2.9129)])
    assert p.solution.total("borate") == pytest.approx(q.solution.total("borate"))
    assert p.solution.ph == pytest.approx(q.solution.ph, abs=1e-12)


def test_entry_order_and_saved_replay(editor):
    edits = [set_amount("potassium-bromide", 0.2), set_amount("hydroquinone", 0)]
    direct = editor.prepare(edits)
    reordered = editor.prepare(reversed(edits))
    serialized = direct.recipe.model_dump_json()
    assert serialized == reordered.recipe.model_dump_json()
    replay = editor.replay(DeveloperRecipe.model_validate_json(serialized))
    assert replay.bath == direct.bath
    assert "hydroquinone" not in replay.amounts
    assert replay.solution.ph == direct.solution.ph
    np.testing.assert_array_equal(replay.kinetics.k_et, direct.kinetics.k_et)
    forged = json.loads(serialized)
    forged["status"] = "verified"
    with pytest.raises(ValueError, match="status"):
        DeveloperRecipe.model_validate(forged)


@pytest.mark.parametrize(
    "species,reason",
    [
        ("borax", "unknown species"),
        ("bromide", "neutral ingredient"),
        ("silver", "neutral ingredient"),
        ("sulfite", "neutral ingredient"),
        ("p-aminophenol", "regeneration"),
        ("diethylene-glycol", "no modeled"),
    ],
)
def test_unsupported_chemistry(editor, species, reason):
    with pytest.raises(ValueError, match=reason):
        editor.prepare([set_amount(species, 0.5)])


def test_no_agent_or_duplicate(editor):
    with pytest.raises(ValueError, match="no developing agent"):
        editor.prepare([set_amount("hydroquinone", 0), set_amount("metol-sulfate", 0)])
    with pytest.raises(ValueError, match="duplicate"):
        editor.prepare([set_amount("metol-sulfate", 1), set_amount("metol-sulfate", 2)])


def test_missing_rates(monkeypatch):
    lib = Library()
    rates = lib.kinetics()
    rates.agents.pop("metol")
    monkeypatch.setattr(lib, "kinetics", lambda: rates)
    with pytest.raises(ValueError, match="missing kinetic class 'metol'"):
        prepare_developer(lib, "d-76")


@pytest.mark.parametrize("value", [True, "1.5", -1, float("nan"), float("inf")])
def test_reject_invalid_amount(value):
    with pytest.raises(ValueError):
        set_amount("hydroquinone", value)


@pytest.mark.parametrize(
    "kwargs,reason",
    [
        ({"volume_l": 0}, "volume_l"),
        ({"volume_l": float("nan")}, "volume_l"),
        ({"temperature_c": 60}, "viscosity"),
        ({"dilution": "1:1"}, "ambiguous dilution"),
        ({"rolls_before": 1}, "exhausted"),
    ],
)
def test_reject_invalid_conditions(editor, kwargs, reason):
    with pytest.raises(ValueError, match=reason):
        editor.prepare(**kwargs)


@pytest.mark.parametrize("amount,dilution", [(1e6, "stock"), (2e3, "1+49")])
def test_reject_unmodeled_concentration(editor, amount, dilution):
    with pytest.raises(ValueError, match="pilot range"):
        editor.prepare([set_amount("potassium-bromide", amount)], dilution=dilution)


def test_wrong_parent(editor):
    with pytest.raises(ValueError, match="unknown developer"):
        prepare_developer(Library(), "missing-developer")
    with pytest.raises(ValueError, match="black and white developer"):
        prepare_developer(Library(), "water")
    other = editor.prepare().recipe.model_copy(update={"parent_id": "xtol"})
    with pytest.raises(ValueError, match="derived from"):
        editor.replay(other)


def test_reject_ambiguous_units():
    with pytest.raises(ValueError, match="unit"):
        set_amount("metol-sulfate", 0.01, "%")


@pytest.mark.parametrize(
    "name,dilution",
    [
        ("d-76", "stock"),
        ("d-76-published", "stock"),
        ("xtol", "1+1"),
        ("rodinal", "1+25"),
        ("hc-110-2019", "1+15"),
        ("hc-110-pre2019", "1+15"),
        ("t-max-dev", "1+4"),
    ],
)
def test_editor_prepares_fresh_stock_and_concentrates(name, dilution):
    prepared = prepare_developer(TrainingLibrary(Library()), name, dilution=dilution)
    assert prepared.status == "experimental"
    assert abs(prepared.charge_residual) < 1e-12
    assert prepared.kinetics.agent_ids
