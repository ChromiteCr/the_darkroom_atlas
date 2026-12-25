"""D1.5c developer edits. A fresh, experimental bath is resolved for every recipe.

Concentrations refer to the stock or concentrate. Masses are the total in the final
working volume. Saved recipes contain the entire base formula, including unchanged
ingredients, so replay cannot inadvertently put back a removed agent.
"""

import hashlib
import json
import math
from collections.abc import Iterable
from dataclasses import dataclass
from typing import Literal

import numpy as np
from pydantic import Field, model_validator

from darkroom_atlas.chemistry.kinetics import Kinetics, resolve_kinetics
from darkroom_atlas.chemistry.solution import WorkingSolution, component_charges, working_solution
from darkroom_atlas.chemistry.speciation import buffer_capacity, mean_protons, water_ions
from darkroom_atlas.data.library import DataNotFound, Library
from darkroom_atlas.data.models import AgentKinetics, Bath, BathComponent, BathKind, Species
from darkroom_atlas.data.provenance import FormulaConfidence, FrozenModel, Quantity, Source
from darkroom_atlas.units import convert, parse_dilution

# Engineering envelope of the D1 pilot, explained in docs/d1.5-ingredients.md.
# Solubility in an arbitrary mixture can be much lower.
_MAX_BASE_G_PER_L = 1200.0
_MAX_WORKING_G_PER_L = 150.0


class IngredientEdit(FrozenModel):
    """Absolute replacement for one ingredient. A zero amount removes it."""

    species: str = Field(min_length=1)
    amount: float = Field(strict=True, allow_inf_nan=False, ge=0)
    unit: Literal["g/L", "mg/L", "mol/L", "mmol/L", "g", "mg"] = "g/L"

    def stock_g_per_l(self, molar_mass: float, stock_l: float) -> float:
        if self.unit in ("mg", "g"):
            result = (self.amount / 1000 if self.unit == "mg" else self.amount) / stock_l
        elif self.unit in ("mol/L", "mmol/L"):
            result = float(convert(self.amount, self.unit, "mol/L")) * molar_mass
        else:
            result = float(convert(self.amount, self.unit, "g/L"))
        if not math.isfinite(result) or (self.amount and result == 0):
            raise ValueError(f"{self.species}: concentration outside numerical range")
        return result


class DeveloperRecipe(FrozenModel):
    """Versioned full composition in stock g/L. No inherited validation metadata."""

    schema_version: Literal[1] = 1
    parent_id: str
    components: tuple[IngredientEdit, ...]
    dilution: str
    temperature_c: float = Field(strict=True, allow_inf_nan=False)
    volume_l: float = Field(strict=True, allow_inf_nan=False, gt=0)

    @model_validator(mode="after")
    def _check_recipe(self):
        _stock_volume(self.dilution, self.volume_l)
        names = [c.species for c in self.components]
        if names != sorted(set(names)):
            raise ValueError("recipe components must be unique and sorted by species")
        if any(c.unit != "g/L" or c.amount <= 0 for c in self.components):
            raise ValueError("saved components must use positive stock concentrations in g/L")
        return self


def _stock_volume(dilution: str, volume_l: float) -> float:
    f = parse_dilution(dilution)
    if not 0 < f <= 1 or not f * volume_l > 0:
        raise ValueError("dilution and final volume must give a positive stock volume")
    return f * volume_l


@dataclass(frozen=True)
class IngredientInfo:
    """The species record includes chemical form, molar mass, source and uncertainty."""

    species: Species
    rates: dict[str, AgentKinetics]
    exclusion: str | None


@dataclass(frozen=True, eq=False)
class PreparedDeveloper:
    recipe: DeveloperRecipe
    bath: Bath
    solution: WorkingSolution
    kinetics: Kinetics
    charge_residual: float  # mol/L
    buffer_capacity: float  # mol/(L pH)
    warnings: tuple[str, ...]

    @property
    def status(self) -> Literal["experimental"]:
        return "experimental"

    @property
    def amounts(self) -> dict[str, float]:
        return {c.species: c.amount for c in self.recipe.components}


def _diagnostics(solution: WorkingSolution) -> tuple[float, float]:
    """Electroneutral ingredients make the proton residual the net charge per litre."""
    spec = solution.speciation
    ph = np.asarray(solution.ph)
    totals = solution.family_totals
    h, oh = water_ions(spec, ph)
    residual = float(h - oh + np.dot(mean_protons(spec, ph), totals) - solution.toth)
    beta = float(buffer_capacity(spec, totals, ph))
    if not abs(residual) <= 1e-9:
        raise ValueError(f"charge balance failed, residual {residual:.5g} mol/L")
    if not (math.isfinite(beta) and beta > 0):
        raise ValueError(f"invalid buffer capacity {beta}")
    return residual, beta


class DeveloperEditor:
    """Reuse the parsed input files, never a previous edit's chemistry."""

    def __init__(self, library: Library, developer: str):
        try:
            self.parent = library.bath(developer)
        except DataNotFound as exc:
            raise ValueError(f"unknown developer {developer!r}") from exc
        if self.parent.kind != BathKind.DEVELOPER:
            raise ValueError(f"{developer!r} is not a black and white developer")
        self.species = library.species()
        self.kfile = library.kinetics()
        charges = component_charges(self.species)
        self.catalog: dict[str, IngredientInfo] = {}
        for key, species in self.species.items():
            reason = None
            if species.kind == "component":
                if charges.get(key) != 0.0 or key in ("borate", "ascorbate"):
                    reason = "select a specific neutral ingredient or salt"
            elif not species.dissolves_to and not species.toth and not species.cations:
                reason = "no modeled solution or transport effect"
            rates = {}
            targets = species.dissolves_to if species.kind == "ingredient" else (key,)
            for cid in targets:
                agent = self.species[cid].developing_agent
                if agent is not None:
                    entry = self.kfile.agents.get(agent.kinetic_class)
                    if entry is None:
                        reason = f"missing kinetic class {agent.kinetic_class!r}"
                    else:
                        rates[agent.kinetic_class] = entry
            self.catalog[key] = IngredientInfo(species, rates, reason)

    def _ingredient(self, key: str) -> IngredientInfo:
        info = self.catalog.get(key)
        if info is None:
            raise ValueError(f"unknown species {key!r}, specify the exact chemical form")
        return info

    def prepare(
        self,
        edits: Iterable[IngredientEdit] = (),
        *,
        dilution: str = "stock",
        temperature_c: float = 20.0,
        volume_l: float = 1.0,
        rolls_before: int = 0,
    ) -> PreparedDeveloper:
        """Apply one batch of absolute edits to the original developer."""
        if rolls_before != 0:
            raise ValueError("exhausted or reused baths require an initial oxidation state")
        recipe = DeveloperRecipe(
            parent_id=self.parent.id,
            components=(),
            dilution=dilution,
            temperature_c=temperature_c,
            volume_l=volume_l,
        )
        stock_l = _stock_volume(recipe.dilution, recipe.volume_l)
        amounts = {}
        for c in self.parent.components:
            amount = IngredientEdit(species=c.species, amount=c.amount.value, unit=c.amount.unit)
            mass = float(self._ingredient(c.species).species.molar_mass.to("g/mol"))
            amounts[c.species] = amount.stock_g_per_l(mass, stock_l)
        seen = set()
        for edit in edits:
            if not isinstance(edit, IngredientEdit):
                raise TypeError("edits must be IngredientEdit objects")
            key = edit.species
            if key in seen:
                raise ValueError(f"duplicate edit for {key!r}, supply one absolute amount")
            seen.add(key)
            info = self._ingredient(key)
            if info.exclusion and (edit.amount or key not in amounts):
                raise ValueError(f"{key}: {info.exclusion}")
            mass = float(info.species.molar_mass.to("g/mol"))
            amounts[key] = edit.stock_g_per_l(mass, stock_l)
        components = tuple(
            IngredientEdit(species=k, amount=v) for k, v in sorted(amounts.items()) if v > 0
        )
        return self.replay(recipe.model_copy(update={"components": components}))

    def replay(self, recipe: DeveloperRecipe) -> PreparedDeveloper:
        """Resolve a complete saved composition, using this editor's species and kinetics."""
        if recipe.parent_id != self.parent.id:
            raise ValueError(f"expected a recipe derived from {self.parent.id!r}")
        mass = sum(c.amount for c in recipe.components)
        if mass > _MAX_BASE_G_PER_L or (
            mass * parse_dilution(recipe.dilution) > _MAX_WORKING_G_PER_L
        ):
            raise ValueError("total ingredient concentration exceeds the D1 pilot range")
        points = self.kfile.transport.water_viscosity.temperature.to("C")
        if not min(points) <= recipe.temperature_c <= max(points):
            raise ValueError("temperature outside the modeled water viscosity table")
        warnings = ["Mixture solubility and precipitation have not been measured."]
        inputs = []
        for c in recipe.components:
            info = self._ingredient(c.species)
            if info.exclusion:
                # D1 carries glycol in two concentrates as an untransported spectator.
                if c.species != "diethylene-glycol" or not any(
                    x.species == c.species and x.amount.to("g/L") == c.amount
                    for x in self.parent.components
                ):
                    raise ValueError(f"{c.species}: {info.exclusion}")
                warnings.append("Diethylene glycol in the parent formula is unmodeled.")
            inputs.append(
                BathComponent(
                    species=c.species,
                    amount=Quantity(
                        value=c.amount,
                        unit="g/L",
                        source=Source.ASSUMED,
                        note=f"Editor composition based on {self.parent.id}",
                    ),
                )
            )
        identity = json.dumps([(c.species, c.amount) for c in recipe.components])
        digest = hashlib.sha256(identity.encode()).hexdigest()
        bath = Bath(
            schema_version=1,
            id=f"edited/{digest}",
            name=f"Edited {self.parent.name}",
            kind=BathKind.DEVELOPER,
            formula_confidence=FormulaConfidence.USER_DEFINED,
            base_solution=self.parent.base_solution,
            components=inputs,
            standard_dilutions=[recipe.dilution],
        )
        try:
            with np.errstate(over="raise", divide="raise", invalid="raise"):
                solution = working_solution(
                    bath,
                    self.species,
                    self.kfile,
                    dilution=recipe.dilution,
                    temperature_c=recipe.temperature_c,
                )
                residual, beta = _diagnostics(solution)
                kin = resolve_kinetics(self.kfile, solution, self.species)
        except (ArithmeticError, RuntimeError) as exc:
            raise ValueError(f"cannot resolve developer chemistry: {exc}") from exc
        if not kin.agent_ids:
            raise ValueError("no developing agent remains")
        if "single" in kin.roles and "regenerator" in kin.roles:
            raise ValueError("regeneration of a single-agent developer is unmodeled")
        return PreparedDeveloper(recipe, bath, solution, kin, residual, beta, tuple(warnings))


def prepare_developer(
    library: Library,
    developer: str,
    edits: Iterable[IngredientEdit] = (),
    *,
    dilution: str = "stock",
    temperature_c: float = 20.0,
    volume_l: float = 1.0,
    rolls_before: int = 0,
) -> PreparedDeveloper:
    """Resolve a single edit batch. Reuse DeveloperEditor for repeated edits."""
    return DeveloperEditor(library, developer).prepare(
        edits,
        dilution=dilution,
        temperature_c=temperature_c,
        volume_l=volume_l,
        rolls_before=rolls_before,
    )
