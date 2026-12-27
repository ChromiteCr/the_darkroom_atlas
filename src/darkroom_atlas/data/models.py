"""Pydantic models for the data files: chemical species, baths, materials and processes.

Every top-level file model carries ``schema_version: 1``. All models are immutable and reject
unknown fields, so a misspelt key is an error rather than a silently ignored value.

Identifiers:

* File ids (materials, baths, processes) are ``/``-separated segments such as
  ``kodak/tri-x-400``; each segment starts with a letter or digit and may contain
  ``. _ + -``. The library requires the id in a file to equal the id implied by its path.
* Species, layer and coupler ids are single segments. Layer ids name state fields
  (``"<layer_id>/<name>"``), so ``frame`` is reserved for fields that belong to no layer.

YAML note: PyYAML reads unquoted ``9:45`` as the base-60 integer 585 (which happens to equal
the duration in seconds) and unquoted ``1:1`` as 61. Quote durations and dilutions, and quote
film-format ids such as ``"135"``.

D1 additions (spec D1 section 5) are all optional on the D0 models, so D0 files load
unchanged; the ``bw-mechanistic`` model checks the fields it needs with
:func:`bw_mechanistic_problems`. New top-level files: :class:`KineticsFile`
(``chemistry/kinetics.yaml``) and :class:`CalibrationRecord` (``calibration/<run_id>.yaml``).
"""

import itertools
import re
from pathlib import PurePosixPath
from typing import Annotated, Any, Literal, Self

import numpy as np
from pydantic import (
    AfterValidator,
    AwareDatetime,
    BaseModel,
    BeforeValidator,
    ConfigDict,
    Field,
    FiniteFloat,
    field_validator,
    model_validator,
)

from darkroom_atlas.data.provenance import (
    CurveOrigin,
    DataEnum,
    FitRecord,
    FormulaConfidence,
    FrozenModel,
    Quantity,
    Source,
    check_ref,
)
from darkroom_atlas.manifest import FileRef, JsonDict, Sha256
from darkroom_atlas.units import convert, parse_dilution, parse_duration_s

__all__ = [
    "BUILTIN_CURVES",
    "BW_MECHANISTIC",
    "AcidBase",
    "ActivityParams",
    "AgentKinetics",
    "AgentRole",
    "Agitation",
    "AntihalationLayer",
    "BarrierParams",
    "BaseFormat",
    "BaseLayer",
    "Bath",
    "BathComponent",
    "BathConstants",
    "BathKind",
    "CalibrationRecord",
    "CalibrationRef",
    "Coupler",
    "DyeBand",
    "EmulsionDevelopment",
    "EmulsionLayer",
    "EmulsionOptics",
    "FileRef",
    "FilterLayer",
    "FitRecord",
    "GelatinParams",
    "Grain",
    "HalideParams",
    "InlineCurve",
    "InterlayerLayer",
    "IntrinsicAbsorption",
    "KineticsFile",
    "LatentInteraction",
    "LatentParams",
    "Layer",
    "Material",
    "MaterialKind",
    "OvercoatLayer",
    "PairStatus",
    "ParameterResult",
    "PhAnchor",
    "PhFormula",
    "Process",
    "ProcessStep",
    "ReferenceCurve",
    "SolventParams",
    "Species",
    "SpeciesFile",
    "SpeciesRole",
    "SpectralCurve",
    "StageRecord",
    "StepKind",
    "Tank",
    "TransportParams",
    "ViscosityTable",
    "bw_mechanistic_problems",
    "iter_quantities",
]


# --------------------------------------------------------------------------------------
# Enumerations
# --------------------------------------------------------------------------------------


class SpeciesRole(DataEnum):
    """What a chemical species does in a bath."""

    DEVELOPING_AGENT = "developing_agent"
    COLOR_DEVELOPING_AGENT = "color_developing_agent"
    PRESERVATIVE = "preservative"
    ALKALI = "alkali"
    BUFFER = "buffer"
    RESTRAINER = "restrainer"
    SOLVENT = "solvent"
    ACID = "acid"
    FIXER = "fixer"
    BLEACH = "bleach"
    COUPLER = "coupler"
    OTHER = "other"


class BathKind(DataEnum):
    """Kind of processing bath."""

    DEVELOPER = "developer"
    FIRST_DEVELOPER = "first_developer"
    COLOR_DEVELOPER = "color_developer"
    STOP = "stop"
    FIXER = "fixer"
    BLEACH = "bleach"
    BLEACH_FIX = "bleach_fix"
    REVERSAL = "reversal"
    WASH = "wash"
    STABILIZER = "stabilizer"
    TONER = "toner"


class MaterialKind(DataEnum):
    """Kind of light-sensitive material. ``ideal`` marks non-physical test materials."""

    BW_NEGATIVE = "bw_negative"
    COLOR_NEGATIVE = "color_negative"
    COLOR_REVERSAL = "color_reversal"
    BW_PAPER = "bw_paper"
    COLOR_PAPER = "color_paper"
    IDEAL = "ideal"


class StepKind(DataEnum):
    """Kind of process step; selects the step handler registered for a material model."""

    IDENTITY = "identity"
    PRESOAK = "presoak"
    DEVELOP = "develop"
    STOP = "stop"
    FIX = "fix"
    BLEACH = "bleach"
    BLEACH_FIX = "bleach_fix"
    REVERSAL = "reversal"
    WASH = "wash"
    STABILIZE = "stabilize"
    TONE = "tone"
    DRY = "dry"


STEPS_REQUIRING_BATH = frozenset(
    {StepKind.DEVELOP, StepKind.FIX, StepKind.BLEACH, StepKind.BLEACH_FIX, StepKind.TONE}
)
"""Step kinds that cannot run without a bath."""


# --------------------------------------------------------------------------------------
# Field types
# --------------------------------------------------------------------------------------

_SEGMENT = r"[A-Za-z0-9][A-Za-z0-9._+-]*"
DATA_ID_PATTERN = re.compile(rf"{_SEGMENT}(?:/{_SEGMENT})*")
NAME_PATTERN = re.compile(_SEGMENT)
RESERVED_LAYER_IDS = frozenset({"frame"})


def _data_id(value: str) -> str:
    if DATA_ID_PATTERN.fullmatch(value) is None:
        raise ValueError(
            f"invalid id {value!r}: use '/'-separated segments of letters, digits and "
            "'. _ + -', each starting with a letter or digit"
        )
    return value


def _name_id(value: str) -> str:
    if NAME_PATTERN.fullmatch(value) is None:
        raise ValueError(
            f"invalid id {value!r}: use letters, digits and '. _ + -', starting with a "
            "letter or digit (no '/')"
        )
    return value


def _layer_id(value: str) -> str:
    _name_id(value)
    if value in RESERVED_LAYER_IDS:
        raise ValueError(f"layer id {value!r} is reserved for fields that belong to no layer")
    return value


def _text(value: str) -> str:
    if not value.strip():
        raise ValueError("must not be empty")
    return value


DataId = Annotated[str, AfterValidator(_data_id)]
NameId = Annotated[str, AfterValidator(_name_id)]
LayerId = Annotated[str, AfterValidator(_layer_id)]
Text = Annotated[str, AfterValidator(_text)]
PositiveFloat = Annotated[float, Field(gt=0.0, allow_inf_nan=False)]
NonNegativeFloat = Annotated[float, Field(ge=0.0, allow_inf_nan=False)]


def _dimension(reference_unit: str, what: str) -> AfterValidator:
    """Validator requiring a :class:`Quantity` whose unit converts to ``reference_unit``."""

    def check(quantity: Quantity) -> Quantity:
        try:
            convert(1.0, quantity.unit, reference_unit)
        except ValueError:
            raise ValueError(
                f"unit {quantity.unit!r} is not a {what} unit (expected e.g. {reference_unit!r})"
            ) from None
        return quantity

    return AfterValidator(check)


Length = Annotated[Quantity, _dimension("um", "length")]
Temperature = Annotated[Quantity, _dimension("C", "temperature")]
MolarMass = Annotated[Quantity, _dimension("g/mol", "molar mass")]
ArealMass = Annotated[Quantity, _dimension("g/m2", "areal mass")]
Dimensionless = Annotated[Quantity, _dimension("1", "dimensionless")]
# D1 quantity kinds (units of spec D1 5.1).
Time = Annotated[Quantity, _dimension("s", "time")]
Rate = Annotated[Quantity, _dimension("1/s", "first-order rate")]
Concentration = Annotated[Quantity, _dimension("mol/L", "concentration")]
InverseConcentration = Annotated[Quantity, _dimension("L/mol", "inverse concentration")]
SecondOrderRate = Annotated[Quantity, _dimension("L/(mol*s)", "second-order rate")]
InverseMolality = Annotated[Quantity, _dimension("kg/mol", "inverse molality")]
Diffusivity = Annotated[Quantity, _dimension("um2/s", "diffusion coefficient")]
Velocity = Annotated[Quantity, _dimension("um/s", "velocity")]
MolarEnergy = Annotated[Quantity, _dimension("kJ/mol", "molar energy")]
InverseLength = Annotated[Quantity, _dimension("um-1", "inverse length")]
SpecificAmount = Annotated[Quantity, _dimension("mol/g", "specific amount")]
InverseArealMass = Annotated[Quantity, _dimension("1/(g/m2)", "inverse areal mass")]
MassDensity = Annotated[Quantity, _dimension("g/cm3", "mass density")]
Viscosity = Annotated[Quantity, _dimension("cP", "viscosity")]
InverseTemperature = Annotated[Quantity, _dimension("1/K", "inverse temperature")]


def _dilution(value: Any) -> Any:
    # ValueError, not TypeError, so that pydantic reports it as a validation error.
    if isinstance(value, int) and not isinstance(value, bool):
        raise ValueError(  # noqa: TRY004
            f"dilution must be a string such as 'stock' or '1+1', got the number {value}; "
            "quote it (YAML reads an unquoted a:b as a base-60 number)"
        )
    parse_dilution(value)
    return value


# A before-validator, so that the hint above is given instead of a bare type error.
Dilution = Annotated[str, BeforeValidator(_dilution)]


def _duplicates(values) -> list:
    seen: set = set()
    duplicates: list = []
    for value in values:
        if value in seen and value not in duplicates:
            duplicates.append(value)
        seen.add(value)
    return duplicates


# --------------------------------------------------------------------------------------
# Chemistry
# --------------------------------------------------------------------------------------

_CAS_PATTERN = re.compile(r"(\d{2,7})-(\d{2})-(\d)")


def _cas(value: str) -> str:
    match = _CAS_PATTERN.fullmatch(value)
    if match is None:
        raise ValueError(f"invalid CAS registry number {value!r}; expected the form NNNNNNN-NN-N")
    digits = match.group(1) + match.group(2)
    check = sum(i * int(d) for i, d in enumerate(reversed(digits), start=1)) % 10
    if check != int(match.group(3)):
        raise ValueError(
            f"CAS registry number {value!r} has a wrong check digit (computed {check})"
        )
    return value


class AcidBase(FrozenModel):
    """Acid-base family of a component (spec D1 2.3.1, 5.2).

    ``pka`` holds the stepwise pKa values at 25 C and I -> 0, most protonated first; the
    family has ``len(pka) + 1`` states. ``reference_protons`` is how many protons the
    reference state has lost relative to the most protonated state.
    """

    charge_most_protonated: int
    reference_protons: int = Field(ge=0)
    pka: list[Dimensionless]
    temperature_law: Literal["van_t_hoff", "manov_boric", "linear"] = "van_t_hoff"
    ionisation_enthalpy: list[MolarEnergy] = Field(default_factory=list)
    dpka_dt: list[InverseTemperature] = Field(default_factory=list)
    activity_class: Literal["sulfite", "borate", "organic", "amine", "none"]

    @model_validator(mode="after")
    def _check(self) -> Self:
        n = len(self.pka)
        if self.reference_protons > n:
            raise ValueError(
                f"reference_protons ({self.reference_protons}) must not exceed the number of "
                f"pka values ({n})"
            )
        if self.ionisation_enthalpy and len(self.ionisation_enthalpy) != n:
            raise ValueError(
                f"ionisation_enthalpy must be empty or have one entry per pka value "
                f"({len(self.ionisation_enthalpy)} != {n})"
            )
        if self.temperature_law == "linear":
            if len(self.dpka_dt) != n:
                raise ValueError(
                    f"temperature_law 'linear' needs one dpka_dt per pka value "
                    f"({len(self.dpka_dt)} != {n})"
                )
        elif self.dpka_dt:
            raise ValueError("dpka_dt is only used when temperature_law is 'linear'")
        return self

    @property
    def n_states(self) -> int:
        """Number of protonation states, ``len(pka) + 1``."""
        return len(self.pka) + 1


class AgentRole(FrozenModel):
    """Developing-agent role of a component (spec D1 2.3.5, 5.2)."""

    role: Literal["eta", "regenerator", "single"]
    kinetic_class: NameId
    active_state: int = Field(ge=0)
    product_sulfonated: bool


_COMPONENT_ONLY = ("acid_base", "gel_diffusion_ratio", "developing_agent")
_INGREDIENT_ONLY = ("dissolves_to", "cations", "spectator_charge")


class Species(FrozenModel):
    """A chemical species and its physical constants.

    D1 (spec D1 5.2) distinguishes ``ingredient`` species, which are weighed into a bath and
    dissolve into components (``dissolves_to``, ``toth``, ``cations``, ``spectator_charge``),
    from ``component`` species, which are transported and reacted (``acid_base``,
    ``gel_diffusion_ratio``, ``developing_agent``, ``immobile``). A component needs a
    ``diffusion_coefficient`` (um2/s at 20 C) and a ``gel_diffusion_ratio`` unless it is
    ``immobile``.
    """

    id: NameId
    name: Text
    formula: str | None = None
    cas: Annotated[str, AfterValidator(_cas)] | None = None
    molar_mass: MolarMass
    roles: list[SpeciesRole] = Field(min_length=1)
    pka: list[Dimensionless] = Field(default_factory=list)
    diffusion_coefficient: Quantity | None = None
    parameters: dict[str, Quantity] = Field(default_factory=dict)
    kind: Literal["ingredient", "component"] = "ingredient"
    dissolves_to: dict[NameId, PositiveFloat] = Field(default_factory=dict)
    toth: FiniteFloat = 0.0
    cations: dict[Literal["Na", "K"], NonNegativeFloat] = Field(default_factory=dict)
    spectator_charge: dict[str, FiniteFloat] = Field(default_factory=dict)
    acid_base: AcidBase | None = None
    gel_diffusion_ratio: Dimensionless | None = None
    developing_agent: AgentRole | None = None
    immobile: bool = False

    @model_validator(mode="after")
    def _check_kind(self) -> Self:
        if self.kind == "ingredient":
            wrong = [name for name in _COMPONENT_ONLY if getattr(self, name) is not None]
            if self.immobile:
                wrong.append("immobile")
            if wrong:
                raise ValueError(f"{', '.join(wrong)}: only allowed on species of kind 'component'")
            return self
        wrong = [name for name in _INGREDIENT_ONLY if getattr(self, name)]
        if self.toth != 0.0:
            wrong.append("toth")
        if wrong:
            raise ValueError(f"{', '.join(wrong)}: only allowed on species of kind 'ingredient'")
        if not self.immobile:
            missing = [
                name
                for name in ("diffusion_coefficient", "gel_diffusion_ratio")
                if getattr(self, name) is None
            ]
            if missing:
                raise ValueError(f"a mobile component needs {' and '.join(missing)}")
            try:
                convert(1.0, self.diffusion_coefficient.unit, "um2/s")
            except ValueError:
                raise ValueError(
                    f"diffusion_coefficient: unit {self.diffusion_coefficient.unit!r} is not a "
                    "diffusion coefficient unit (expected e.g. 'um2/s')"
                ) from None
        if self.developing_agent is not None:
            if self.acid_base is None:
                raise ValueError("a developing agent needs acid_base")
            if self.developing_agent.active_state >= self.acid_base.n_states:
                raise ValueError(
                    f"developing_agent.active_state {self.developing_agent.active_state} is out "
                    f"of range: acid_base has {self.acid_base.n_states} states"
                )
        return self


class SpeciesFile(FrozenModel):
    """``chemistry/species.yaml``: every species the baths may refer to."""

    schema_version: Literal[1]
    species: list[Species]

    @model_validator(mode="after")
    def _unique_ids(self) -> Self:
        duplicates = _duplicates(s.id for s in self.species)
        if duplicates:
            raise ValueError(f"duplicate species id(s): {', '.join(map(repr, duplicates))}")
        return self


# --------------------------------------------------------------------------------------
# Shared kinetics constants (chemistry/kinetics.yaml, spec D1 5.3)
# --------------------------------------------------------------------------------------

ActivityClass = Literal["sulfite", "borate", "organic", "amine"]
"""Activity classes that carry a SIT interaction coefficient (spec D1 2.3.3, 2.3.6)."""


class ActivityParams(FrozenModel):
    """Debye-Hueckel and SIT activity parameters (spec D1 2.3.3, 2.3.6)."""

    debye_huckel_A_20C: Dimensionless
    debye_huckel_A_25C: Dimensionless
    sit_b: Dimensionless
    delta_eps: dict[ActivityClass, InverseMolality] = Field(default_factory=dict)


class AgentKinetics(FrozenModel):
    """Kinetic constants of one developing-agent class (spec D1 2.4.11)."""

    k_et: Rate
    K_ads: InverseConcentration
    lambda0: Rate
    activation_energy: MolarEnergy
    k_des: Rate | None = None
    k_reg: SecondOrderRate | None = None
    pka: Dimensionless | None = None


class HalideParams(FrozenModel):
    """Halide adsorption (spec D1 2.4.5, 2.4.11).

    ``K_Br`` is the value at 20 C; ``adsorption_enthalpy`` (``Delta H_Br``, negative for
    exothermic adsorption) scales ``K_Br`` and ``K_I`` with temperature by van 't Hoff.
    """

    K_Br: InverseConcentration
    iodide_ratio: Dimensionless
    adsorption_enthalpy: MolarEnergy


class BarrierParams(FrozenModel):
    """Charge barriers of initiation (spec D1 2.4.2, 2.4.11); ``u_*`` are in units of kT."""

    u_gel: Dimensionless
    u_halide: Dimensionless
    ionic_strength_ref: Concentration


class LatentInteraction(FrozenModel):
    """Latent-image size dependence of initiation (spec D1 2.4.11).

    ``size_exponent`` is the exponent ``a`` of ``h_n = (n / n_sat)**a`` for centres of
    ``n >= n_sat`` atoms (docs/physics.md 4.6); absent means 0, the hazard saturates at
    ``n_sat``.
    """

    u_li: Dimensionless
    n_sat: Dimensionless
    size_exponent: Dimensionless | None = None


class SolventParams(FrozenModel):
    """Silver-halide solvent action and solution physical development (spec D1 2.4.6, 2.4.11).

    ``sulfonation_switch`` is the sulfite concentration ``c_s`` of spec D1 2.4.6.
    """

    latent_attrition: Dimensionless
    k_diss: Velocity
    c_sat_ref: Concentration
    sulfite_exponent: Dimensionless
    bromide_exponent: Dimensionless
    ligands: Dimensionless
    k_pd: Velocity
    sulfonation_switch: Concentration


class ViscosityTable(FrozenModel):
    """Water viscosity at a few temperatures; ``ln eta`` is interpolated in ``1/T``.

    ``temperature`` and ``viscosity`` are list quantities of equal length (at least 2) with
    strictly increasing temperatures and positive viscosities (spec D1 2.3.7 lists four nodes).
    """

    temperature: Temperature
    viscosity: Viscosity

    @model_validator(mode="after")
    def _check(self) -> Self:
        t = self.temperature.value
        eta = self.viscosity.value
        if not isinstance(t, list) or not isinstance(eta, list):
            raise ValueError("temperature and viscosity must be lists of values")  # noqa: TRY004
        if len(t) != len(eta) or len(t) < 2:
            raise ValueError(
                f"temperature and viscosity need the same length, at least 2 "
                f"({len(t)} and {len(eta)})"
            )
        if any(b <= a for a, b in itertools.pairwise(t)):
            raise ValueError("temperatures must be strictly increasing")
        if any(v <= 0.0 for v in eta):
            raise ValueError("viscosities must be positive")
        return self


class TransportParams(FrozenModel):
    """Boundary layer, swelling, viscosity and water-ion diffusion (spec D1 2.4.7, 2.4.8,
    2.4.11).

    ``proton_diffusion`` and ``hydroxide_diffusion`` are the H+ and OH- diffusion
    coefficients in water at 20 C, used only in the TOTH flux (spec D1 2.4.8).
    """

    delta_max: Length
    delta_agit: Length
    swelling_half_time: Time
    viscosity_ionic_coefficient: InverseConcentration
    water_viscosity: ViscosityTable
    proton_diffusion: Diffusivity
    hydroxide_diffusion: Diffusivity


class GelatinParams(FrozenModel):
    """Gelatin as an immobile buffer (spec D1 2.4.7, 2.4.11)."""

    groups_per_gram: SpecificAmount
    pka: Dimensionless
    initial_ph: Dimensionless
    dry_density: MassDensity


class CalibrationRef(FrozenModel):
    """The calibration record that last wrote fitted values into a file."""

    run_id: Text
    sha256: Sha256


class KineticsFile(FrozenModel):
    """``chemistry/kinetics.yaml``: chemistry constants shared by all films (spec D1 5.3)."""

    schema_version: Literal[1]
    model_version: Text
    activity: ActivityParams
    agents: dict[NameId, AgentKinetics]
    halides: HalideParams
    barriers: BarrierParams
    latent: LatentInteraction
    solvent: SolventParams
    transport: TransportParams
    gelatin: GelatinParams
    calibration: CalibrationRef | None = None


# --------------------------------------------------------------------------------------
# Baths
# --------------------------------------------------------------------------------------


class BathComponent(FrozenModel):
    """One ingredient of a bath: a species id and its amount (e.g. g/L of working solution)."""

    species: Text
    amount: Quantity


class PhFormula(FrozenModel):
    """A calibration variant of an existing bath, never an editor recipe.

    A full batch gives masses in grams and a volume. Without a volume the amounts
    replace only the named stock concentrations, in g/L.
    """

    id: NameId
    amounts: dict[NameId, Quantity] = Field(min_length=1)
    volume: Quantity | None = None

    @model_validator(mode="after")
    def _check(self) -> Self:
        if self.id == "delta_cc":
            raise ValueError("delta_cc is reserved for colorimetric pH offsets")
        unit = "g/L" if self.volume is None else "g"
        if self.volume is not None and (
            isinstance(self.volume.value, list) or self.volume.to("L") <= 0
        ):
            raise ValueError("pH batch volume must be a positive scalar")
        for name, q in self.amounts.items():
            if q.unit != unit or isinstance(q.value, list) or q.value < 0:
                raise ValueError(f"{name}: expected a nonnegative scalar in {unit}")
        return self

    def overrides(self, components: list[BathComponent]) -> dict[str, float]:
        """Stock g/L for working_solution. Omitted ingredients in a batch are absent."""
        if self.volume is None:
            return {k: float(q.value) for k, q in self.amounts.items()}
        litres = float(self.volume.to("L"))
        stock = dict.fromkeys((c.species for c in components), 0.0)
        stock.update({k: float(q.value) / litres for k, q in self.amounts.items()})
        return stock


class PhAnchor(FrozenModel):
    """A measured or published pH of a working solution (spec D1 5.5); ``ph`` needs an
    ``uncertainty``."""

    dilution: Dilution
    temperature: Temperature
    ph: Dimensionless
    method: Literal["glass_electrode", "colorimetric", "typical"]
    note: str | None = None
    # Existing baths retain their serialized identity for the mobile input digest.
    formula: PhFormula | None = Field(default=None, exclude_if=lambda v: v is None)
    fit_sigma: Dimensionless | None = Field(default=None, exclude_if=lambda v: v is None)

    @model_validator(mode="after")
    def _check(self) -> Self:
        if not self.ph.uncertainty:
            raise ValueError("ph: a pH anchor needs an uncertainty greater than zero")
        if self.fit_sigma is not None and (
            isinstance(self.fit_sigma.value, list) or self.fit_sigma.value <= 0
        ):
            raise ValueError("fit_sigma must be a positive scalar")
        return self


class BathConstants(FrozenModel):
    """First-order constants of the post-development steps (spec D1 2.6, 5.5), in s."""

    neutralisation_time: Time | None = None
    clearing_time_constant: Time | None = None
    dye_removal_time: Time | None = None
    wash_time_constant: Time | None = None
    wash_dye_time_constant: Time | None = None


class Bath(FrozenModel):
    """A processing bath (developer, bleach, fixer, ...) and its formula.

    D1 fields (spec D1 5.5): ``base_solution`` says whether the component amounts are per
    litre of stock or of concentrate (a process ``dilution`` then dilutes that solution);
    ``nuisance`` lists component species whose amounts are fitted within their ``bounds``.
    """

    schema_version: Literal[1]
    id: DataId
    name: Text
    kind: BathKind
    formula_confidence: FormulaConfidence
    components: list[BathComponent]
    ph: Dimensionless | None = None
    standard_dilutions: list[Dilution] = Field(default_factory=lambda: ["stock"], min_length=1)
    refs: list[str] = Field(default_factory=list)
    note: str | None = None
    variant: Text | None = None
    base_solution: Literal["stock", "concentrate"] = "stock"
    ph_anchors: list[PhAnchor] = Field(default_factory=list)
    nuisance: list[NameId] = Field(default_factory=list)
    constants: BathConstants | None = None

    @model_validator(mode="after")
    def _unique_components(self) -> Self:
        duplicates = _duplicates(c.species for c in self.components)
        if duplicates:
            raise ValueError(f"duplicate species in components: {', '.join(map(repr, duplicates))}")
        duplicates = _duplicates(self.nuisance)
        if duplicates:
            raise ValueError(f"nuisance: duplicate id(s): {', '.join(map(repr, duplicates))}")
        amounts = {c.species: c.amount for c in self.components}
        anchors = set()
        for anchor in self.ph_anchors:
            formula = anchor.formula
            key = (anchor.dilution, formula.id if formula else None)
            if key in anchors:
                raise ValueError(f"duplicate pH anchor for {key}")
            anchors.add(key)
            if formula and (unknown := formula.amounts.keys() - amounts.keys()):
                raise ValueError(f"unknown pH formula ingredients: {sorted(unknown)}")
        for name in self.nuisance:
            if name not in amounts:
                raise ValueError(f"nuisance: {name!r} is not a component of this bath")
            if amounts[name].bounds is None:
                raise ValueError(f"nuisance: the amount of {name!r} needs bounds")
        return self


# --------------------------------------------------------------------------------------
# Spectral curves
# --------------------------------------------------------------------------------------

BUILTIN_CURVES: tuple[str, ...] = ("cie1931_x", "cie1931_y", "cie1931_z")
"""Names accepted by :attr:`SpectralCurve.builtin`."""


class InlineCurve(FrozenModel):
    """A curve given in the data file: values at strictly increasing wavelengths (nm)."""

    wavelengths_nm: list[FiniteFloat] = Field(min_length=2)
    values: list[FiniteFloat]

    @model_validator(mode="after")
    def _check(self) -> Self:
        if len(self.values) != len(self.wavelengths_nm):
            raise ValueError(
                f"wavelengths_nm and values must have the same length "
                f"({len(self.wavelengths_nm)} != {len(self.values)})"
            )
        if any(b <= a for a, b in zip(self.wavelengths_nm, self.wavelengths_nm[1:], strict=False)):
            raise ValueError("wavelengths_nm must be strictly increasing")
        if self.wavelengths_nm[0] <= 0.0:
            raise ValueError("wavelengths_nm must be positive")
        return self


def _curve_file(value: str) -> str:
    path = PurePosixPath(value)
    if not value.strip() or "\\" in value or path.is_absolute() or ".." in path.parts:
        raise ValueError(
            f"invalid curve file {value!r}: give a path relative to the data root, using '/' "
            "and without '..'"
        )
    return value


def _builtin(value: str) -> str:
    if value not in BUILTIN_CURVES:
        raise ValueError(f"unknown builtin curve {value!r}; available: {', '.join(BUILTIN_CURVES)}")
    return value


class SpectralCurve(FrozenModel):
    """A spectral quantity, given in exactly one of three ways.

    * ``inline``: wavelengths and values in the data file.
    * ``file``: a CSV file, relative to the data root, in the reference-curve format
      (optional ``# key: value`` header lines, then ``wavelength,value`` rows; wavelengths in
      nm unless the header gives another length unit as ``x_unit``).
    * ``builtin``: a named standard curve, one of :data:`BUILTIN_CURVES`.
    """

    quantity: Text
    source: Source
    ref: str | None = None
    inline: InlineCurve | None = None
    file: Annotated[str, AfterValidator(_curve_file)] | None = None
    builtin: Annotated[str, AfterValidator(_builtin)] | None = None

    @model_validator(mode="after")
    def _check(self) -> Self:
        given = [name for name in ("inline", "file", "builtin") if getattr(self, name) is not None]
        if len(given) != 1:
            got = ", ".join(given) if given else "none"
            raise ValueError(f"exactly one of inline, file or builtin must be given (got {got})")
        check_ref(self.source, self.ref)
        return self


# --------------------------------------------------------------------------------------
# Layers
# --------------------------------------------------------------------------------------


class Grain(FrozenModel):
    """Silver-halide grain population of an emulsion layer (log-normal size distribution).

    ``mean_diameter`` is the number median of the equivalent circular diameter and
    ``sigma_log`` the standard deviation of its natural log. D1 fields (spec D1 2.0.2, 5.4):
    ``thickness`` (required for ``tabular``), ``iodide_fraction`` (mole fraction of AgI) and
    ``n_classes`` (number of size classes).
    """

    morphology: Literal["conventional", "tabular", "cubic"]
    mean_diameter: Length
    sigma_log: Dimensionless
    silver_coverage: ArealMass
    halide: str | None = None
    thickness: Length | None = None
    iodide_fraction: Dimensionless | None = None
    n_classes: int = Field(default=6, ge=2, le=64)

    @model_validator(mode="after")
    def _check(self) -> Self:
        if self.morphology == "tabular" and self.thickness is None:
            raise ValueError("thickness: required for tabular grains")
        if self.iodide_fraction is not None:
            x = self.iodide_fraction.value
            if isinstance(x, list) or not 0.0 <= x <= 1.0:
                raise ValueError(f"iodide_fraction must be a number in [0, 1], got {x!r}")
        return self


class Coupler(FrozenModel):
    """A colour coupler incorporated in an emulsion layer."""

    id: NameId
    dye: Literal["cyan", "magenta", "yellow"]
    kind: Literal["image", "dir", "colored_mask"]
    dye_spectral_density: SpectralCurve | None = None
    parameters: dict[str, Quantity] = Field(default_factory=dict)


class OvercoatLayer(FrozenModel):
    """Protective top coat."""

    type: Literal["overcoat"] = "overcoat"
    id: LayerId
    thickness: Length | None = None


class DyeBand(FrozenModel):
    """One Gaussian band (in wavenumber) of the sensitising-dye absorption (spec D1 2.1.2)."""

    amplitude: Dimensionless
    peak_wavenumber: InverseLength
    width: InverseLength


class IntrinsicAbsorption(FrozenModel):
    """Urbach-tail intrinsic absorption of AgX (spec D1 2.1.2)."""

    alpha0: InverseLength
    edge_energy: MolarEnergy
    urbach_energy: MolarEnergy


class EmulsionOptics(FrozenModel):
    """Optical parameters of an emulsion layer (spec D1 2.1.8)."""

    gelatin_index: Dimensionless
    intrinsic_absorption: IntrinsicAbsorption
    dye_bands: list[DyeBand] = Field(min_length=1, max_length=4)
    scattering_550: InverseLength
    scattering_exponent: Dimensionless
    psf_weight: Dimensionless
    psf_length: Length


class LatentParams(FrozenModel):
    """Latent-image formation parameters (spec D1 2.2.7).

    ``efficiency_sigma`` is the standard deviation of ``ln`` of the per-grain electron yield
    among the grains of one size class at one depth (docs/physics.md 4.3): the dispersion of
    absorption (thickness at fixed ECD, orientation, dye load) and of sensitisation together.
    The class mean is kept, so ``efficiency`` (<= 1) is the class-mean efficiency and the layer
    absorptance is unchanged; absent means 0, all grains equal.
    """

    efficiency: Dimensionless
    efficiency_size_exponent: Dimensionless
    tau0_median: Time
    tau0_sigma_ln: Dimensionless
    ionic_time: Time
    competing_sites: Dimensionless
    hole_attack: Dimensionless
    cluster_cap: int = Field(default=5, ge=1)
    efficiency_sigma: Dimensionless | None = None


class EmulsionDevelopment(FrozenModel):
    """Film-side development and imaging parameters (spec D1 2.4.11, 2.5.3, 2.6)."""

    fog_hazard_ratio: Dimensionless
    covering_power: InverseArealMass
    covering_power_size_exponent: Dimensionless
    physical_covering_ratio: Dimensionless
    halide_density: InverseArealMass
    dye_density: Dimensionless
    fixing_factor: Dimensionless


class EmulsionLayer(FrozenModel):
    """A light-sensitive layer.

    D1 fields (spec D1 5.4): ``gelatin_coverage`` (g/m2), ``swelling_ratio``, ``optics``,
    ``latent`` and ``development``.
    """

    type: Literal["emulsion"] = "emulsion"
    id: LayerId
    thickness: Length | None = None
    sensitized_to: str | None = None
    grain: Grain | None = None
    spectral_sensitivity: SpectralCurve | None = None
    couplers: list[Coupler] = Field(default_factory=list)
    parameters: dict[str, Quantity] = Field(default_factory=dict)
    gelatin_coverage: ArealMass | None = None
    swelling_ratio: Dimensionless | None = None
    optics: EmulsionOptics | None = None
    latent: LatentParams | None = None
    development: EmulsionDevelopment | None = None

    @model_validator(mode="after")
    def _unique_couplers(self) -> Self:
        duplicates = _duplicates(c.id for c in self.couplers)
        if duplicates:
            raise ValueError(f"duplicate coupler id(s): {', '.join(map(repr, duplicates))}")
        return self


class FilterLayer(FrozenModel):
    """A filter layer, such as the yellow filter below the blue-sensitive layer."""

    type: Literal["filter"] = "filter"
    id: LayerId
    spectral_density: SpectralCurve | None = None
    removed_in_processing: bool = True


class InterlayerLayer(FrozenModel):
    """A gelatin interlayer, optionally containing a scavenger for oxidised developer."""

    type: Literal["interlayer"] = "interlayer"
    id: LayerId
    thickness: Length | None = None
    scavenger: bool = False


class AntihalationLayer(FrozenModel):
    """Antihalation protection."""

    type: Literal["antihalation"] = "antihalation"
    id: LayerId
    kind: Literal["undercoat", "dyed_base", "remjet", "backing"]
    spectral_density: SpectralCurve | None = None
    removed_in_processing: bool = True


class BaseFormat(FrozenModel):
    """Base properties of one film format (spec D1 2.1.5, 5.4)."""

    thickness: Length
    grey_density: Dimensionless
    backing_density: Dimensionless


def _format_keys(value: Any) -> Any:
    if isinstance(value, dict):
        for key in value:
            if not isinstance(key, str):
                raise ValueError(  # noqa: TRY004 - pydantic reports ValueError as a field error
                    f'format id {key!r} must be a string; quote it in YAML (e.g. "135")'
                )
    return value


class BaseLayer(FrozenModel):
    """Film base or paper support.

    ``formats`` (D1, spec D1 5.4) gives the thickness, grey density and backing density per
    film format id (``"135"``, ``"120"``). ``clear_density`` is the decadic density of the
    processed film without its silver and without the grey dye: the two surface reflections
    and the support, the same for every format (docs/physics.md 4.7); absent means 0. It
    enters the readout only, not the light transport of the exposure.
    """

    type: Literal["base"] = "base"
    id: LayerId
    material: Text
    thickness: Length | None = None
    refractive_index: Dimensionless | None = None
    spectral_density: SpectralCurve | None = None
    clear_density: Dimensionless | None = None
    formats: Annotated[dict[NameId, BaseFormat], BeforeValidator(_format_keys)] = Field(
        default_factory=dict
    )


Layer = Annotated[
    OvercoatLayer | EmulsionLayer | FilterLayer | InterlayerLayer | AntihalationLayer | BaseLayer,
    Field(discriminator="type"),
]
"""Any layer, selected by its ``type`` field."""


# --------------------------------------------------------------------------------------
# Materials
# --------------------------------------------------------------------------------------


class Material(FrozenModel):
    """A light-sensitive material: its layers from top to bottom and the model that runs it."""

    schema_version: Literal[1]
    id: DataId
    maker: Text
    name: Text
    kind: MaterialKind
    model: Text
    iso_speed: Dimensionless | None = None
    default_readout: str | None = None
    layers: list[Layer]
    refs: list[str] = Field(default_factory=list)
    note: str | None = None
    default_format: NameId | None = None

    @field_validator("default_format", mode="before")
    @classmethod
    def _check_default_format(cls, value: Any) -> Any:
        if isinstance(value, int) and not isinstance(value, bool):
            raise ValueError(  # noqa: TRY004
                f'default_format must be a string; quote it in YAML (e.g. "{value}")'
            )
        return value

    @model_validator(mode="after")
    def _check_layers(self) -> Self:
        duplicates = _duplicates(layer.id for layer in self.layers)
        if duplicates:
            raise ValueError(f"duplicate layer id(s): {', '.join(map(repr, duplicates))}")
        if not self.emulsion_layers:
            raise ValueError("a material needs at least one emulsion layer")
        if self.kind is not MaterialKind.IDEAL:
            n_base = sum(isinstance(layer, BaseLayer) for layer in self.layers)
            if n_base != 1:
                raise ValueError(
                    f"a {self.kind.value!r} material needs exactly one base layer, found {n_base}"
                )
        formats = self.formats
        if formats and self.default_format is None:
            raise ValueError(
                f"default_format is required when the base lists formats "
                f"(available: {', '.join(formats)})"
            )
        if self.default_format is not None and self.default_format not in formats:
            raise ValueError(
                f"default_format {self.default_format!r} is not one of the base formats "
                f"({', '.join(formats) if formats else 'none'})"
            )
        return self

    @property
    def emulsion_layers(self) -> tuple[EmulsionLayer, ...]:
        """The emulsion layers, from top to bottom."""
        return tuple(layer for layer in self.layers if isinstance(layer, EmulsionLayer))

    @property
    def formats(self) -> dict[str, BaseFormat]:
        """Film formats of the base layer (empty if there is none or it lists none)."""
        for layer in self.layers:
            if isinstance(layer, BaseLayer):
                return dict(layer.formats)
        return {}

    def base_density(self, film_format: str) -> float:
        """Decadic density of the processed base of ``film_format``: the clear film
        (``clear_density``, 0 if absent) plus the format's grey dye (docs/physics.md 4.7)."""
        for layer in self.layers:
            if isinstance(layer, BaseLayer) and film_format in layer.formats:
                grey = layer.formats[film_format].grey_density.to("1")
                clear = 0.0 if layer.clear_density is None else layer.clear_density.to("1")
                if np.ndim(grey) != 0 or np.ndim(clear) != 0:
                    raise ValueError(
                        f"material {self.id!r}: grey_density and clear_density must be one value"
                    )
                return float(grey) + float(clear)
        raise ValueError(
            f"material {self.id!r}: unknown film format {film_format!r}; available: "
            f"{', '.join(self.formats) or '(none)'}"
        )


BW_MECHANISTIC = "bw-mechanistic"
"""Material model name of the D1 black-and-white chain (spec D1 2.0.4)."""

_BW_LAYERS = (("overcoat", "overcoat"), ("emulsion", "emulsion"), ("base", "base"))


def bw_mechanistic_problems(material: Material) -> list[str]:
    """Problems that keep ``material`` from running with the ``bw-mechanistic`` model.

    One ``"<field path>: <problem>"`` line per problem, empty if none. Checks the fixed layer
    structure of spec D1 2.0.1 (``overcoat``, ``emulsion``, ``base`` from top to bottom) and
    that every film field of spec D1 5.4 the model reads is present.
    """
    layout = [(layer.type, layer.id) for layer in material.layers]
    if layout != list(_BW_LAYERS):
        found = ", ".join(f"{t} {i!r}" for t, i in layout)
        message = (
            "layers: the bw-mechanistic model needs exactly the layers overcoat 'overcoat', "
            f"emulsion 'emulsion', base 'base' from top to bottom; found {found}"
        )
        return [message]
    overcoat, emulsion, base = material.layers
    problems = []
    if overcoat.thickness is None:
        problems.append("layers[0].thickness: required by the bw-mechanistic model")
    for name in ("grain", "gelatin_coverage", "swelling_ratio", "optics", "latent", "development"):
        if getattr(emulsion, name) is None:
            problems.append(f"layers[1].{name}: required by the bw-mechanistic model")
    if emulsion.grain is not None and emulsion.grain.iodide_fraction is None:
        problems.append("layers[1].grain.iodide_fraction: required by the bw-mechanistic model")
    if base.refractive_index is None:
        problems.append("layers[2].refractive_index: required by the bw-mechanistic model")
    if not base.formats:
        problems.append("layers[2].formats: required by the bw-mechanistic model")
    return problems


# --------------------------------------------------------------------------------------
# Processes
# --------------------------------------------------------------------------------------


class Agitation(FrozenModel):
    """Agitation scheme: an initial period, then ``duration_s`` every ``interval_s``.

    ``lift`` is the large-tank lift, tilt and drain cycle (spec D1 5.6).
    """

    method: Literal["inversion", "lift", "rotary", "stand", "continuous", "tray"]
    initial_s: NonNegativeFloat = 0.0
    interval_s: PositiveFloat | None = None
    duration_s: NonNegativeFloat | None = None


class Tank(FrozenModel):
    """Processing tank: working-solution volume and the film area it serves.

    D1 fields (spec D1 3.7, 5.6): ``image_area_fraction`` in (0, 1] (default by format when
    absent) and ``rolls_before``, the number of rolls developed earlier in the same solution.
    """

    volume_ml: PositiveFloat
    film_area_cm2: PositiveFloat | None = None
    image_area_fraction: Dimensionless | None = None
    rolls_before: int = Field(default=0, ge=0)

    @model_validator(mode="after")
    def _check(self) -> Self:
        if self.image_area_fraction is not None:
            f = self.image_area_fraction.value
            if isinstance(f, list) or not 0.0 < f <= 1.0:
                raise ValueError(f"image_area_fraction must be a number in (0, 1], got {f!r}")
        return self


class ProcessStep(FrozenModel):
    """One step of a process.

    ``time`` is anything :func:`~darkroom_atlas.units.parse_duration_s` accepts (``"9:45"``,
    ``"30s"``, ``"8min"``, or a number of seconds) and must be positive. ``dilution`` is
    anything :func:`~darkroom_atlas.units.parse_dilution` accepts. Steps of the kinds
    ``develop fix bleach bleach_fix tone`` need a ``bath``; every step except ``identity``
    needs a ``time``.
    """

    kind: StepKind
    bath: Text | None = None
    dilution: Dilution = "stock"
    time: str | float | None = None
    temperature: Temperature | None = None
    agitation: Agitation | None = None
    tank: Tank | None = None
    note: str | None = None

    @field_validator("time", mode="before")
    @classmethod
    def _check_time(cls, value: Any) -> Any:
        if value is not None and not parse_duration_s(value) > 0.0:
            raise ValueError(f"time must be positive, got {value!r}")
        return value

    @model_validator(mode="after")
    def _check_requirements(self) -> Self:
        if self.kind in STEPS_REQUIRING_BATH and self.bath is None:
            raise ValueError(f"a {self.kind.value!r} step needs a bath")
        if self.kind is not StepKind.IDENTITY and self.time is None:
            raise ValueError(f"a {self.kind.value!r} step needs a time")
        return self

    @property
    def time_s(self) -> float | None:
        """Step duration in seconds, or ``None`` if no time is given."""
        return None if self.time is None else parse_duration_s(self.time)

    @property
    def dilution_fraction(self) -> float:
        """Fraction of stock solution in the working solution."""
        return parse_dilution(self.dilution)


class Process(FrozenModel):
    """A process: an ordered list of steps."""

    schema_version: Literal[1]
    id: DataId
    name: Text
    family: Text
    steps: list[ProcessStep] = Field(min_length=1)
    refs: list[str] = Field(default_factory=list)
    note: str | None = None


# --------------------------------------------------------------------------------------
# Reference curves
# --------------------------------------------------------------------------------------


def _curve_array(value: Any) -> np.ndarray:
    try:
        array = np.array(value, dtype=np.float64)
    except (TypeError, ValueError):
        raise ValueError("expected a sequence of numbers") from None
    if array.ndim != 1 or array.size < 2:
        raise ValueError(
            f"expected a one-dimensional sequence of at least 2 numbers, got {value!r}"
        )
    if not np.all(np.isfinite(array)):
        raise ValueError("values must be finite")
    array.flags.writeable = False
    return array


class ReferenceCurve(FrozenModel):
    """A curve digitised from a datasheet (or measured), used to check a material model.

    ``x`` and ``y`` are read-only ``float64`` arrays of equal length with ``x`` strictly
    increasing.
    """

    model_config = ConfigDict(arbitrary_types_allowed=True)

    material: Text
    quantity: Text
    x_unit: Text
    y_unit: Text
    origin: CurveOrigin
    ref: Text
    conditions: str | None = None
    x: np.ndarray
    y: np.ndarray

    @field_validator("x", "y", mode="before")
    @classmethod
    def _as_array(cls, value: Any) -> np.ndarray:
        return _curve_array(value)

    @model_validator(mode="after")
    def _check(self) -> Self:
        if self.x.shape != self.y.shape:
            raise ValueError(f"x and y must have the same length ({self.x.size} != {self.y.size})")
        if np.any(np.diff(self.x) <= 0.0):
            raise ValueError("x must be strictly increasing")
        return self


# --------------------------------------------------------------------------------------
# Calibration records (calibration/<run_id>.yaml, spec D1 5.7)
# --------------------------------------------------------------------------------------


class StageRecord(FrozenModel):
    """One stage of a calibration run (spec D1 7.2, 7.3).

    ``n_effective`` is the number of independent observations of spec D1 7.2 (the residual
    variance is ``s^2 = chi2 / (n_effective - n_parameters)``, spec D1 7.8);
    ``n_penalised`` counts residuals replaced by the bounded penalty and must be 0 in a
    frozen record (checked by :class:`CalibrationRecord`).
    """

    name: Literal[
        "A_activity", "B_spectral", "C_film", "D_chemistry", "E_polish", "F_identifiability"
    ]
    parameters: list[Text]
    data_files: list[FileRef]
    table_rows: list[Text]
    optimizer: JsonDict
    chi2: NonNegativeFloat
    n_observations: int = Field(ge=0)
    n_effective: NonNegativeFloat
    n_parameters: int = Field(ge=0)
    n_penalised: int = Field(default=0, ge=0)
    converged: bool


class PairStatus(FrozenModel):
    """Status of one film x developer pair under one threshold set (spec D1 8.2, 8.4).

    ``tier`` is ``predicted`` exactly when ``status`` is (no reference data);
    ``headline`` and ``baseline_headline`` are the held-out headline number and the naive
    baseline's (spec D1 8.1 item 3), so only held-out pairs carry them, ``None`` if not
    computable. A ``failed`` pair lists each failing metric with its reason, and only a
    failed pair does.
    """

    material_id: Text
    developer_id: Text
    tier: Literal["training", "held_out", "predicted"]
    status: Literal["validated", "failed", "predicted"]
    headline: FiniteFloat | None = None
    baseline_headline: FiniteFloat | None = None
    failed_metrics: list[str] = Field(default_factory=list)
    thresholds_sha256: Sha256
    after_unblinding: bool = False
    post_hoc_thresholds: bool = False

    @model_validator(mode="after")
    def _check(self) -> Self:
        if (self.tier == "predicted") != (self.status == "predicted"):
            raise ValueError(
                f"tier 'predicted' if and only if status 'predicted' (spec D1 8.2); got tier "
                f"{self.tier!r} with status {self.status!r}"
            )
        if self.tier != "held_out":
            for name in ("headline", "baseline_headline"):
                if getattr(self, name) is not None:
                    raise ValueError(f"{name}: only for held-out pairs (spec D1 8.1)")
        if self.status == "failed" and not self.failed_metrics:
            raise ValueError("a failed pair needs failed_metrics with the reasons (spec D1 8.2)")
        if self.status != "failed" and self.failed_metrics:
            raise ValueError("failed_metrics: only allowed when status is 'failed'")
        return self


class ParameterResult(FrozenModel):
    """The result for one fitted parameter (spec D1 7.5, 7.8).

    Covariance and profile results are conditional on the other parameter block's fixed
    point (``conditional_on_other_block``); ``prior_dominated`` marks
    ``sigma_data > 0.5 tau_prior`` (spec D1 7.5).
    """

    name: Text
    value: FiniteFloat
    unit: str
    transform: Literal["linear", "log10", "logit"]
    sigma_transformed: FiniteFloat
    interval: tuple[FiniteFloat, FiniteFloat] | None
    method: Literal["covariance", "profile", "prior"]
    conditional_on_other_block: bool = True
    at_bound: bool
    identifiable: bool
    prior_dominated: bool = False


class CalibrationRecord(FrozenModel):
    """A calibration run: stages, results and the training-set hash (spec D1 5.7, 7.8).

    Freezing (spec D1 8.4 step 3) writes ``thresholds`` (the spec D1 8.3 tables),
    ``split_registry_sha256`` and ``metrics_code_sha256``; a frozen record needs all three
    and no penalised residuals. ``pair_statuses`` (spec D1 8.2) may hold one status per
    pair and threshold set, so post-hoc statuses sit beside the frozen ones.
    """

    schema_version: Literal[1]
    run_id: Text
    created_utc: AwareDatetime
    model_version: Text
    git_commit: str | None
    profile: Literal["calibration"]
    stages: list[StageRecord]
    parameters: list[ParameterResult]
    singular_values: dict[str, list[FiniteFloat]]
    training_set_sha256: Sha256
    thresholds: JsonDict = Field(default_factory=dict)
    split_registry_sha256: Sha256 | None = None
    metrics_code_sha256: Sha256 | None = None
    frozen: bool = False
    held_out_evaluated: bool = False
    pair_statuses: list[PairStatus] = Field(default_factory=list)
    notes: list[str] = Field(default_factory=list)

    @model_validator(mode="after")
    def _check(self) -> Self:
        if self.held_out_evaluated and not self.frozen:
            raise ValueError("held_out_evaluated requires frozen (spec D1 8.4)")
        if self.frozen:
            if not self.thresholds:
                raise ValueError("frozen requires thresholds (spec D1 8.4)")
            for name in ("split_registry_sha256", "metrics_code_sha256"):
                if getattr(self, name) is None:
                    raise ValueError(f"frozen requires {name} (spec D1 8.4)")
            for i, stage in enumerate(self.stages):
                if stage.n_penalised != 0:
                    raise ValueError(
                        f"stages[{i}].n_penalised must be 0 in a frozen record (spec D1 7.2), "
                        f"got {stage.n_penalised}"
                    )
        keys = [(s.material_id, s.developer_id, s.thresholds_sha256) for s in self.pair_statuses]
        duplicates = _duplicates(keys)
        if duplicates:
            listed = ", ".join(f"{m} x {d} ({h[:8]})" for m, d, h in duplicates)
            raise ValueError(f"duplicate pair status(es) for one threshold set: {listed}")
        duplicates = _duplicates(p.name for p in self.parameters)
        if duplicates:
            raise ValueError(f"duplicate parameter name(s): {', '.join(map(repr, duplicates))}")
        return self


# --------------------------------------------------------------------------------------
# Walking quantities
# --------------------------------------------------------------------------------------


def iter_quantities(obj: Any, path: str = ""):
    """Yield ``(field path, quantity)`` for every :class:`Quantity` inside ``obj``.

    ``obj`` may be a model, list, tuple or dict; paths use the data-error format
    (``layers[1].grain.mean_diameter``).
    """
    if isinstance(obj, Quantity):
        yield path, obj
    elif isinstance(obj, BaseModel):
        for name in type(obj).model_fields:
            yield from iter_quantities(getattr(obj, name), f"{path}.{name}" if path else name)
    elif isinstance(obj, dict):
        for key, value in obj.items():
            yield from iter_quantities(value, f"{path}.{key}" if path else str(key))
    elif isinstance(obj, (list, tuple)):
        for i, value in enumerate(obj):
            yield from iter_quantities(value, f"{path}[{i}]")
