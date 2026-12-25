"""Extract the fixed 20 °C model constants for the portable D1.5 kernel.

Only species definitions, physical constants and the resolved starting overlay
enter the generated header. No response, pH or other recipe result is shipped.
"""

import math
import subprocess
from pathlib import Path

from darkroom_atlas.chemistry.activity import debye_huckel_a, delta_eps, pkw
from darkroom_atlas.chemistry.editor import IngredientEdit
from darkroom_atlas.chemistry.kinetics import POSITIVE_PART_EPS
from darkroom_atlas.chemistry.solution import IONIC_STRENGTH_TOL
from darkroom_atlas.chemistry.species import component_table
from darkroom_atlas.mobile.response import CONDITION, HQ, METOL

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "phone"
RECIPE = (
    METOL,
    "potassium-bromide",
    HQ,
    "sodium-sulfite",
    "borax-pentahydrate",
    "dtpa",
    "boric-oxide",
)
COMPONENTS = ("sulfite", "borate", "metol", "dtpa", "bromide", "iodide", "silver")


def literal(x):
    """C99 hexadecimal literals preserve every binary64 bit."""
    if not math.isfinite(x):
        raise ValueError("missing or nonfinite parameter")
    return float(x).hex()


def array(values):
    return "{" + ", ".join(literal(x) for x in values) + "}"


def header(solver):
    # Resolve the single active reaction topology at the fixed temperature.
    editor = solver.editor
    temperature = CONDITION.temperature_c
    prepared = editor.prepare([IngredientEdit(species=HQ, amount=0)], temperature_c=temperature)
    kin = prepared.kinetics
    if (
        temperature != 20
        or prepared.solution.component_ids != COMPONENTS
        or kin.agent_ids != ("metol",)
        or kin.roles != ("eta",)
        or kin.charges[0] != -1
        or not kin.sulfonated[0]
        or kin.k_des[0] <= 0
        or set(prepared.amounts) != {METOL, "sodium-sulfite", "borax-pentahydrate", "dtpa"}
    ):
        raise ValueError("unsupported reaction topology or stock formula")
    species = editor.species
    # Reject unsuspected changes of salt, hydration or counterion convention.
    salts = {
        METOL: ({"metol": 2}, 2, {}, {"SO4": -2}),
        "potassium-bromide": ({"bromide": 1}, 0, {"K": 1}, {}),
        "sodium-sulfite": ({"sulfite": 1}, 0, {"Na": 2}, {}),
        "borax-pentahydrate": ({"borate": 4}, -2, {"Na": 2}, {}),
    }
    for name, expected in salts.items():
        s = species[name]
        if (s.dissolves_to, s.toth, s.cations, s.spectator_charge) != expected:
            raise ValueError(f"{name} stoichiometry changed")
    if species["dtpa"].kind != "component":
        raise ValueError("expected neutral pentetic acid")
    ka = editor.kfile.activity
    temp_k = temperature + 273.15
    comps = component_table(species, kinetics=editor.kfile)
    families = [comps[name].family for name in (*COMPONENTS[:4], "gelatin")]
    if [(f.n_states, f.charges[0], f.protons_rel[0]) for f in families] != [
        (3, 0, 2),
        (2, 0, 0),
        (3, 1, 1),
        (6, 0, 0),
        (2, 1, 1),
    ]:
        raise ValueError("unsupported acid-base family")
    for family in families:
        for j in range(family.n_states):
            if (
                family.charges[j] != family.charges[0] - j
                or family.protons_rel[j] != family.protons_rel[0] - j
            ):
                raise ValueError("unsupported proton or charge ladder")
    solvent = kin.solvent
    (layer,) = solver.film.material.emulsion_layers
    constants = {
        "TEMP_C": temperature,
        "SIT_A": debye_huckel_a(temp_k, ka),
        "SIT_B": ka.sit_b.to("1"),
        "WATER_KW": 10 ** -pkw(temp_k),
        "IONIC_TOL": IONIC_STRENGTH_TOL,
        "CONCENTRATION_EPS": POSITIVE_PART_EPS,
        "K_ET": kin.k_et[0],
        "K_ADS": kin.K_ads[0],
        "LAMBDA0": kin.lambda0[0],
        "K_DES": kin.k_des[0],
        "K_BR": kin.K_br,
        "K_I": kin.K_i,
        "GEL_BARRIER": kin.u_gel,
        "HALIDE_BARRIER": kin.u_halide,
        "K_DISS": solvent.k_diss.to("um/s"),
        "K_PD": solvent.k_pd.to("um/s"),
        "SULFONATION": solvent.sulfonation_switch.to("mol/L"),
        "LIGANDS": solvent.ligands.to("1"),
        "C_SAT_REF": solvent.c_sat_ref.to("mol/L"),
        "SO3_EXP": solvent.sulfite_exponent.to("1"),
        "BR_EXP": solvent.bromide_exponent.to("1"),
        "IODIDE_FRACTION": layer.grain.iodide_fraction.to("1"),
        "FOG_RATIO": layer.development.fog_hazard_ratio.to("1"),
        "LATENT_BARRIER": kin.u_li,
        "N_SAT": kin.n_sat,
        "SIZE_EXP": kin.size_exponent,
        "ATTRITION": solvent.latent_attrition.to("1"),
    }
    for name, key in zip(
        ("METOL", "KBR", "HQ", "SULFITE", "BORAX", "DTPA", "OXIDE"), RECIPE, strict=True
    ):
        constants["MW_" + name] = species[key].molar_mass.to("g/mol")
    for name, key in (
        ("SULFITE", "sodium-sulfite"),
        ("BORAX", "borax-pentahydrate"),
        ("DTPA", "dtpa"),
    ):
        constants["STOCK_" + name] = prepared.amounts[key]
    lines = ["// Generated by tools/phone_model.py for the locked training configuration."]
    lines.extend(f"#define {k} ({literal(v)})" for k, v in constants.items())
    lines.append("#ifdef ATLAS_ACID_DATA")
    lines.append("static const Acid acids[N_FAMILIES] = {")
    for f in families:
        eps = delta_eps(f.activity_class, ka)
        lines.append(
            f"    {{{f.n_states}, {f.charges[0]}, {f.protons_rel[0]}, "
            f"{literal(eps)}, {array(f.pka(temp_k))}}}, // {f.component}"
        )
    lines.extend(["};", "#endif", ""])
    return "\n".join(lines)


def native_build(directory: Path, solver, *, sources=("chemistry.c",), extra=()):
    directory.mkdir(exist_ok=True, parents=True)
    (directory / "model.h").write_text(header(solver))
    out = directory / "libstrip.so"
    subprocess.run(
        [
            "cc",
            "-std=c11",
            "-fPIC",
            "-shared",
            "-O3",
            "-fno-fast-math",
            "-ffp-contract=off",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-I",
            directory,
            "-I",
            SOURCE,
            *(SOURCE / name for name in sources),
            *extra,
            "-lm",
            "-o",
            out,
        ],
        check=True,
    )
    return out
