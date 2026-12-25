"""Fixed film geometry and *unreacted* latent probabilities, never recipe responses."""

import base64
import hashlib
import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from darkroom_atlas.chemistry.species import component_table
from darkroom_atlas.develop import ensemble as ens
from darkroom_atlas.develop.tank import tank_coefficient
from darkroom_atlas.imaging.silver import class_silver_g_m2, covering_powers
from darkroom_atlas.mobile.response import CONDITION, TIMES, exposure_hash
from darkroom_atlas.readout.products import scan_product
from darkroom_atlas.validate import sensitometer as sen
from tools.mobile_reference import metol_only, setup
from tools.phone_model import COMPONENTS, array, literal


@dataclass(frozen=True)
class Mesh:
    depth: int = 4
    liquid: int = 8
    grains: int = 6
    quadrature: int = 9


# Numerical development choice. The exposure depth and classes stay identical
# to the desktop controls. No prototype response controls are compiled in.
PORTABLE = Mesh(liquid=6)
MAX_STEP = 5.0
REFINED_STEP = 3.0
TOLERANCE = 2e-5


def fixed_film(solver, mesh):
    """Generate geometry for the one-depth-axis-at-a-time experiment."""
    ctx, c = setup(solver, metol_only(2, 0))
    material = solver.film.material
    film = ens.film_column_model(
        material,
        CONDITION.film_format,
        CONDITION.exposure_time_s,
        c.kin,
        c.solution,
        ctx.profile,
        species=solver.library.species(),
        n_classes=mesh.grains,
        quadrature=mesh.quadrature,
        levels=(mesh.depth, mesh.liquid, 1.4),
    )
    st = ens._Setup(film, c.solution, c.kin, False)
    if mesh.grains == 6 and mesh.depth == 4:
        ev, es = solver.ev, solver.es
    else:
        stack = sen.optical_stack(material, "135", film.classes, ctx.grid)
        response = sen.depth_response(stack, mesh.depth)
        optical = sen._Film(material, "135", stack, response)
        photons = sen.photons_per_lux_s(CONDITION.illuminant, ctx.grid)
        ev, es = sen._column_exposures(optical, photons, solver.log_h, zero=True)
    p = ens._latent(st, ev, es)
    if (
        st.ids != COMPONENTS
        or st.mobile != [0, 1, 2, 3]
        or st.nn != 17
        or p.shape != (36, st.n_z, st.K, st.nn)
        or not np.all(p >= 0)
    ):
        raise ValueError("unsupported geometry, hazard bins or family layout")
    np.testing.assert_allclose(p.sum(axis=-1), 1, atol=2e-14, rtol=0)
    return ctx, c, st, p, exposure_hash(ev, es)


def _canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def _fixed_inputs(solver, mesh, optical_hash, dimensions, constants, arrays, p, frozen, capture):
    """Archive the exact unreacted values or replay a matching trusted artifact.

    Even with identical optical columns, NumPy dispatch can change the lowest
    bits of the grain geometry and the latent probability calculation. Never
    apply a tolerance to the identity, or assign a native hash to a replay.
    """
    context = {
        "version": 1,
        "shape": list(p.shape),
        "mesh": vars(mesh),
        "model": solver.metadata(),
        "exposureHash": optical_hash,
        "generator": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "dimensions": {k: int(v) for k, v in dimensions.items()},
    }
    if frozen is None:
        if capture is not None:
            record = {
                "context": context,
                "constants": {k: float(v) for k, v in constants.items()},
                "arrays": {k: list(map(float, v)) for k, v in arrays.items()},
                "probabilitiesLE": [
                    base64.b64encode(col.astype("<f8").tobytes()).decode("ascii") for col in p
                ],
            }
            record["sha256"] = hashlib.sha256(_canonical(record)).hexdigest()
            capture.write_text(
                json.dumps(record, indent=2, allow_nan=False) + "\n", encoding="utf-8", newline="\n"
            )
        return constants, arrays, p
    if capture is not None:
        raise ValueError("cannot regenerate and replay at once")
    record = json.loads(frozen)
    digest = record.pop("sha256", None)
    if digest != hashlib.sha256(_canonical(record)).hexdigest() or record.get("context") != context:
        raise ValueError("fixed film inputs are stale or corrupt, recalibrate with --native-film")
    if (
        record["arrays"].keys() != arrays.keys()
        or record["constants"].keys() != constants.keys()
        or any(len(record["arrays"][k]) != len(v) for k, v in arrays.items())
        or len(record["probabilitiesLE"]) != len(p)
    ):
        raise ValueError("unexpected frozen film layout")
    probabilities = np.stack(
        [
            np.frombuffer(base64.b64decode(col, validate=True), dtype="<f8")
            for col in record["probabilitiesLE"]
        ]
    ).reshape(p.shape)
    if not np.all((probabilities >= 0) & (probabilities <= 1)):
        raise ValueError("invalid latent probabilities")
    np.testing.assert_allclose(probabilities.sum(axis=-1), 1, atol=2e-14, rtol=0)
    # Symbols and array names always come from this generator.
    return (
        {k: record["constants"][k] for k in constants},
        {k: record["arrays"][k] for k in arrays},
        probabilities,
    )


def film_header(solver, mesh=PORTABLE, *, frozen=None, capture=None):
    ctx, c, st, p, optical_hash = fixed_film(solver, mesh)
    classes = st.film.classes
    (layer,) = solver.film.material.emulsion_layers
    dev = layer.development
    (_, stop, ts), (_, fixer, tf), (_, wash, tw) = sen.POST_STEPS
    tau = ctx.library.bath(stop).constants.neutralisation_time.to("s")
    fix = ctx.library.bath(fixer).constants
    water = ctx.library.bath(wash).constants
    clear = fix.clearing_time_constant.to("s") * dev.fixing_factor.to("1")
    dye = np.asarray(dev.dye_density.to("1"))
    residual = math.exp(
        -tf / fix.dye_removal_time.to("s") - tw / water.wash_dye_time_constant.to("s")
    )
    weights = scan_product(ctx.grid)
    spectral = -np.log10(np.sum(weights * 10 ** (-solver.base - dye * residual)) / weights.sum())

    transport = c.kin.transport
    if ens.diffusion_factor(transport, 20, 0) != 1 or c.tank.film_area_um2 != 36e8:
        raise ValueError("expected the 20 C / 36 cm2 reference geometry")
    table = component_table(solver.library.species())
    liquid = [table[name].d_water_um2_s for name in COMPONENTS] + [
        transport.proton_diffusion.to("um2/s"),
        transport.hydroxide_diffusion.to("um2/s"),
    ]
    # Preserve every agitation discontinuity and selected time as an event.
    schedule = c.schedule
    starts = np.flatnonzero(np.r_[True, np.diff(schedule.agitated)])
    ends = schedule.times_s[np.r_[starts[1:], len(schedule.agitated)]]
    if not set(TIMES).issubset(ends):
        raise ValueError("unsupported time or event layout")
    sizes = np.r_[0, 2, 3, 4, 5 * st.film.latent.size_ratios]
    if len(sizes) != st.nn or layer.grain.iodide_fraction.to("1") != st.x_i:
        raise ValueError("inconsistent silver fractions or size nodes")
    dimensions = {
        "NZ": st.n_z,
        "LEVELS": st.L,
        "GRAINS": st.K,
        "BINS": st.nn,
        "AGITATED_LEVELS": st.agit_cell + 1,
        "EVENTS": len(ends),
    }
    constants = {
        "PORTABLE_STEP": MAX_STEP,
        "REFINED_STEP": REFINED_STEP,
        "PORTABLE_TOLERANCE": TOLERANCE,
        "SWELL_RATE": math.log(2) / st.half_time,
        "INITIAL_PH": st.gel_ph0,
        "VISCOSITY": transport.viscosity_ionic_coefficient.to("L/mol"),
        "TANK_COEF": tank_coefficient(film_area_um2=c.tank.film_area_um2, volume_l=c.tank.volume_l),
        "HELD_UM": st.sum_up,
        "AG_FACTOR": ens._HALIDE_G_M2,
        "COATING": classes.silver_coverage_g_m2,
        "AG_CONCENTRATION": st.c_tot,
        "STOP": tau * -math.expm1(-ts / tau),
        "BASE_AND_DYE": spectral,
        "CP_PHYS": dev.physical_covering_ratio.to("1") * dev.covering_power.to("1/(g/m2)"),
        "CP_HALIDE": dev.halide_density.to("1/(g/m2)") * math.exp(-tf / clear),
    }
    arrays = {
        "thickness": st.delta,
        "gelatin": st.gelatin,
        "liquid": liquid,
        "gel_ratio": np.r_[st.r_gel, [ens._WATER_ION_GEL_RATIO] * 2],
        "specific": st.s_c,
        "capacity": st.c_c,
        "surface_area": st.ns_c,
        "mass": class_silver_g_m2(classes),
        "cp": covering_powers(classes, dev),
        "cluster": sizes,
        "event_end": ends,
        "agitated": schedule.agitated[starts],
    }
    if frozen is not None or capture is not None:
        constants, arrays, p = _fixed_inputs(
            solver, mesh, optical_hash, dimensions, constants, arrays, p, frozen, capture
        )
    lines = ["// Generated from the training overlay. Fixed latent input, no developer response."]
    lines.extend(f"#define {k} {v}" for k, v in dimensions.items())
    lines.extend(f"#define {k} ({literal(v)})" for k, v in constants.items())
    lines.extend(f"static const double {k}[] = {array(v)};" for k, v in arrays.items())
    # Contiguous classes permit independent SIMD products. Keep the same
    # reduction over latent bins for every class, including the scalar build.
    lines.append("static const double probability[COLUMNS][NZ][BINS][GRAINS] = {")
    for column in p.swapaxes(2, 3):
        lines.append("  {")
        for row in column:
            lines.append("    {" + ",\n     ".join(array(v) for v in row) + "},")
        lines.append("  },")
    lines.extend(["};", ""])
    return "\n".join(lines), {
        "exposureHash": optical_hash,
        "latentHash": hashlib.sha256(p.astype("<f8").tobytes()).hexdigest(),
        "mesh": vars(mesh),
    }
