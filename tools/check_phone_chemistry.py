"""Build, compare and profile the portable, recipe-independent C chemistry kernel."""

import argparse
import ctypes as ct
import json
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path
from time import perf_counter_ns

import numpy as np

from darkroom_atlas.chemistry.kinetics import (
    cluster_hazards,
    positive_part,
    silver_saturation,
    surface_state,
)
from darkroom_atlas.chemistry.speciation import fractions, water_ions
from tools.mobile_reference import metol_only, model
from tools.phone_model import RECIPE, ROOT, native_build

D = ct.c_double
Vector = D * 8
Matrix = (D * 6) * 5


class Equilibrium(ct.Structure):
    _fields_ = [("pka", (D * 5) * 5), ("weight", Matrix), ("inverse_gamma", D)]


class Speciation(ct.Structure):
    _fields_ = [
        *((key, D) for key in ("ph", "h", "oh", "beta", "residual")),
        ("fraction", Matrix),
        ("mean", D * 5),
        ("variance", D * 5),
    ]


class Bath(ct.Structure):
    _fields_ = [
        ("c", Vector),
        *(
            (key, D)
            for key in ("cations", "sulfate", "ionic", "ionic_residual", "charge", "barrier")
        ),
        ("eq", Equilibrium),
        ("spec", Speciation),
    ]


class Surface(ct.Structure):
    _fields_ = [
        (key, D)
        for key in (
            "active",
            "free_sulfite",
            "theta",
            "theta_halide",
            "kappa",
            "lam",
            "saturation",
            "sulfite_cost",
            "dissolution",
            "deposition",
        )
    ]


def library(directory, solver):
    lib = ct.CDLL(str(native_build(directory, solver).resolve()))
    lib.prepare_bath.argtypes = [ct.POINTER(D), ct.c_int, D, ct.POINTER(Bath)]
    lib.prepare_bath.restype = ct.c_int
    lib.surface.argtypes = [ct.POINTER(Bath), ct.POINTER(Speciation), Vector]
    lib.surface.restype = Surface
    lib.hazard.argtypes = [ct.POINTER(Bath), D]
    lib.hazard.restype = D
    lib.speciate.argtypes = [ct.POINTER(Equilibrium), Vector, D, D, ct.POINTER(Speciation)]
    lib.speciate.restype = ct.c_int
    lib.react.argtypes = [Vector, D, D, D, D]
    lib.react.restype = ct.c_int
    return lib


def vector(amounts):
    extra = set(amounts) - set(RECIPE)
    if extra:
        raise ValueError(f"unmodeled ingredients {sorted(extra)}")
    return (D * len(RECIPE))(*(amounts.get(key, 0) for key in RECIPE))


def compare(lib, solver, met, br):
    start = perf_counter_ns()
    prepared = solver.editor.prepare(metol_only(met, br), volume_l=3.785)
    reference_us = (perf_counter_ns() - start) / 1000
    g = vector(prepared.amounts)
    w, k = prepared.solution, prepared.kinetics
    b = Bath()
    result = lib.prepare_bath(g, len(g), 20, b)
    if result:
        raise ValueError(f"unexpected local chemistry rejection {result}")
    r = lib.surface(b, b.spec, b.c)
    sp = w.speciation
    a = fractions(sp, np.asarray(w.ph))
    h, oh = water_ions(sp, np.asarray(w.ph))
    active = a[2, 2] * w.total("metol")
    so3 = a[0, 2] * w.total("sulfite")
    bromide = w.total("bromide")
    rates = surface_state(
        np.array([[active]]), np.array([bromide]), np.array([0.0]), k, w.ionic_strength
    )
    # surface() takes the nonnegative rate-law concentrations. Apply D1's
    # smooth positive part at its call site when evolving a development cell.
    saturation = float(silver_saturation(np.asarray(so3), np.asarray(bromide), k.solvent))
    (layer,) = solver.film.material.emulsion_layers
    ratios = np.array([1, 1.1, 4, 64.0])
    hazards = cluster_hazards(k, layer.development.fog_hazard_ratio.to("1"), 5, so3, ratios)
    from_c = [lib.hazard(b, x) for x in [*range(5), *(5 * ratios)]]
    pairs = {
        "pH": (b.spec.ph, w.ph),
        "buffer": (b.spec.beta, prepared.buffer_capacity),
        "cation": (b.cations, w.cation_molality),
        "strength": (b.ionic, w.ionic_strength),
        "totals": (b.c, np.r_[w.totals, w.toth]),
        "water": ([b.spec.h, b.spec.oh], [h, oh]),
        "fractions": (np.asarray(b.spec.fraction)[:4], a),
        "pKa": (np.asarray(b.eq.pka)[:4][np.isfinite(sp.pka)], sp.pka[np.isfinite(sp.pka)]),
        "active": (r.active, active),
        "free_sulfite": (r.free_sulfite, so3),
        "adsorption": ([r.theta, r.theta_halide], [rates.theta.item(), rates.theta_halide.item()]),
        "rate_per_s": ([r.kappa, r.lam], [rates.kappa_tilde.item(), rates.lambda_tilde.item()]),
        "hazards": (from_c, hazards),
        "gamma": (b.eq.inverse_gamma, 10 ** (-sp.log10_gamma_h)),
        "sulfonation": (
            r.sulfite_cost,
            0.5 * so3 / (so3 + k.solvent.sulfonation_switch.to("mol/L")),
        ),
    }
    differences = {}
    for name, (actual, expected) in pairs.items():
        np.testing.assert_allclose(actual, expected, rtol=1e-11, atol=1e-12, err_msg=name)
        differences[name] = float(np.max(abs(np.asarray(actual) - expected)))
    # Compare dissolved silver without cancelling away the 1e-9 M smoothing
    # in the zero-bromide limit. The D1 rate applies it before saturation.

    smooth = Vector(*[float(positive_part(x)) for x in w.totals], w.toth)
    smooth_rate = lib.surface(b, b.spec, smooth)
    np.testing.assert_allclose(smooth_rate.saturation, saturation, rtol=1e-11, atol=1e-12)
    differences["saturation"] = abs(smooth_rate.saturation - saturation)
    # Probe both sides of the narrow softplus transition and its center.
    solvent = k.solvent
    for silver in (0.0, 0.999 * saturation, saturation, 1.001 * saturation, 3 * saturation):
        smooth[6] = silver
        r = lib.surface(b, b.spec, smooth)
        width = 1e-3 * saturation
        dissolve = (
            solvent.k_diss.to("um/s") * width * np.logaddexp(0.0, (saturation - silver) / width)
        )
        deposit = solvent.k_pd.to("um/s") * silver
        np.testing.assert_allclose(
            [r.dissolution, r.deposition], [dissolve, deposit], rtol=1e-11, atol=1e-15
        )
        differences["silver_rate"] = max(
            differences.get("silver_rate", 0),
            abs(r.dissolution - dissolve),
            abs(r.deposition - deposit),
        )
    differences.update(
        charge=abs(b.charge), proton=abs(b.spec.residual), ionic=abs(b.ionic_residual)
    )
    if not (abs(b.charge) < 1e-9 and abs(b.spec.residual) < 1e-12 and abs(b.ionic_residual) < 1e-6):
        raise ValueError("charge or ionic residual")
    return differences, reference_us, g


def cases():
    plan = json.loads((ROOT / "docs/research/d1.5/experiment-v1.json").read_bytes())
    yield from plan["simulation_only"]["solver_development_metol_kbr"]
    rng = np.random.default_rng(150204)
    for _ in range(25):
        yield rng.uniform(1.5, 2.5), rng.uniform(0, 0.25)


def profile(lib, solver):
    worst = defaultdict(float)
    times, inputs = [], []
    for met, br in cases():
        differences, ref_us, g = compare(lib, solver, met, br)
        times.append(ref_us)
        inputs.append(g)
        for key, value in differences.items():
            worst[key] = max(worst[key], value)
    bath = Bath()
    native = []
    for _ in range(100):
        for g in inputs:
            start = perf_counter_ns()
            status = lib.prepare_bath(g, len(g), 20, bath)
            lib.surface(bath, bath.spec, bath.c)
            native.append((perf_counter_ns() - start) / 1000)
            if status:
                raise ValueError("profiled solve failed")

    def summary(samples):
        return dict(
            zip(("median", "p95", "max"), np.percentile(samples, [50, 95, 100]), strict=True)
        )

    return {
        "cases": len(inputs),
        "max_absolute": dict(worst),
        "native_calls": len(native),
        "native_us": summary(native),
        "python_us": summary(times),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sanitize", action="store_true", help="also run ASan and UBSan over a 129 by 129 grid"
    )
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        solver = model()
        print(
            json.dumps(profile(library(Path(directory), solver), solver), indent=2, allow_nan=False)
        )
        if args.sanitize:
            exe = Path(directory) / "chemistry_stress"
            subprocess.run(
                [
                    "cc",
                    "-std=c11",
                    "-g",
                    "-O1",
                    "-Wall",
                    "-Wextra",
                    "-Werror",
                    "-fsanitize=undefined,address",
                    "-fno-sanitize-recover=all",
                    "-fno-omit-frame-pointer",
                    "-I",
                    ROOT / "phone",
                    "-I",
                    directory,
                    ROOT / "phone/chemistry.c",
                    ROOT / "tests/mobile/chemistry_stress.c",
                    "-lm",
                    "-o",
                    exe,
                ],
                check=True,
            )
            subprocess.run([exe], stdout=sys.stderr, check=True)
