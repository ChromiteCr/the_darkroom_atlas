"""Compare one-axis and combined reductions directly against freshly solved D1 strips."""

import argparse
import json
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from scipy.interpolate import PchipInterpolator

from darkroom_atlas.readout.scan import scan_inversion
from tools.check_exposure import javascript, relative
from tools.mobile_reference import TIMES, collect, metol_only, model, probes
from tools.phone_film import MAX_STEP, PORTABLE, TOLERANCE, Mesh
from tools.phone_model import ROOT
from tools.phone_strip import Native
from tools.profile_phone_strip import recipes


def controls(directory, split, workers):
    pairs, seed = recipes(split)
    directory.mkdir(exist_ok=True, parents=True)
    jobs = [(directory, key, metol_only(*pair), seed) for key, pair in pairs.items()]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for msg in pool.map(collect, jobs):
            print(msg, file=sys.stderr, flush=True)


def read_controls(directory, split, refined=None):
    s = model()
    pairs, seed = recipes(split)
    if refined and (refined["model"] != s.metadata() or split != "development"):
        raise ValueError("stale refined reference")
    for name, pair in pairs.items():
        with np.load(directory / f"{name}.npz") as data:
            meta = json.loads(str(data["metadata"]))
            amounts = s.editor.prepare(metol_only(*pair), volume_l=3.785).amounts
            if (
                meta["model"] != s.metadata()
                or meta["amounts"] != amounts
                or meta["times"] != list(TIMES)
            ):
                raise ValueError(f"stale reference {name}")
            np.testing.assert_array_equal(meta["probes"], probes(s.log_h, seed))
            np.testing.assert_array_equal(data["weights"], np.r_[np.ones(36) / 36, np.zeros(140)])
            np.testing.assert_allclose(
                data["scan"][:, :36], data["control_scan"], rtol=0, atol=1e-10
            )
            for i, t in enumerate(TIMES):
                yield {
                    "name": name,
                    "pair": pair,
                    "amounts": amounts,
                    "time": int(t),
                    "scan": data["scan"][i],
                    "bulk": data["bulk"][i],
                    "silver": data["silver"][i, :36],
                    "probes": np.array(meta["probes"]),
                    "refined": np.array(refined["refined"][name]["scan"][i]) if refined else None,
                }


def sample_response(x, d, q, selection):
    """Try fewer output knots without changing even one of the 36 tank weights.

    Add omitted knots where their PCHIP defects are largest. No reference
    values or zero-area probes participate in the choice.
    """
    keep = np.ones(35, dtype=bool)
    if selection != "full":
        keep[1::2] = False
        while selection == "adaptive":
            error = relative(PchipInterpolator(x[keep], d[:35][keep])(x) - d[:35])
            if error.max() <= 0.04:
                break
            keep[error.argmax()] = True
    pred = PchipInterpolator(x[keep], d[:35][keep], extrapolate=False)
    extra = pred(q)
    low = q < x[0]
    extra[low] = d[35] + (d[0] - d[35]) * 10 ** (q[low] - x[0])
    return np.r_[pred(x), d[35], extra], int(keep.sum() + 1)


def compare(ref, out, selection="full"):
    s = model()
    q = ref["probes"]
    d = np.asarray(out.density)
    prediction, count = sample_response(s.log_h, d, q, selection)
    scan = ref["scan"]
    if prediction.shape != (176,) or not np.isfinite(prediction).all():
        raise ValueError("incomplete strip")
    error = relative(prediction - scan)
    order = np.argsort(np.r_[s.log_h, -np.inf, q])
    if np.any(np.diff(prediction[order]) < 0) or np.any(np.diff(scan[order]) < 0):
        raise ValueError("nonmonotone prediction or reference")
    clip = scan_inversion(prediction, s.base) >= 1
    truth = scan_inversion(scan, s.base) >= 1
    result = {
        "combined_pct": float(error.max()),
        "knots_pct": float(error[:35].max()),
        "fog_pct": float(error[35]),
        "quarter_pct": float(error[36:141].max()),
        "random_pct": float(error[141:].max()),
        "worst_index": int(error.argmax()),
        "knots": count,
        "max_delta_D": float(np.max(np.abs(scan - prediction))),
        "silver_g_m2": float(np.max(np.abs(ref["silver"] - out.silver))),
        "bulk_mol_L": float(np.max(np.abs(ref["bulk"] - out.bulk))),
        "clip_mismatches": int(np.count_nonzero(clip != truth)),
        "clipped": int(truth.sum()),
        "balance_mol_L_um": out.max_balance,
        "charge_mol_L": abs(out.charge),
        "silver_closure_g_m2": out.max_silver_error,
        "proton_residual": out.max_proton_residual,
        "depletion": out.max_depletion,
        "curvature": out.max_curvature,
        "steps": int(out.steps),
        "retries": int(out.refinements),
    }
    if ref["refined"] is not None:
        result["tighter_knots_pct"] = float(relative(prediction[:36] - ref["refined"]).max())
    return result, prediction


def variants():
    yield "portable", PORTABLE, MAX_STEP, "full"
    yield "full-mesh", Mesh(), 3.0, "full"
    for v in (3, 2):
        yield f"depth-{v}", Mesh(depth=v), 3.0, "full"
    for v in (6, 4):
        yield f"liquid-{v}", Mesh(liquid=v), 3.0, "full"
    for v in (5, 4, 3):
        yield f"grain-{v}", Mesh(grains=v), 3.0, "full"
    for v in (7, 5, 3):
        yield f"quadrature-{v}", Mesh(quadrature=v), 3.0, "full"
    for v in (1, 4, 5, 8, 12):
        yield f"time-{v}", Mesh(), float(v), "full"
    for mode in ("half", "adaptive"):
        yield f"exposure-{mode}", Mesh(), 3.0, mode
    for name, mesh, h in [
        ("liquid6-time4", Mesh(liquid=6), 4.0),
        ("depth3-time4", Mesh(depth=3), 4.0),
        ("depth3-liquid6-time4", Mesh(depth=3, liquid=6), 4.0),
        ("depth3-liquid6-time5", Mesh(depth=3, liquid=6), 5.0),
        ("coarse", Mesh(depth=2, liquid=4, quadrature=5), 5.0),
    ]:
        yield name, mesh, h, "full"


def score(kernel, refs, h, selection="full", tolerance=TOLERANCE, repeat=1):
    rows = {}
    requests = []
    times = []
    for ref in refs:
        label = f"{ref['name']}-{ref['time']}"
        for _ in range(repeat):
            start = perf_counter()
            out = kernel.solve(ref["amounts"], ref["time"], h, tolerance)
            elapsed = (perf_counter() - start) * 1000
            if ref["time"] == 480:
                times.append(elapsed)
        row, _ = compare(ref, out, selection)
        rows[label] = {**row, "ms": elapsed}
        if selection == "full":
            requests.append(
                {
                    "settings": None,
                    "control": [np.roll(out.density, 1).tolist()],
                    "x": ref["probes"].tolist(),
                }
            )
    if requests:
        # Check the actual viewer at every probe, not only a Python reimplementation.
        for ref, request, response in zip(refs, requests, javascript(requests), strict=True):
            d = np.roll(request["control"][0], -1)
            pred, _ = sample_response(model().log_h, d, ref["probes"], "full")
            np.testing.assert_allclose(response[0]["probes"], pred[36:], rtol=0, atol=2e-14)
    maximum = {
        k: max(row[k] for row in rows.values())
        for k in next(iter(rows.values()))
        if k != "worst_index"
    }
    return {
        "build": kernel.metadata,
        "workspace_bytes": kernel.size,
        "max_step": h,
        "tolerance": tolerance,
        "exposure_selection": selection,
        "curves": len(rows),
        "points": 176 * len(rows),
        "accepted_numerically": maximum["combined_pct"] < 1,
        "max": maximum,
        "clip_mismatches": sum(row["clip_mismatches"] for row in rows.values()),
        "worst": max(rows, key=lambda k: rows[k]["combined_pct"]),
        "time_480_ms": {
            "n": len(times),
            "median": float(np.median(times)),
            "p95": float(np.percentile(times, 95)),
            "worst": max(times),
        },
        "curves_by_case": rows,
    }


def sanitize(directory):
    exe = directory / "strip_stress"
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
            "-ffp-contract=off",
            "-I",
            ROOT / "phone",
            "-I",
            directory,
            ROOT / "phone/chemistry.c",
            ROOT / "phone/strip.c",
            ROOT / "tests/mobile/strip_stress.c",
            "-lm",
            "-o",
            exe,
        ],
        check=True,
    )
    subprocess.run([exe], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--collect", action="store_true")
    parser.add_argument("--sanitize", action="store_true")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--refined", type=Path)
    parser.add_argument("--only", nargs="+")
    parser.add_argument("--repeat", type=int, default=1)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.collect:
        controls(args.directory, "development", args.workers)
    refined = json.loads(args.refined.read_text()) if args.refined else None
    refs = list(read_controls(args.directory, "development", refined))
    data = {"model": model().metadata(), "variants": {}}
    with TemporaryDirectory() as root:
        kernels = {}
        for name, mesh, h, mode in variants():
            if args.only and name not in args.only:
                continue
            if mesh not in kernels:
                kernels[mesh] = Native(Path(root) / name, model(), mesh)
            if name == "portable" and args.sanitize:
                sanitize(Path(root) / name)
            report = score(kernels[mesh], refs, h, mode, repeat=args.repeat)
            data["variants"][name] = report
            print(name, report["max"]["combined_pct"], report["time_480_ms"], flush=True)
            args.out.write_text(json.dumps(data, allow_nan=False, indent=2) + "\n")
    if "portable" in data["variants"] and not data["variants"]["portable"]["accepted_numerically"]:
        raise ValueError("portable combination exceeds strict unclipped budget")
    if args.only and set(args.only) != set(data["variants"]):
        raise ValueError("unknown variant")


if __name__ == "__main__":
    main()
