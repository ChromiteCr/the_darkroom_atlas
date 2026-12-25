"""Build and check the complete, offline, calibrated experimental Wasm bundle.

The Zig toolchain is needed only at rebuild time. Never regenerate checksums
in isolation. A changed kernel or table needs new D1 comparisons.
"""

import argparse
import hashlib
import json
import os
import subprocess
import tempfile
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.interpolate import PchipInterpolator

from darkroom_atlas.mobile.response import TABLE
from darkroom_atlas.readout.scan import SCAN_D_REF, SCAN_G_REF, SCAN_Y_REF, scan_inversion
from darkroom_atlas.validate.sensitometer import POST_STEPS
from tools.check_exposure import javascript, relative
from tools.check_phone_strip import compare, controls, read_controls
from tools.mobile_reference import model
from tools.phone_film import MAX_STEP, PORTABLE, REFINED_STEP, TOLERANCE, film_header
from tools.phone_model import RECIPE, ROOT, SOURCE, header
from tools.phone_strip import ERRORS, SOURCES, STATISTICS, Native, Result
from tools.profile_phone_strip import PLAN

MOBILE = TABLE.parent
RECEIPT = PLAN.with_name("wasm-gate-v3.json")
INPUTS = SOURCE / "fixed-film.json"
ABI = ("strip_inputs", "strip_begin", "strip_advance", "strip_consumption", "strip_result")
ZIG = "0.14.1"
MODULES = {"strip.wasm": (), "strip-simd.wasm": ("-msimd128",)}
FLAGS = (
    "-target",
    "wasm32-wasi",
    "-mexec-model=reactor",
    "-DATLAS_WASM",
    "-std=c11",
    "-O3",
    "-fno-fast-math",
    "-ffp-contract=off",
    "-Wall",
    "-Wextra",
    "-Werror",
    "-Wl,--strip-all",
    "-Wl,-z,stack-size=131072",
    *(f"-Wl,--export={name}" for name in ABI),
)


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def encode(data):
    return (
        json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()


def compile_modules(directory, solver, *, native=False):
    zig = os.environ.get("ATLAS_ZIG", "zig")
    if subprocess.check_output([zig, "version"], text=True).strip() != ZIG:
        raise ValueError(f"expected Zig {ZIG}")
    snapshot = directory / INPUTS.name
    if native:
        generated, geometry = film_header(solver, PORTABLE, capture=snapshot)
    else:
        snapshot.write_bytes(INPUTS.read_bytes())
        generated, geometry = film_header(solver, PORTABLE, frozen=snapshot.read_bytes())
    (directory / "film.h").write_text(generated, encoding="utf-8", newline="\n")
    (directory / "model.h").write_text(header(solver), encoding="utf-8", newline="\n")
    for name, extra in MODULES.items():
        subprocess.run(
            [
                zig,
                "cc",
                *FLAGS,
                *extra,
                "-I",
                directory,
                *(SOURCE / path for path in SOURCES),
                "-o",
                directory / name,
            ],
            check=True,
        )
    return geometry


def initial_gate(meta):
    """Fix the supported exposure interval and scan before fitting any limits."""
    max_exposure = 10 / 400 * 2**3 / 0.18
    cover = next(i + 1 for i, x in enumerate(meta["logH"]) if 10**x >= max_exposure)
    return {
        "version": 2,
        "highlights": {
            "maxExposure": max_exposure,
            "cover": cover,  # index in the exported curve including fog
            "grey": SCAN_Y_REF,
            "base": meta["base"] + SCAN_D_REF,
            "gradient": SCAN_G_REF,
        },
    }


def highlight_safe(curve, meta):
    """Independent implementation of the 1% white guard on both attempts."""
    full = scan_inversion(np.asarray(curve), meta["base"])
    cover = initial_gate(meta)["highlights"]["cover"]
    return bool(
        np.all(np.isfinite(full) & (full > 0))
        and np.all(full[: cover + 1] < 0.99)
        and np.all((full < 0.99) | (full > 1.01))
    )


def describe(directory, solver, geometry):
    table = json.loads(TABLE.read_bytes())
    meta = solver.metadata()
    if solver.exposure_source != "frozen" or any(table.get(k) != v for k, v in meta.items()):
        raise ValueError("model mismatch, regenerate trix.json with tools/build_mobile.py first")
    if geometry["exposureHash"] != meta["exposureHash"]:
        raise ValueError("worker must use the very same optical inputs")
    files = {
        p.name: sha256(p.read_bytes())
        for p in (
            TABLE,
            MOBILE / "tone.js",
            MOBILE / "local.js",
            MOBILE / "worker.js",
            *(directory / name for name in MODULES),
        )
    }
    sources = [SOURCE / x for x in (*SOURCES, "chemistry.h", "strip.h", "moments.h")]
    sources.extend(
        [
            ROOT / "tools" / x
            for x in ("phone_model.py", "phone_film.py", "build_phone.py", "wasm_strips.cjs")
        ]
    )
    return {
        "version": 2,
        "engine": "finite-strip-sbdf2-v3",
        "model": meta,
        "geometry": geometry,
        "fixedFilmSha256": sha256((directory / INPUTS.name).read_bytes()),
        "files": files,
        "ingredients": list(RECIPE),
        "statistics": list(STATISTICS),
        "errors": list(ERRORS),
        "compiler": {"zig": ZIG, "flags": {k: [*FLAGS, *v] for k, v in MODULES.items()}},
        "sourceSha256": {p.relative_to(ROOT).as_posix(): sha256(p.read_bytes()) for p in sources},
        "headerSha256": {k: sha256((directory / k).read_bytes()) for k in ("film.h", "model.h")},
        "planSha256": sha256(PLAN.read_bytes()),
        "precision": "binary64",
        "timeCaps": [MAX_STEP, REFINED_STEP],
        "tolerance": TOLERANCE,
        "seed": None,
        "scanGradient": SCAN_G_REF,
        "process": {
            "loadCm2": [1] * 36,
            "post": [[bath, seconds] for _, bath, seconds in POST_STEPS],
        },
        "gate": initial_gate(meta),
    }


def run_wasm(wasm, manifest, jobs):
    result = subprocess.run(
        ["node", ROOT / "tools/wasm_strips.cjs"],
        input=encode(
            {
                "worker": str(MOBILE / "worker.js"),
                "wasm": str(wasm),
                "moduleName": wasm.name,
                "manifest": manifest,
                "jobs": jobs,
            }
        ),
        check=True,
        stdout=subprocess.PIPE,
    )
    return json.loads(result.stdout)


def matched_wasm(directory, manifest, jobs):
    """Require both modules to agree bit for bit on every complete response."""
    scalar, paired = [run_wasm(directory / name, manifest, jobs) for name in MODULES]
    for a, b, job in zip(scalar["results"], paired["results"], jobs, strict=True):
        if {k: v for k, v in a.items() if k != "ms"} != {k: v for k, v in b.items() if k != "ms"}:
            raise ValueError(f"inconsistent Wasm results at {job}")
        a["simd_ms"] = b["ms"]
    scalar["simd_memory"] = paired["memory"]
    return scalar


def leave_one_out(x, d):
    errors = []
    for i in range(1, len(x) - 1):
        keep = np.arange(len(x)) != i
        value = PchipInterpolator(x[keep], d[keep])(x[i])
        errors.append(float(relative(value - d[i])))
    return max(errors)


def fit(rows):
    # Versioned in docs/research/d1.5/numerical-gate.md before evaluation.
    return {
        "maxPct": max(r["combined_pct"] for r in rows),
        "maxRatio": max(r["combined_pct"] / r["indicator"] for r in rows),
        "maxIndicator": max(r["indicator"] for r in rows),
        "maxConsumption": max(r["depletion"] for r in rows),
    }


def evaluate(directory, controls_dir, manifest, split):
    refs = list(read_controls(controls_dir, split))
    native = Native(directory, model(), frozen=(directory / INPUTS.name).read_bytes())
    jobs = []
    for ref in refs:
        for refined in (False, True):
            jobs.append(
                {
                    "vector": [ref["amounts"].get(key, 0) for key in RECIPE],
                    "seconds": ref["time"],
                    "refined": refined,
                }
            )
    response = matched_wasm(directory, manifest, jobs)
    report = {
        "primary": [],
        "refined": [],
        "memory": response["memory"],
        "simd_memory": response["simd_memory"],
    }
    requests, predictions = [], []
    for n, (job, result) in enumerate(zip(jobs, response["results"], strict=True)):
        ref = refs[n // 2]
        out = Result.from_buffer_copy(np.array(result["values"], dtype=np.float64))
        out.validate()
        oracle = native.solve(
            ref["amounts"], ref["time"], manifest["timeCaps"][int(job["refined"])]
        )
        delta = np.max(abs(np.asarray(out.density) - oracle.density))
        np.testing.assert_allclose(out.density, oracle.density, atol=2e-12, rtol=0)
        np.testing.assert_allclose(out.bulk, oracle.bulk, atol=2e-12, rtol=0)
        np.testing.assert_allclose(out.silver, oracle.silver, atol=2e-12, rtol=0)
        row, prediction = compare(ref, out)
        error = leave_one_out(model().log_h, np.asarray(out.density)[:35])
        np.testing.assert_allclose(result["exposurePct"], error, atol=2e-12, rtol=0)
        requests.append(
            {
                "settings": None,
                "control": [np.roll(out.density, 1).tolist()],
                "x": ref["probes"].tolist(),
            }
        )
        predictions.append(prediction[36:])
        row.update(
            name=ref["name"],
            seconds=ref["time"],
            indicator=result["indicator"],
            leave_out_pct=error,
            ms=result["ms"],
            simd_ms=result["simd_ms"],
            native_delta_D=float(delta),
        )
        if "accepted" in result:
            safe = highlight_safe(np.roll(out.density, 1), manifest["model"])
            if result["highlightSafe"] != safe or (
                result["accepted"] and (not safe or row["clip_mismatches"])
            ):
                raise ValueError("inconsistent or unsafe clipping decision")
            row.update(
                accepted=result["accepted"], estimate_pct=result["estimatePct"], highlight_safe=safe
            )
        if not row["combined_pct"] < 1:
            raise ValueError(f"unclipped numerical budget exceeded: {row}")
        report["refined" if job["refined"] else "primary"].append(row)
    for pred, resp in zip(predictions, javascript(requests), strict=True):
        np.testing.assert_allclose(resp[0]["probes"], pred, atol=2e-14, rtol=0)
    return report


def evidence(manifest, training):
    # The repository records per-curve errors, outside the application.
    # Only aggregates and their provenance enter the worker manifest.
    cols = ("name", "seconds", "combined_pct", "indicator", "depletion")
    receipt = {
        "version": 1,
        "build": sha256(encode(manifest)),
        "columns": cols,
        **{
            mode: [[row[k] for k in cols] for row in training[mode]]
            for mode in ("primary", "refined")
        },
    }
    return encode(receipt)


def derive_gate(manifest, raw):
    receipt = json.loads(raw)
    if receipt["version"] != 1 or receipt["build"] != sha256(encode(manifest)):
        raise ValueError("stale calibration, regenerate on the matching build")
    initial = initial_gate(manifest["model"])
    if manifest["gate"] != initial:
        raise ValueError("invalid highlight rule")
    gate = {**initial, "evidenceSha256": sha256(raw)}
    fixed = json.loads(PLAN.read_bytes())["simulation_only"]
    expected = {
        (f"estimator-{i}", seconds)
        for i in range(len(fixed["numerical_estimator_metol_kbr"]))
        for seconds in manifest["model"]["times"]
    }
    for mode in ("primary", "refined"):
        rows = [dict(zip(receipt["columns"], row, strict=True)) for row in receipt[mode]]
        if (
            len(rows) != len(expected)
            or {(r["name"], r["seconds"]) for r in rows} != expected
            or not all(
                0 <= r["combined_pct"] < 1
                and 0 < r["indicator"] < np.inf
                and 0 < r["depletion"] <= 0.5
                for r in rows
            )
        ):
            raise ValueError("incomplete or out-of-budget calibration")
        gate[mode] = fit(rows)
    return gate


def atomic(path, data):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        f.write(data)
        temp = Path(f.name)
    temp.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--check",
        action="store_true",
        help="rebuild and byte-compare with the existing calibrated assets",
    )
    group.add_argument(
        "--calibrate", type=Path, help="collect D1 controls, fit the gate and rebuild assets"
    )
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument(
        "--native-film",
        action="store_true",
        help="regenerate latent inputs and geometry during calibration",
    )
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    if args.native_film and not args.calibrate:
        parser.error("--native-film needs fresh calibration")
    started = perf_counter()
    manifest_file = MOBILE / "phone.json"
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        geometry = compile_modules(directory, model(), native=args.native_film)
        manifest = describe(directory, model(), geometry)
        if args.check:
            manifest["gate"] = derive_gate(manifest, RECEIPT.read_bytes())
            if (
                not all(k in manifest["gate"] for k in ("primary", "refined"))
                or encode(manifest) != manifest_file.read_bytes()
                or any(
                    (directory / name).read_bytes() != (MOBILE / name).read_bytes()
                    for name in MODULES
                )
            ):
                raise ValueError("build mismatch, recalibrate and regenerate the matched asset set")
        else:
            if not args.report:
                parser.error("--calibrate requires --report to archive measurements")
            for split in ("estimator", "development"):
                controls(args.calibrate, split, args.workers)
            training = evaluate(directory, args.calibrate, manifest, "estimator")
            raw = evidence(manifest, training)
            manifest["gate"] = derive_gate(manifest, raw)
            report = {
                "model": manifest["model"],
                "gate": manifest["gate"],
                "wasmSha256": {name: manifest["files"][name] for name in MODULES},
            }
            for split in ("estimator", "development"):
                report[split] = evaluate(directory, args.calibrate, manifest, split)
                for label in ("primary", "refined"):
                    rows = report[split][label]
                    if any(r["accepted"] and r["combined_pct"] > r["estimate_pct"] for r in rows):
                        raise ValueError("observed error exceeds the accepted screening estimate")
            args.report.parent.mkdir(exist_ok=True, parents=True)
            atomic(args.report, encode(report))
            if args.native_film:
                atomic(INPUTS, (directory / INPUTS.name).read_bytes())
            atomic(RECEIPT, raw)
            for name in MODULES:
                atomic(MOBILE / name, (directory / name).read_bytes())
            atomic(manifest_file, encode(manifest))
        print(
            json.dumps(
                {
                    "wasm": {name: manifest["files"][name] for name in MODULES},
                    "bytes": {name: (directory / name).stat().st_size for name in MODULES},
                    "identity": sha256(encode(manifest)),
                    "gate": manifest["gate"],
                    "seconds": perf_counter() - started,
                },
                indent=2,
            )
        )


if __name__ == "__main__":
    main()
