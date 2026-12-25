"""Compare the shipped JS implementation with independent, zero-weight D1 probes."""

import argparse
import hashlib
import json
import subprocess
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

from darkroom_atlas.mobile.response import TABLE, TIMES
from darkroom_atlas.readout.scan import SCAN_G_REF, scan_inversion
from tools.mobile_reference import cases, model, probes


def javascript(requests):
    script = (
        'const {table, requests} = JSON.parse(require("fs").readFileSync(0,"utf8"));\n'
        + TABLE.with_name("tone.js").read_text()
        + """
        const output = requests.map(({settings,control,x}) => control.map((d,time) => {
          const curve = settings ? response({...settings,time}).curve : d;
          const predict = exposureDensity(curve);
          return {curve, probes:x.map(v=>predict(10**v))};
        }));
        process.stdout.write(JSON.stringify(output));
        """
    )
    payload = json.dumps({"table": json.loads(TABLE.read_bytes()), "requests": requests})
    proc = subprocess.run(
        ["node", "-e", script], text=True, input=payload, stdout=subprocess.PIPE, check=True
    )
    return json.loads(proc.stdout)


def relative(delta):
    return 100 * np.abs(10 ** (delta / SCAN_G_REF) - 1)


def metrics(x, q, d, probes, curve, estimates, base):
    """Monotonicity, slope, speed and clip tests include the independent probes."""
    low = q < x[0]
    cubic = PchipInterpolator(x, curve[1:], extrapolate=False)
    oracle = cubic(q)
    oracle[low] = curve[0] + (curve[1] - curve[0]) * 10 ** (q[low] - x[0])
    np.testing.assert_allclose(estimates, oracle, atol=2e-14, rtol=0)
    linear = np.interp(q, x, d[1:])
    linear[low] = d[0] + (d[1] - d[0]) * 10 ** (q[low] - x[0])
    # Bounds at both neighbors catch overshoot, even on a plateau.
    right = np.searchsorted(x, q) + 1
    if np.any((estimates > curve[right]) | (estimates < curve[right - 1])):
        raise ValueError("PCHIP overshoot")
    order = np.argsort(np.r_[x, q])
    dots = np.r_[x, q][order]
    ref = np.r_[d[1:], probes][order]
    pred = np.r_[curve[1:], estimates][order]
    for values, fog in ((ref, d[0]), (pred, curve[0])):
        if not np.all(np.diff(np.r_[fog, values]) >= 0) or not values[0] <= fog + 0.1 <= values[-1]:
            raise ValueError("reversal or missing speed point")
    error = relative(pred - ref)
    if not np.all(error < 1) or not relative(curve[0] - d[0]) < 1:
        raise ValueError("combined unclipped luminance budget exceeded")
    return {
        "linear_quarters_pct": relative(linear[:105] - probes[:105]).max(),
        "cubic_quarters_pct": relative(estimates[:105] - probes[:105]).max(),
        "independent_pct": relative(estimates[105:] - probes[105:]).max(),
        "unclipped_pct": max(error.max(), relative(curve[0] - d[0])),
        "toe_pct": error[dots < -2.5].max(),
        "shoulder_pct": error[dots > 0].max(),
        "max_delta_D": np.abs(pred - ref).max(),
        "fog_D": abs(d[0] - curve[0]),
        "speed_logH": abs(np.interp(0.1, pred - curve[0], dots) - np.interp(0.1, ref - d[0], dots)),
        "secant_D_per_logH": np.max(np.abs(np.diff(pred - ref) / np.diff(dots))),
        "clip_mismatches": int(
            np.count_nonzero((scan_inversion(ref, base) >= 1) != (scan_inversion(pred, base) >= 1))
        ),
        "clipped": int(np.count_nonzero(scan_inversion(ref, base) >= 1)),
    }


def check(directory, seed=150305):
    requests, inputs, names = [], [], []
    solver = model()
    metadata = solver.metadata()
    for name, edits in cases():
        with np.load(directory / f"{name}.npz") as data:
            info = json.loads(str(data["metadata"]))
            amounts = solver.editor.prepare(edits, volume_l=3.785).amounts
            if info["model"] != metadata or info["amounts"] != amounts:
                raise ValueError(f"stale reference {name}")
            np.testing.assert_array_equal(data["weights"], np.r_[np.ones(36) / 36, np.zeros(140)])
            control = data["control_scan"][:, [35, *range(35)]]
            q = info["probes"]
            np.testing.assert_array_equal(q, probes(solver.log_h, seed))
            if len(q) != 140 or len(set(q)) != len(q):
                raise ValueError("unexpected probe grid")
            settings = None
            if name.startswith("grid"):
                settings = {
                    "mode": "grid",
                    "met": amounts["metol-sulfate"],
                    "hq": amounts["hydroquinone"],
                }
            elif name in ("off", "off-m", "kbr"):
                settings = {"mode": name}
            requests.append({"settings": settings, "control": control.tolist(), "x": q})
            inputs.append((np.asarray(q), control, data["scan"][:, 36:]))
            names.append(name)
    return {
        "model": metadata,
        "seed": seed,
        "table_sha256": hashlib.sha256(TABLE.read_bytes()).hexdigest(),
        "exposure_only": score(solver, names, inputs, [{**r, "settings": None} for r in requests]),
        "with_recipe_interpolation": score(solver, names, inputs, requests),
    }


def score(solver, names, inputs, requests):
    results = {}
    for name, (q, ds, ps), output in zip(names, inputs, javascript(requests), strict=True):
        results[name] = {
            str(time): metrics(
                solver.log_h,
                q,
                d,
                probes,
                np.array(out["curve"]),
                np.array(out["probes"]),
                solver.base,
            )
            for time, d, probes, out in zip(TIMES, ds, ps, output, strict=True)
        }
    all_rows = [row for group in results.values() for row in group.values()]
    maxima = {k: max(row[k] for row in all_rows) for k in all_rows[0]}
    return {
        "maximum": maxima,
        "curves": len(all_rows),
        "clipped": sum(r["clipped"] for r in all_rows),
        "clip_mismatches": sum(r["clip_mismatches"] for r in all_rows),
        "by_recipe": results,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--seed", type=int, default=150305)
    args = parser.parse_args()
    print(json.dumps(check(args.directory, args.seed), allow_nan=False, indent=2))
