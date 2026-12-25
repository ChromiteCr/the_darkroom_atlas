"""Check phase timings on development pairs and supplementary browser runs.

The original viewer is fixed by its published SHA. Compare all supplementary
runs to an already checked main replay. Neither the worker-only diagnostic
nor the software-compositor timing replaces the ordinary frame counts.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from tools.check_phone_editor import benchmark, check_plan, check_workload, display_codes
from tools.phone_photo_reference import PLAN, levels, sha

URL = "https://offline.invalid/viewer"
VIEW = ("other", "worker", "lookup", "display", "plot", "frame", "total")
STILL = ("worker", "total")


def phases(rows, keys):
    if len(rows) != 45 + (9 if keys == VIEW else 0):
        raise ValueError("incomplete development sequence")
    groups = {}
    for name, refined in (("cold", None), ("primary", False), ("refined", True)):
        if name == "cold" and keys == STILL:
            continue
        selected = [r for r in rows if (None if r.get("cold") else r["refined"]) is refined]
        if not selected:
            raise ValueError("missing stage")
        result = {"count": len(selected)}
        for key in keys:
            values = np.array([r[key] for r in selected])
            if not np.isfinite(values).all() or np.min(values) < (-1 if key == "other" else 0):
                raise ValueError("invalid phase timing")
            result[key] = np.percentile(values, [50, 95, 100]).tolist()
        groups[name] = result
    return groups


def profile(data, pairs):
    rows, stable = data["rows"], data["stable"]
    if (
        [r["cold"] for r in rows] != [True] * 9 + [False] * 45
        or [[r["met"], r["br"]] for r in rows] != pairs * 6
        or data["preview"]
        != {"revision": 56, "error": 0, "w": 1100, "h": 825, "storage": "rgba16f"}
    ):
        raise ValueError("changed development pairs, cold start, or preview")
    for i, row in enumerate(rows):
        first = rows[i % 9]
        if row["checksum"] != first["checksum"] or row["refined"] != first["refined"]:
            raise ValueError("profile changed a result")
        if i >= 9:
            item = stable[i - 9]
            if any(item[k] != row[k] for k in ("met", "br", "refined", "checksum")):
                raise ValueError("stationary result does not match the actual edit")
    result = {k: data[k] for k in ("compositor", "renderer", "cpu", "editorSha256", "chromium")}
    for key, runs, fields in (("ms", rows, VIEW), ("stationaryMs", stable, STILL)):
        groups = phases(runs, fields)
        for name, values in groups.items():
            for k, value in values.items():
                np.testing.assert_allclose(data[key][name][k], value, rtol=0, atol=1e-9)
        result[key] = groups
    return result


def match_benchmark(data, standard, folder, backend, interval):
    if data.get("records") != standard.get("records"):
        raise ValueError("different editor results or revisions")
    for run, prior in zip(data["saves"], standard["saves"], strict=True):
        for field in ("revision", "amounts", "seconds", "ev", "editing", "checksum", "sha256"):
            if run[field] != prior[field]:
                raise ValueError("save changed between browser configurations")
    for editing, name in ((False, "save"), (True, "editing")):
        saved = next(r for r in reversed(data["saves"]) if r["editing"] == editing)
        if sha((folder / f"{backend}-{name}.png").read_bytes()) != saved["sha256"]:
            raise ValueError("different PNG on disk")
    return {**benchmark(data, interval), "compositor": data["compositor"]}


def evaluate(args):
    inputs = json.loads(args.results.read_bytes())
    start = json.loads(PLAN.with_name("editor-results-v1.json").read_bytes())
    draw = check_plan()
    pairs = json.loads(PLAN.with_name("experiment-v1.json").read_bytes())["simulation_only"][
        "solver_development_metol_kbr"
    ]
    if (
        inputs["drawSha256"] != sha(PLAN.read_bytes())
        or inputs["solver"] != draw["solver"]
        or sha(args.source.read_bytes()) != inputs["sourceSha256"]
        or inputs["sourceSha256"] != start["sourceSha256"]
    ):
        raise ValueError("unmatched original, source, or draw")
    result = {"drawSha256": inputs["drawSha256"], "sourceSha256": inputs["sourceSha256"]}

    def read(folder, backend, kind, label):
        raw = (folder / f"{backend}-{kind}.json").read_bytes()
        data = json.loads(raw)
        old = label == "original"
        digest = start["editorSha256"] if old else inputs["editorSha256"]
        image = inputs[backend]["stress"] if label == "dense" else inputs
        if (
            data["editorSha256"] != digest
            or data["sourceSha256"] != image["sourceSha256"]
            or data["backend"] != backend
            or data.get("moduleName") != (None if old else "strip-simd.wasm")
            or data["compositor"] != ("disable-gpu" if label == "software" else "swiftshader")
            or data["chromium"] != inputs[backend]["chromium"]
            or data["requests"] != [URL]
        ):
            raise ValueError("unmatched profile or nonlocal request")
        return data, sha(raw)

    for backend in ("cpu", "webgl"):
        entries = result[backend] = {}
        for label in ("original", "profile", "software"):
            if label == "software" and backend == "webgl":
                continue
            data, digest = read(args.directory / label, backend, "profile", label)
            entries[label] = {"traceSha256": digest, **profile(data, pairs)}
        for label, base, interval in (("software", args.browser, 100), ("dense", args.noise, 20)):
            if label == "software" and backend == "webgl":
                continue
            folder = args.directory / label
            data, digest = read(folder, backend, "bench", label)
            standard, _ = read(base, backend, "bench", "dense" if label == "dense" else "profile")
            reference = inputs[backend] if label == "software" else inputs[backend]["stress"]
            if benchmark(standard)["timings"] != reference["timings"]:
                raise ValueError("timing reference changed")
            if label == "software":
                records = {(r["key"], r["time"]): r for r in standard["records"]}
                check_workload(
                    data,
                    list(draw["metol_kbr_g_per_l"]),
                    display_codes(levels(args.source), records, stock=True),
                    records,
                )
            checked = match_benchmark(data, standard, folder, backend, interval)
            entries[label + "_replay"] = {"traceSha256": digest, **checked}
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    for name in ("results", "browser", "noise", "source"):
        p.add_argument("--" + name, type=Path, required=True)
    print(json.dumps(evaluate(p.parse_args()), indent=2, allow_nan=False))
