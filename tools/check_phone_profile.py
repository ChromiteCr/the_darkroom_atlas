"""Check phase timings on development pairs and supplementary browser runs.

The original viewer is fixed by its published SHA. Compare all supplementary
runs to an already checked main replay. Neither the worker-only diagnostic
nor the software-compositor timing replaces the ordinary frame counts.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from tools.check_phone_editor import benchmark, check_plan, check_workload, display_codes, timings
from tools.phone_photo_reference import PLAN, current_viewer, levels, sha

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


def scheduling(data, reference):
    """Linux quota counters are group-wide and do not locate a particular stall."""
    group = data["scheduler"]
    limit = group["start"]["limit"]
    if any(mark["limit"] != limit for mark in group.values()):
        raise ValueError("CPU quota changed during diagnostic")
    rows = data["rows"]
    for row, prior in zip(rows, reference["rows"], strict=True):
        if row["checksum"] != prior["checksum"]:
            raise ValueError("scheduler diagnostic changed the computation")
    report = {"cpu_limit": limit}
    for key, begin, end in (("editor", "start", "stop"), ("stationary", "held", "last")):
        first, last = group[begin], group[end]
        elapsed = last["ms"] - first["ms"]
        counters = {
            k: last[k] - first[k]
            for k in ("usage_usec", "nr_periods", "nr_throttled", "throttled_usec")
        }
        if not 0 < elapsed < np.inf or min(counters.values()) < 0:
            raise ValueError("invalid scheduler counters")
        report[key] = {**counters, "elapsed_ms": elapsed}
    if data["backend"] == "webgl":
        if any(r["errorCheck"] > r["display"] + 1e-6 for r in rows):
            raise ValueError("GPU check outside the draw")
        report["gl_error_check_ms"] = timings([r["errorCheck"] for r in rows])
    return report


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
        or inputs["editorSha256"] != sha(current_viewer())
        or sha(args.source.read_bytes()) != inputs["sourceSha256"]
        or inputs["sourceSha256"] != start["sourceSha256"]
    ):
        raise ValueError("unmatched original, source, or draw")
    result = {"drawSha256": inputs["drawSha256"], "sourceSha256": inputs["sourceSha256"]}

    dense = {"dense": "stress", "dense-high": "high_bit_saves"}

    def read(folder, backend, kind, label):
        raw = (folder / f"{backend}-{kind}.json").read_bytes()
        data = json.loads(raw)
        old = label == "original"
        digest = start["editorSha256"] if old else inputs["editorSha256"]
        image = inputs[backend][dense[label]] if label in dense else inputs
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
            if args.scheduling and label != "original":
                folder = "quota" if label == "profile" else "quota-soft"
                diagnostic, digest = read(args.directory / folder, backend, "profile", label)
                entries[folder] = {
                    "traceSha256": digest,
                    **profile(diagnostic, pairs),
                    "scheduler": scheduling(diagnostic, data),
                }
        for label, base, interval in (
            ("software", args.browser, 100),
            ("dense", args.noise, 20),
            ("dense-high", args.high_saves, 20),
        ):
            if base is None or (label == "software" and backend == "webgl"):
                continue
            folder = args.directory / label
            data, digest = read(folder, backend, "bench", label)
            standard, _ = read(base, backend, "bench", label if label in dense else "profile")
            reference = inputs[backend][dense[label]] if label in dense else inputs[backend]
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
    p.add_argument("--scheduling", action="store_true", help="include Linux quota diagnostics")
    p.add_argument("--high-saves", type=Path, help="also check the dense RGB16 repeat")
    for name in ("results", "browser", "noise", "source"):
        p.add_argument("--" + name, type=Path, required=True)
    print(json.dumps(evaluate(p.parse_args()), indent=2, allow_nan=False))
