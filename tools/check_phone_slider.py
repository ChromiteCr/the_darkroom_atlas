"""Compare every 480 s slider result to a fresh weighted D1 strip and probes."""

import argparse
import json
from pathlib import Path

import numpy as np

from tools.build_phone import MOBILE
from tools.check_phone_editor import (
    check_plan,
    controls,
    display_codes,
    references,
    score,
    summarize,
    timings,
    verify_cases,
)
from tools.phone_photo_reference import current_viewer, levels, sha

# Selected after the v2 solver freeze. No runtime code reads this test plan.
SEED = 2918506659


def plan():
    check_plan()
    pairs = {f"met-{i}": [i / 200, 0] for i in range(300, 501)}
    pairs.update({f"br-{i}": [1.625, i / 1000] for i in range(1, 251)})
    return {"seed": SEED, "metol_kbr_g_per_l": pairs}


def trace(group, pairs, records, images):
    """Recount every revision, including one already superseded before paint."""
    met = group["axis"] == "met"
    keys = (
        [k for k in pairs if k.startswith("met-")]
        if met
        else ["met-325", *(k for k in pairs if k.startswith("br-"))]
    )
    rows = group["rows"]
    if [r["key"] for r in rows] != keys:
        raise ValueError("missing or reordered slider events")
    start = rows[0]["start"]
    elapsed = group["elapsed"]
    previous = strict_previous = images[keys[-1]]
    completed = stored = changed = 0
    overlaps = settled = 0
    frames, requested, workers, ready, callback, after = [], [], [], [], [], []
    for i, r in enumerate(rows):
        key = r["key"]
        if (
            r["id"] != rows[0]["id"] + i
            or [r["met"], r["br"]] != pairs[key]
            or not 0 <= r["start"] - start < elapsed
        ):
            raise ValueError("stale slider request")
        requested.append(r["start"])
        if "checksum" in r:
            if (
                r["checksum"] != records[key, 480]["checksum"]
                or not 0 <= r["workerMs"] <= r["readyMs"] + 1
            ):
                raise ValueError("record changed between sweeps")
            completed += 1
            workers.append(r["workerMs"])
        if "frameMs" not in r:
            if any(k in r for k in ("stored", "coarse", "rafMs")):
                raise ValueError("changed image without a frame")
            continue
        if (
            "checksum" not in r
            or not 0 <= r["readyMs"] <= r["rafMs"] <= r["frameMs"]
            or (i + 1 < len(rows) and r["start"] + r["rafMs"] > rows[i + 1]["start"] + 1e-6)
            or r["start"] - start + r["frameMs"] > elapsed + 1e-6
        ):
            raise ValueError("frame without completed result")
        ready.append(r["readyMs"])
        callback.append(r["rafMs"])
        after.append(r["frameMs"] - r["rafMs"])
        frames.append(r["frameMs"])
        current = images[key]
        delta = [not np.array_equal(a, b) for a, b in zip(previous, current, strict=True)]
        if [r["stored"], r["coarse"]] != delta:
            raise ValueError("miscounted change in display codes")
        previous = current
        stored += int(delta[0])
        changed += int(all(delta))
        # At timer rates the next input can run between the animation
        # callback and its follow-up task. Keep its latency and report a
        # second count using only demonstrably non-overlapping frames.
        if group["hz"] and i + 1 < len(rows) and r["start"] + r["frameMs"] >= rows[i + 1]["start"]:
            overlaps += 1
        else:
            settled += int(
                all(not np.array_equal(a, b) for a, b in zip(strict_previous, current, strict=True))
            )
            strict_previous = current
    cancelled = group["cancelled"]
    if (
        np.any(np.diff(requested) < 0)
        or not 0 <= cancelled == len(keys) - completed
        or not 0 <= group["discarded"]
        or "frameMs" not in rows[-1]
        or (not group["hz"] and len(frames) != len(keys))
        or group["preview"]
        != {"error": 0, "revision": rows[-1]["id"], "w": 1100, "h": 825, "storage": "rgba16f"}
    ):
        raise ValueError("incomplete slider replay")
    return {
        "sent": len(keys),
        "completed": completed,
        "cancelled": cancelled,
        "superseded": completed - len(frames),
        "discarded": group["discarded"],
        "opportunities": len(frames),
        "changed16f": stored,
        "changedBoth": changed,
        "elapsed_ms": elapsed,
        "fps": 1000 * changed / elapsed,
        "overlapping_tasks": overlaps,
        "nonoverlap_changes": settled,
        "nonoverlap_fps": 1000 * settled / elapsed,
        "slowest": max((r for r in rows if "frameMs" in r), key=lambda row: row["frameMs"]),
        "ready_ms": timings(ready),
        "callback_ms": timings(callback),
        "after_callback_ms": timings(after),
        "frame_ms": timings(frames),
        "worker_ms": timings(workers),
        "input_interval_ms": timings(np.diff(requested)),
    }


def evaluate(args, selection, scores):
    viewer_hash = sha(current_viewer(args.viewer))
    source_hash = sha(args.source.read_bytes())
    identity = check_plan()["files"]["phone.json"]
    pairs = selection["metol_kbr_g_per_l"]
    report = {
        "manifestSha256": identity,
        "sourceSha256": source_hash,
        "editorSha256": viewer_hash,
        "seed": SEED,
        "numerical": summarize(scores, examples=("met-325", "br-250")),
    }
    previous = None
    for backend in ("cpu", "webgl"):
        raw = (args.browser / f"{backend}-slider.json").read_bytes()
        data = json.loads(raw)
        if (
            data["editorSha256"] != viewer_hash
            or data["sourceSha256"] != source_hash
            or data["backend"] != backend
            or data["compositor"] != "swiftshader"
            or data["moduleName"] != "strip-simd.wasm"
            or data["requests"] != ["https://offline.invalid/viewer"]
        ):
            raise ValueError("wrong viewer, photo, device path or connection")
        records = verify_cases(data["records"], scores, identity, data["moduleName"])
        if previous is None:
            images = display_codes(levels(args.source), records)
            previous = records
        elif previous != records:
            raise ValueError("inconsistent slider records")
        groups = data["groups"]
        expected = [(axis, hz) for axis in ("met", "br") for hz in (0, 30, 40, 60)]
        if [(g["axis"], g["hz"]) for g in groups] != expected:
            raise ValueError("missing cadence")
        report[backend] = {
            "chromium": data["chromium"],
            "traceSha256": sha(raw),
            "groups": {
                f"{a}-{h or 'serial'}": trace(g, pairs, records, images)
                for g, (a, h) in zip(groups, expected, strict=True)
            },
        }
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--collect", action="store_true")
    parser.add_argument("--viewer", type=Path)
    parser.add_argument("--source", type=Path)
    parser.add_argument("--browser", type=Path)
    args = parser.parse_args()
    selection = plan()
    if args.collect:
        controls(args.directory, selection, args.workers)
        return
    if not all((args.source, args.viewer, args.browser)):
        parser.error("supply --viewer, --source and --browser")
    # D1 collects the standard four snapshots. Only 480 s is requested here.
    refs = {k: v for k, v in references(args.directory, selection) if k[1] == 480}
    scores = score(refs, json.loads((MOBILE / "phone.json").read_bytes()))
    print(json.dumps(evaluate(args, selection, scores), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
