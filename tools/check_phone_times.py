"""Check both numerical attempts at all four times for the two slider sweeps.

Use the slider collector to produce the controls. This is a separate stress
test. Do not use the errors or clipping decisions to calibrate the screen.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from darkroom_atlas.readout.scan import scan_inversion
from tools.build_phone import MOBILE
from tools.check_phone_editor import chosen, controls, references, score, summarize
from tools.check_phone_slider import plan
from tools.check_phone_strip import sample_response
from tools.mobile_reference import TIMES
from tools.phone_photo_reference import PLAN, sha

THIRD_DRAW = "2e85d6d4cb83b0c3361f8da7c55fe58c3f5205a94b03c0a1cf5ac48305e9fcc9"


def third_draw():
    raw = PLAN.with_name("editor-draw-v3.json").read_bytes()
    if sha(raw) != THIRD_DRAW:
        raise ValueError("changed third regression draw")
    return json.loads(raw)


def audit(key, pair, ref, meta):
    """Keep each selected mismatch, even beyond the viewer's available EVs."""
    name, seconds = key
    row = chosen(pair)
    if row is None:
        return {"draft": True, "invalid": seconds == 480}
    stats = row["stats"]
    if not stats["clip_mismatches"] and stats["combined_pct"] <= row["estimate"] < 1:
        return {"draft": False, "invalid": False}
    log_h = np.asarray(meta["logH"])
    pred, _ = sample_response(log_h, np.roll(row["curve"], -1), ref["probes"], "full")
    expected = scan_inversion(ref["scan"], meta["base"])
    estimated = scan_inversion(pred, meta["base"])
    locations = np.r_[log_h, -np.inf, ref["probes"]]
    errors = [
        {
            "index": int(i),
            "logH": float(locations[i]) if np.isfinite(locations[i]) else None,
            "referenceY": float(expected[i]),
            "solverY": float(estimated[i]),
        }
        for i in np.flatnonzero((expected >= 1) != (estimated >= 1))
    ]
    if len(errors) != stats["clip_mismatches"]:
        raise ValueError("clipping audit disagrees with comparison")
    return {
        "draft": False,
        "invalid": True,
        "case": name,
        "seconds": seconds,
        "refined": row["refined"],
        "estimatePct": row["estimate"],
        "measuredPct": stats["combined_pct"],
        "clipping": errors,
    }


def assess(directory, selection):
    data = (MOBILE / "phone.json").read_bytes()
    manifest = json.loads(data)
    by_time = {str(t): {"drafts": [], "shown": 0, "max_pct": None} for t in TIMES}
    failures = []
    scores = {}
    pairs = list(selection["metol_kbr_g_per_l"].items())
    for start in range(0, len(pairs), 24):
        subset = {**selection, "metol_kbr_g_per_l": dict(pairs[start : start + 24])}
        refs = dict(references(directory, subset))
        batch = score(refs, manifest)
        for key, pair in batch.items():
            row = audit(key, pair, refs[key], manifest["model"])
            name, seconds = key
            counts = by_time[str(seconds)]
            if row["invalid"]:
                failures.append({**row, "case": name, "seconds": seconds})
            if row["draft"]:
                counts["drafts"].append(name)
            else:
                counts["shown"] += 1
                error = chosen(pair)["stats"]["combined_pct"]
                counts["max_pct"] = max(counts["max_pct"] or 0, error)
            # Retain just the information required by summarize.
            scores[key] = [
                {k: attempt[k] for k in ("stats", "accepted", "refined")} for attempt in pair
            ]
    if len(scores) != 4 * len(pairs):
        raise ValueError("missing time or curve")
    return {
        "manifestSha256": sha(data),
        "seed": selection["seed"],
        "pairs": len(pairs),
        "status": "rejected" if failures else "passed",
        "exceptions": failures,
        "by_time": by_time,
        "numerical": summarize(scores, examples=()),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("--regression-v3", action="store_true", help="use the third joint draw")
    p.add_argument("--collect", action="store_true")
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    selection = third_draw() if args.regression_v3 else plan()
    if args.collect:
        controls(args.directory, selection, args.workers)
        raise SystemExit(0)
    report = assess(args.directory, selection)
    if args.regression_v3:
        report["regressionDrawSha256"] = THIRD_DRAW
    print(json.dumps(report, indent=2, allow_nan=False))
    if report["exceptions"]:
        raise SystemExit(1)
