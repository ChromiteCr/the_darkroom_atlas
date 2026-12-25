"""Replay the full rejected second draw against the corrected worker.

Only the independent probe positions and recipe inputs are reused. A fresh
worker response is required at both caps. Changing the D1 model invalidates
the original direct measurements through the ordinary reference reader.
"""

import argparse
import json
from pathlib import Path

import numpy as np

from darkroom_atlas.readout.scan import scan_inversion
from tools.build_phone import MOBILE
from tools.check_phone_editor import chosen, controls, references, score, summarize
from tools.check_phone_strip import sample_response
from tools.mobile_reference import ROOT, model
from tools.phone_photo_reference import sha

ROOT_DOC = ROOT / "docs/research/d1.5"
DRAW = ROOT_DOC / "editor-draw-v2.json"
BEFORE = ROOT_DOC / "editor-rejection-v2.json"
DRAW_HASH = "f610eead814e7c6506ff8f6d38f51eadad92fead4643cb0408662cce5deb1fd2"


def prior():
    raw = DRAW.read_bytes()
    if sha(raw) != DRAW_HASH:
        raise ValueError("changed regression inputs")
    draw, failed = json.loads(raw), json.loads(BEFORE.read_bytes())
    old = (ROOT_DOC / "editor-errors-v2.json").read_bytes()
    if (
        failed["drawSha256"] != DRAW_HASH
        or failed["manifestSha256"] != draw["files"]["phone.json"]
        or failed["solver"] != draw["solver"]
        or failed["errorsSha256"] != sha(old)
        or failed["status"] != "rejected"
    ):
        raise ValueError("missing original failure evidence")
    return draw, failed


def evaluate(directory, draw, failed):
    data = (MOBILE / "phone.json").read_bytes()
    if sha(data) == failed["manifestSha256"]:
        raise ValueError("requires a new build")
    refs = dict(references(directory, draw))
    scores = score(refs, json.loads(data))
    if len(scores) != 392:
        raise ValueError("incomplete regression replay")
    for key, pair in scores.items():
        displayed = chosen(pair)
        if displayed is None:
            if key[1] == 480:
                raise ValueError(f"lost an eight-minute edit at {key}")
            continue
        stats = displayed["stats"]
        if stats["clip_mismatches"] or not stats["combined_pct"] <= displayed["estimate"] < 1:
            raise ValueError(f"unsafe selected result at {key}")
    changes = []
    s = model()
    for failure in failed["mismatches"]:
        key = (failure["case"], failure["seconds"])
        index = failure["index"]
        ref = refs[key]
        expected = float(scan_inversion(ref["scan"], s.base)[index])
        position = np.r_[s.log_h, -np.inf, ref["probes"]][index]
        if position != failure["logH"] or abs(expected - failure["referenceY"]) > 1e-10:
            raise ValueError("different regression exposure or reference")
        item = chosen(scores[key])
        measurement = {"case": key[0], "seconds": key[1], "index": index, "referenceY": expected}
        for stage, attempt in zip(("primary", "refined"), scores[key], strict=True):
            response, _ = sample_response(
                s.log_h, np.roll(attempt["curve"], -1), ref["probes"], "full"
            )
            measurement[stage] = float(scan_inversion(response, s.base)[index])
        measurement["action"] = (
            "draft" if item is None else ("refined" if item["refined"] else "primary")
        )
        changes.append(measurement)
    return {
        "regressionDrawSha256": DRAW_HASH,
        "manifestSha256": sha(data),
        "replayed": changes,
        "numerical": summarize(scores),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("--collect", action="store_true")
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    draw, failed = prior()
    if args.collect:
        controls(args.directory, draw, args.workers)
        return
    print(json.dumps(evaluate(args.directory, draw, failed), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
