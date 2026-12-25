"""Bound display and PNG error including quantization of linear input Y.

This is a desktop comparison of the shipped transfer against continuous,
independently evaluated local curves. It does not measure solver/film error.
"""

import argparse
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

from darkroom_atlas.readout.scan import SCAN_D_REF, SCAN_G_REF, SCAN_Y_REF
from tools.check_phone_editor import (
    MOBILE,
    check_plan,
    chosen,
    continuous_readout,
    decode,
    references,
    score,
    verify_cases,
)
from tools.phone_photo_reference import PLAN, current_viewer, sha

STOPS = tuple(i / 10 for i in range(-30, 31))
INPUTS = np.arange(65536)
# Alternating rounded input and half step. Handle black and white separately.
SAMPLES = np.arange(131071) / (2 * 65535)
OUTPUT = {
    "png16": decode(INPUTS, 65535),
    "rgba16f": decode((INPUTS / 65535).astype(np.float16), 1),
    "rgba8": decode(np.rint(INPUTS / 257), 255),
}


def javascript(curves, ev):
    # One exposure geometry per process. No test lookup is written to disk.
    source = (
        'const {table,scan,curves,ev}=JSON.parse(require("fs").readFileSync(0,"utf8"));\n'
        + (MOBILE / "tone.js").read_text()
        + """
        for (const curve of curves) {
          const bytes=Buffer.from(lookup(curve,ev).buffer);
          if (require("os").endianness()==="BE") bytes.swap16();
          process.stdout.write(bytes);
        }
        """
    )
    payload = {
        "table": json.loads((MOBILE / "trix.json").read_bytes()),
        "scan": {"density": SCAN_D_REF, "gradient": SCAN_G_REF, "grey": SCAN_Y_REF},
        "curves": curves,
        "ev": ev,
    }
    raw = subprocess.run(
        ["node", "-e", source],
        input=json.dumps(payload, allow_nan=False).encode(),
        stdout=subprocess.PIPE,
        check=True,
    ).stdout
    return np.frombuffer(raw, dtype="<u2").reshape(len(curves), 65536)


def envelope(record, actual):
    # Positive monotone PCHIP, linear fog and the monotone scan put each
    # continuous target between the values at the ends of the rounding bin.
    # For any fixed output Y, the maximum relative error over this interval
    # occurs at one of those endpoints. Include *both* sides of every tie.
    values = continuous_readout(record, SAMPLES)
    if (
        not np.all(np.isfinite(values))
        or values[0] <= 0
        or values[-1] >= 1
        or np.any(np.diff(values) < 0)
    ):
        raise ValueError("invalid or clipping continuous target")
    center = values[::2]
    encoded = np.where(center <= 0.0031308, 12.92 * center, 1.055 * center ** (1 / 2.4) - 0.055)
    expected = np.rint(65535 * encoded)
    np.testing.assert_array_equal(actual, expected)
    low = np.r_[center[0], values[1::2]]
    high = np.r_[values[1::2], center[-1]]
    worst = {}
    for name, image in [("input", center), *((k, y[actual]) for k, y in OUTPUT.items())]:
        # Avoid assuming the rounded output is inside the target interval.
        over, under = image / low - 1, 1 - image / high
        i, j = int(np.argmax(over)), int(np.argmax(under))
        if over[i] > under[j]:
            code, target, error, edge = i, low[i], over[i], -0.5
        else:
            code, target, error, edge = j, high[j], under[j], 0.5
        worst[name] = {
            "pct": float(100 * error),
            "code": code,
            "input_y": min(1, max(0, (code + edge) / 65535)),
            "target_y": float(target),
            "decoded_y": float(image[code]),
        }
    return worst


def check(refs, browser):
    plan = check_plan()
    manifest = json.loads((MOBILE / "phone.json").read_bytes())
    original = json.loads(PLAN.with_name("editor-results-v4.json").read_bytes())
    if original["editorSha256"] != sha(current_viewer()):
        raise ValueError("published report uses another editor")
    scores = score(dict(references(refs, plan)), manifest)
    identity = plan["files"]["phone.json"]
    for backend in ("cpu", "webgl"):
        run = json.loads((browser / f"{backend}-bench.json").read_bytes())
        if (
            run["editorSha256"] != original["editorSha256"]
            or run["sourceSha256"] != original["sourceSha256"]
            or run["backend"] != backend
            or run["requests"] != ["https://offline.invalid/viewer"]
            or run["moduleName"] != "strip-simd.wasm"
        ):
            raise ValueError("different viewer or photo")
        verify_cases(run["records"], scores, identity)
    entries = {k: row["curve"] for k, pair in scores.items() if (row := chosen(pair))}
    if (
        original["drawSha256"] != sha(PLAN.read_bytes())
        or len(entries) != original["numerical"]["shown"]["curves"]
    ):
        raise ValueError("unexpected numerical coverage")
    result = {
        "manifestSha256": identity,
        "editorSha256": original["editorSha256"],
        "drawSha256": original["drawSha256"],
        "curves": len(entries),
        "stops": len(STOPS),
        "bins": 0,
        "maximum": {},
    }
    worst = result["maximum"]
    for ev in STOPS:
        arrays = javascript(list(entries.values()), ev)
        for ((case, seconds), curve), codes in zip(entries.items(), arrays, strict=True):
            record = {**manifest["model"], "curve": curve, "ev": ev}
            for name, peak in envelope(record, codes).items():
                if name not in worst or peak["pct"] > worst[name]["pct"]:
                    worst[name] = {"case": case, "seconds": seconds, "ev": ev, **peak}
            result["bins"] += len(codes)
        print(f"{ev:+.1f} EV: {result['bins']} checked", file=sys.stderr, flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("refs", type=Path)
    parser.add_argument("browser", type=Path)
    args = parser.parse_args()
    result = check(args.refs, args.browser)
    print(json.dumps(result, indent=2, allow_nan=False))
    if max(v["pct"] for k, v in result["maximum"].items() if k != "rgba8") >= 0.8:
        raise SystemExit("high-precision rendering exceeds the proposed budget")
