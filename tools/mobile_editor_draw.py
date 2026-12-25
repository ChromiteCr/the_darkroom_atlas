"""Draw the post-freeze numerical replay cases outside the application."""

import argparse
import hashlib
import json
import secrets
import subprocess
from datetime import UTC, datetime
from pathlib import Path

from tools.build_phone import MOBILE

FROZEN = "9005325a6e547dd9f5ca67e0040063909d9640fd"
BUNDLE_FILES = ("strip.wasm", "strip-simd.wasm", "phone.json", "worker.js", "local.js", "tone.js")


def draw():
    files = {}
    for name in BUNDLE_FILES:
        data = (MOBILE / name).read_bytes()
        archived = subprocess.check_output(
            ["git", "show", f"{FROZEN}:src/darkroom_atlas/mobile/{name}"]
        )
        if data != archived:
            raise ValueError(f"{name} has changed since the solver freeze")
        files[name] = hashlib.sha256(data).hexdigest()
    pairs = {}

    def metol():
        return (1500001 + secrets.randbelow(999999)) / 1e6

    def bromide():
        return (1 + secrets.randbelow(249999)) / 1e6

    for i in range(64):
        pairs[f"joint-{i:02d}"] = [metol(), bromide()]
    for i in range(8):
        pairs[f"zero-{i}"] = [metol(), 0]
        pairs[f"near-zero-{i}"] = [metol(), (1 + secrets.randbelow(99999)) / 1e10]
        pairs[f"maximum-{i}"] = [metol(), 0.25]
        pairs[f"low-metol-{i}"] = [(1500001 + secrets.randbelow(49999)) / 1e6, bromide()]
    pairs["requested"] = [1.625, 0.25]
    pairs["removed"] = [2, 0]
    if len(set(map(tuple, pairs.values()))) != len(pairs):
        raise ValueError("duplicate draw")
    return {
        "solver": FROZEN,
        "created": datetime.now(UTC).isoformat(),
        "source": "OS entropy, 96 draws and two explicit controls",
        "files": files,
        "seed": secrets.randbits(32),
        "metol_kbr_g_per_l": pairs,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    args = parser.parse_args()
    with args.path.open("x") as dest:
        json.dump(draw(), dest, allow_nan=False, indent=2)
        dest.write("\n")
