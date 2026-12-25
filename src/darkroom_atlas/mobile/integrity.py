"""Portable, unkeyed integrity check for experimental strip responses."""

import hashlib
import json
import math
import struct
from functools import cache
from pathlib import Path

FORMAT = "atlas-strip-v1"


@cache
def solver_hash() -> str:
    """Conservative build identity shared by source checkouts and installed wheels."""
    root = Path(__file__).resolve().parents[1]
    files = {
        path.relative_to(root).as_posix(): hashlib.sha256(
            path.read_text(encoding="utf-8").encode()
        ).hexdigest()
        for path in root.rglob("*.py")
    }
    return hashlib.sha256(json.dumps(files, sort_keys=True).encode()).hexdigest()


def _canonical(value) -> str:
    # ASCII protocol keys. Numbers are big-endian IEEE 754 binary64, tagged
    # outside JSON strings so neither decimal formatting nor type coercion matters.
    if isinstance(value, dict):
        return (
            "{" + ",".join(_canonical(k) + ":" + _canonical(value[k]) for k in sorted(value)) + "}"
        )
    if isinstance(value, list):
        return "[" + ",".join(map(_canonical, value)) + "]"
    if type(value) in (int, float):
        if not math.isfinite(value):
            raise ValueError("nonfinite response")
        return "d" + struct.pack(">d", value).hex()
    return json.dumps(value, ensure_ascii=False, allow_nan=False)


def envelope(payload: dict) -> dict:
    message = (FORMAT + "\n" + _canonical(payload)).encode()
    return {
        **payload,
        "integrity": {"format": FORMAT, "sha256": hashlib.sha256(message).hexdigest()},
    }
