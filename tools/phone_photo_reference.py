"""Solve the exact positive luminance levels in an opaque test image in D1.

Each extra column has zero area. The full, weighted 36 cm² strip, including
the unexposed patch, is retained in every independent batch. Test-only data
and D1 outputs never enter the editor.
"""

import argparse
import hashlib
import json
import zlib
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from pathlib import Path
from time import perf_counter

import numpy as np
from PIL import Image

from tools.mobile_editor_draw import FROZEN
from tools.mobile_reference import ROOT, TIMES, measure, metol_only, model, setup

PLAN = ROOT / "docs/research/d1.5/editor-draw-v1.json"
EXPORTS = ("joint-00", "requested", "removed")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def levels(source):
    """Decode an opaque, unprofiled sRGB PNG independently from the browser."""
    code = np.arange(256) / 255
    linear = np.where(code <= 0.04045, code / 12.92, ((code + 0.055) / 1.055) ** 2.4)
    with Image.open(source) as image:
        if image.format != "PNG" or image.mode != "RGB" or "icc_profile" in image.info:
            raise ValueError("expected the opaque unprofiled RGB test PNG")
        y = np.empty((image.height, image.width), dtype=np.uint16)
        for top in range(0, image.height, 128):
            n = min(image.height - top, 128)
            r, g, b = np.asarray(image.crop((0, top, image.width, top + n))).transpose(2, 0, 1)
            values = 0.2126 * linear[r] + 0.7152 * linear[g] + 0.0722 * linear[b]
            y[top : top + n] = np.floor(65535 * values + 0.5)
    return y


def crc(y):
    return zlib.crc32(y.astype(">u2").tobytes())


@cache
def recipe(key):
    plan = json.loads(PLAN.read_bytes())
    if plan["solver"] != FROZEN:
        raise ValueError("mismatched replay plan")
    return metol_only(*plan["metol_kbr_g_per_l"][key])


@cache
def conditions(key):
    return setup(model(), recipe(key), times=TIMES[:2])


def metadata(key, digest, codes):
    solver = model()
    return json.dumps(
        {
            "model": solver.metadata(),
            "amounts": solver.editor.prepare(recipe(key), volume_l=3.785).amounts,
            "inputSha256": digest,
            "positiveCodes": codes.tolist(),
            "seconds": 480,
            "ev": 0,
        },
        sort_keys=True,
    )


def read(path, meta):
    with np.load(path) as data:
        if str(data["metadata"]) != meta:
            raise ValueError(f"{path} has stale inputs")
        values = data["scan"]
        if values.shape != (36 + len(json.loads(meta)["positiveCodes"]),):
            raise ValueError("missing reference levels")
        if not np.isfinite(values).all() or np.any(values < 0) or np.any(np.diff(values[36:]) < 0):
            raise ValueError("invalid reference density")
        return values


def collect_chunk(job):
    path, key, digest, codes = job
    meta = metadata(key, digest, codes)
    if path.exists():
        read(path, meta)
        return f"{path.name} unchanged"
    start = perf_counter()
    extra = np.log10(codes.astype(np.float64) / 65535 * (10 / 400) / 0.18)
    solver = model()
    ctx, cond = conditions(key)
    result = measure(solver, ctx, cond, extra, times=TIMES[:2])
    np.testing.assert_array_equal(result["weights"], np.r_[np.ones(36) / 36, np.zeros(len(codes))])
    with path.with_suffix(".tmp").open("wb") as dest:
        np.savez_compressed(dest, metadata=meta, scan=result["scan"][1])
    path.with_suffix(".tmp").replace(path)
    read(path, meta)
    return f"{path.name} {len(codes)} probes {perf_counter() - start:.2f}s"


def jobs(root, source, y, key, batch=192):
    digest = sha(source.read_bytes() if source else y.astype(">u2").tobytes())
    codes = np.flatnonzero(np.bincount(y.ravel()))
    positive = codes[codes > 0]
    for i in range(0, len(positive), batch):
        yield root / f"{key}-{i}.npz", key, digest, positive[i : i + batch]


def direct(root, source, y, key, control):
    """Return D1 scan density at every input code used, including exact fog."""
    lut = np.full(65536, np.nan)
    lut[0] = control[35]
    for path, _, digest, codes in jobs(root, source, y, key):
        values = read(path, metadata(key, digest, codes))
        np.testing.assert_allclose(values[:36], control, atol=1e-10, rtol=0)
        lut[codes] = values[36:]
    used = np.flatnonzero(np.bincount(y.ravel()))
    if not np.isfinite(lut[used]).all() or np.any(np.diff(lut[used]) < 0):
        raise ValueError("incomplete or nonmonotone image reference")
    return lut


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("source", type=Path, nargs="?", help="omit to solve the entire uint16 ramp")
    p.add_argument("--only", nargs="+", choices=EXPORTS, default=EXPORTS)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    y = levels(args.source) if args.source else np.arange(65536, dtype=np.uint16)
    cases = [j for key in args.only for j in jobs(args.directory, args.source, y, key)]
    print(f"{len(cases)} batches, luminance CRC32 {crc(y)}", flush=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for msg in pool.map(collect_chunk, cases):
            print(msg, flush=True)


if __name__ == "__main__":
    main()
