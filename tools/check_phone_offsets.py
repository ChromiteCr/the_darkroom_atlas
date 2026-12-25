"""Replay actual RGB16 photos at nonzero EVs against fresh zero-area D1 columns.

Use a fresh output directory and the fourth draw's independent references.
Neither the original test images nor the extra exposures enter the viewer.
"""

import argparse
import json
import subprocess
from pathlib import Path

import imagecodecs
import numpy as np

from tools.check_phone_editor import (
    MOBILE,
    check_canvas_png,
    check_plan,
    local_readout,
    references,
    score,
    verify_cases,
    verify_photo,
)
from tools.mobile_reference import TIMES, measure, model, setup
from tools.phone_photo_reference import PLAN, crc, levels, recipe, sha

CASES = (
    ("joint-00", 360),
    ("joint-00", 480),
    ("joint-00", 600),
    ("zero-0", 480),
    ("requested", 480),
)
STOPS = (-3, -1.3, 1.7, 3)


def fixture():
    rgb = np.random.default_rng(4513068).integers(0, 65536, (48, 3), dtype=np.uint16)
    # True fog, the lowest nonzero Y, toe, midtones, white and color extremes.
    rgb[:7] = np.array([0, 13, 128, 1024, 2048, 32768, 65535])[:, None]
    rgb[7:10] = np.eye(3, dtype=np.uint16) * 65535
    return np.tile(rgb.reshape(6, 8, 3), (24, 24, 1))


def truth(refs, codes):
    solver = model()
    positive = codes[codes > 0]
    exposures = np.array(
        [np.log10(positive * (10 / 400) / (65535 * 0.18)) + ev * np.log10(2) for ev in STOPS]
    )
    result = {}
    for key in dict.fromkeys(k for k, _ in CASES):
        times = TIMES[:3] if key == "joint-00" else TIMES[:2]
        ctx, cond = setup(solver, recipe(key), times=times)
        direct = measure(solver, ctx, cond, exposures.ravel(), times=times)
        np.testing.assert_array_equal(
            direct["weights"], np.r_[np.ones(36) / 36, np.zeros(exposures.size)]
        )
        for k, t in CASES:
            if k != key:
                continue
            scan = direct["scan"][list(times).index(t)]
            np.testing.assert_allclose(scan[:36], refs[key, t]["scan"][:36], rtol=0, atol=1e-10)
            for ev, values in zip(STOPS, scan[36:].reshape(exposures.shape), strict=True):
                lut = np.full(65536, np.nan)
                lut[0], lut[positive] = scan[35], values
                if not np.all(np.isfinite(lut[codes])) or np.any(np.diff(lut[codes]) < 0):
                    raise ValueError("invalid direct exposures")
                result[key, t, ev] = lut
    return result


def check(args):
    plan = check_plan()
    pairs = plan["metol_kbr_g_per_l"]
    needed = {key: pairs[key] for key, _ in CASES}
    refs = {
        k: v
        for k, v in references(args.references, {**plan, "metol_kbr_g_per_l": needed})
        if k in CASES
    }
    html = args.viewer.read_bytes()
    script = sha(html.split(b"<script>")[1].split(b"</script>")[0])
    manifest = json.loads((MOBILE / "phone.json").read_bytes())
    scores = score(refs, manifest)
    source = args.output / "offsets.png"
    args.output.mkdir(exist_ok=False, parents=True)
    source.write_bytes(imagecodecs.png_encode(fixture()))
    y = levels(source)
    codes = np.unique(y)
    if not {0, 1, 65535} <= set(codes):
        raise ValueError("missing a boundary exposure")
    subprocess.run(
        ["node", Path(__file__).with_suffix(".cjs"), args.viewer, source, args.output], check=True
    )
    direct = truth(refs, codes)
    result = {
        "editorSha256": sha(html),
        "manifestSha256": plan["files"]["phone.json"],
        "drawSha256": sha(PLAN.read_bytes()),
        "sourceSha256": sha(source.read_bytes()),
        "levels": len(codes),
    }
    numbers = np.arange(65536)
    for backend in ("cpu", "webgl"):
        data = json.loads((args.output / f"{backend}-offsets.json").read_bytes())
        if (
            data["backend"] != backend
            or data["compositor"] != "swiftshader"
            or data["sourceSha256"] != result["sourceSha256"]
            or data["editorSha256"] != result["editorSha256"]
            or data["moduleName"] != "strip-simd.wasm"
            or data["requests"] != ["https://offline.invalid/viewer"]
        ):
            raise ValueError("wrong exposure run")
        surface = (numbers / 65535).astype(np.float16).reshape(256, 256)
        rgba = imagecodecs.png_decode((args.output / f"{backend}-serialization.png").read_bytes())
        result.setdefault("serialization", {})[backend] = {
            "levels": numbers.size,
            **check_canvas_png(surface, rgba),
        }
        rows = data["captures"]
        records = verify_cases(rows[:: len(STOPS)], scores, result["manifestSha256"])
        items = []
        previous = 0
        for i, ((key, t, ev), row) in enumerate(
            zip(((k, t, v) for k, t in CASES for v in STOPS), rows, strict=True)
        ):
            worker = records[key, t]
            if (
                row["id"] <= previous
                or (row["key"], row["time"], row["ev"]) != (key, t, ev)
                or row["cached"] != (ev != STOPS[0])
                or row["checksum"] != worker["checksum"]
                or row["record"] != worker["record"]
            ):
                raise ValueError("wrong offset, stale result or unexpected cache reuse")
            previous = row["id"]
            metadata = {
                "ref": refs[key, t],
                "worker": worker,
                "manifest": manifest,
                "script_hash": script,
                "source_crc": crc(y),
                "source_info": {"decoder": "png-srgb", "bits": 16, "type": 2},
                "expected_ev": ev,
            }
            file = args.output / f"{backend}-{i}"
            output = verify_photo(
                y,
                direct[key, t, ev],
                file.with_suffix(".png"),
                file.with_name(file.name + "-preview.png"),
                metadata,
            )
            if (
                row["id"] != output["revision"]
                or row["sha256"] != output["sha256"]
                or output["storage"] != "rgba16f"
            ):
                raise ValueError("offset export identity changed")
            captured = np.fromfile(file.with_name(file.name + "-lut.raw"), dtype="<u2")
            lut, _ = local_readout(
                {**manifest["model"], "curve": worker["record"]["curve"], "ev": ev}, numbers
            )
            np.testing.assert_array_equal(captured, lut)
            items.append({"case": key, "seconds": t, "ev": ev, "cached": row["cached"], **output})
        if result.setdefault("comparisons", items) != items:
            raise ValueError("offsets differ between CPU and WebGL")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("viewer", "references", "output"):
        parser.add_argument(name, type=Path)
    print(json.dumps(check(parser.parse_args()), indent=2, allow_nan=False))
