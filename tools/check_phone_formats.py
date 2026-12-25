"""Separate source precision, browser decoding and display limits on a 12 MP input.

With --capture, create a separate directory and run the offline browser.
Without it, verify the existing raw evidence without starting a browser.
"""

import argparse
import json
import subprocess
from pathlib import Path

import imagecodecs
import numpy as np
from PIL import Image

from tools.check_phone_editor import (
    MOBILE,
    check_plan,
    decode,
    local_readout,
    max_pct,
    references,
    score,
    verify_cases,
    verify_photo,
)
from tools.phone_photo_reference import PLAN, crc, current_viewer, direct, levels, sha

FORMATS = ("png", "webp", "jpg")
SURFACES = ("rgba16f", "rgba8")


def nearest_rgb8(samples):
    # 65535 = 257 * 255. There are no ties. Widen before adding 128.
    if samples.dtype != np.uint16 or samples.ndim != 3 or samples.shape[2] != 3:
        raise ValueError("expected the opaque RGB16 control")
    return ((samples.astype(np.uint32) + 128) // 257).astype(np.uint8)


def generate(root, rgb):
    root.mkdir(parents=True, exist_ok=False)
    picture = Image.fromarray(rgb)
    picture.save(root / "nearest.png", compress_level=1)
    picture.save(root / "nearest.webp", lossless=True)
    picture.save(root / "nearest.jpg", quality=95, subsampling=0)


def independent_input(path, rgb):
    # These controls have no profile or orientation transform. Pillow decodes
    # the files independently of createImageBitmap and the browser canvas.
    with Image.open(path) as image:
        expected = {".jpg": "JPEG", ".png": "PNG", ".webp": "WEBP"}[path.suffix]
        if (
            image.format != expected
            or image.mode != "RGB"
            or image.info.keys() & {"icc_profile", "exif", "transparency"}
            or image.size != rgb.shape[1::-1]
        ):
            raise ValueError("wrong 8-bit input")
        pixels = np.asarray(image)
    if expected != "JPEG":
        np.testing.assert_array_equal(pixels, rgb)
    linear = decode(np.arange(256), 255)
    out = np.empty(rgb.shape[:2], dtype=np.uint16)
    for i in range(0, len(out), 128):
        r, g, b = pixels[i : i + 128].transpose(2, 0, 1)
        y = 0.2126 * linear[r] + 0.7152 * linear[g] + 0.0722 * linear[b]
        out[i : i + 128] = np.floor(y * 65535 + 0.5)
    return out, int(np.count_nonzero(pixels != rgb))


def compare_inputs(original, decoded, lut, linear):
    """Hold the curve fixed. Report the greatest error over every pixel."""
    if original.shape != decoded.shape or not (np.all(linear > 0) and np.all(np.isfinite(linear))):
        raise ValueError("invalid raster comparison")
    peak = saved_peak = 0.0
    example = None
    saved = decode(lut, 65535)
    changes = 0
    for i in range(0, len(original), 128):
        old, new = original[i : i + 128], decoded[i : i + 128]
        error = 100 * np.abs(linear[new] / linear[old] - 1)
        maximum = float(error.max())
        if maximum > peak:
            peak = maximum
            y, x = np.unravel_index(error.argmax(), old.shape)
            example = {
                "row": i + int(y),
                "column": int(x),
                "original_y_code": int(old[y, x]),
                "decoded_y_code": int(new[y, x]),
            }
        saved_peak = max(saved_peak, max_pct(saved[new], saved[old]))
        changes += int(np.count_nonzero(lut[new] != lut[old]))
    return {
        "input_changes": int(np.count_nonzero(decoded != original)),
        "output_changes": changes,
        "source_effect_pct": peak,
        "source_effect_location": example,
        "saved_effect_pct": saved_peak,
    }


def read_capture(folder, backend, attrs, surface, y, truth, scores, metadata):
    source_info = attrs["input"]
    trace = json.loads((folder / f"{backend}-format.json").read_bytes())
    state = trace["state"]
    if (
        any(trace[k] != attrs[k] for k in ("editorSha256", "sourceSha256", "chromium"))
        or trace["backend"] != backend
        or trace["moduleName"] != "strip-simd.wasm"
        or trace["compositor"] != "swiftshader"
        or trace["requests"] != ["https://offline.invalid/viewer"]
        or trace["preview"]
        != {"error": 0, "revision": state["id"], "w": 1100, "h": 825, "storage": surface}
        or state["input"] != source_info
        or state["coarse"] is not (surface == "rgba8")
        or state["crc"] != metadata["source_crc"]
        or state["rasterSha256"] != attrs["rasterSha256"]
    ):
        raise ValueError("mismatched browser, source raster or precision label")
    verify_cases([state], scores, attrs["manifestSha256"])
    path = folder / f"{backend}-export.png"
    receipt = verify_photo(
        y,
        truth,
        path,
        folder / f"{backend}-preview.png",
        {
            **metadata,
            "worker": state,
            "source_info": source_info,
            "expected_storage": surface,
            "expected_revision": state["id"],
        },
    )
    if receipt["sha256"] != trace["sha256"]:
        raise ValueError("changed download")
    return {**receipt, "workerSha256": state["checksum"]}


def check(args):
    master = json.loads(PLAN.with_name("editor-results-v4.json").read_bytes())
    plan = check_plan()
    html = current_viewer(args.viewer)
    image = args.source
    if (
        sha(html) != master["editorSha256"]
        or sha(image.read_bytes()) != master["cpu"]["precision"]["large"]["inputSha256"]
    ):
        raise ValueError("use the matched editor and 12 MP RGB16 control")
    original = levels(image)
    rgb = nearest_rgb8(imagecodecs.png_decode(image.read_bytes()))
    if args.capture:
        generate(args.output, rgb)
    key = ("requested", 480)
    needed = {"requested": plan["metol_kbr_g_per_l"]["requested"]}
    ref = dict(references(args.references, {**plan, "metol_kbr_g_per_l": needed}))[key]
    manifest = json.loads((MOBILE / "phone.json").read_bytes())
    scores = score({key: ref}, manifest)
    codes = np.arange(65536, dtype=np.uint16)
    truth = direct(args.ramp, None, codes, "requested", ref["scan"][:36])
    record = next(r for r in scores[key] if r["accepted"])
    lut, linear = local_readout({**manifest["model"], "curve": record["curve"]}, codes)
    result = {
        "editorSha256": sha(html),
        "manifestSha256": plan["files"]["phone.json"],
        "controlSha256": sha(image.read_bytes()),
        "chromium": master["cpu"]["chromium"],
    }
    checksums = set()
    inputs = (("png16", image), *((ext, args.output / f"nearest.{ext}") for ext in FORMATS))
    for name, path in inputs:
        high = name == "png16"
        y, changed = (original, 0) if high else independent_input(path, rgb)
        attrs = {
            "input": (
                {"decoder": "browser-rgba8", "bits": 8}
                if name in ("webp", "jpg")
                else {"decoder": "png-srgb", "type": 2, "bits": 16 if high else 8}
            ),
            "sourceSha256": sha(path.read_bytes()),
            "rasterSha256": sha(y.astype("<u2", copy=False).tobytes()),
        }
        meta = {
            "ref": ref,
            "manifest": manifest,
            "source_crc": crc(y),
            "script_hash": sha(html.split(b"<script>")[1].split(b"</script>")[0]),
        }
        row = {
            **attrs,
            "channels_changed_vs_nearest8": changed,
            **compare_inputs(original, y, lut, linear),
        }
        for surface in SURFACES:
            folder = args.output / f"{name}-{surface}"
            if args.capture:
                command = ["node", Path(__file__).with_suffix(".cjs"), args.viewer, path, folder]
                if surface == "rgba8":
                    command.append("--rgba8")
                subprocess.run(command, check=True)
            for backend in ("cpu", "webgl"):
                stats = read_capture(
                    folder, backend, {**result, **attrs}, surface, y, truth, scores, meta
                )
                checksums.add(stats["workerSha256"])
                if row.setdefault(surface, stats) != stats:
                    raise ValueError("backend mismatch")
            # The exported image must be independent of canvas precision.
            with Image.open(folder / "cpu-export.png") as photo:
                np.testing.assert_array_equal(np.asarray(photo), lut[y])
        result[name] = row
    if len(checksums) != 1 or result["png"]["rasterSha256"] != result["webp"]["rasterSha256"]:
        raise ValueError("chemistry or lossless input mismatch")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("viewer", "references", "ramp", "source", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--capture", action="store_true")
    print(json.dumps(check(parser.parse_args()), indent=2, allow_nan=False))
