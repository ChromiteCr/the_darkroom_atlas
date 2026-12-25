"""Compare post-freeze editor replays, PNGs and previews with fresh D1 controls."""

import argparse
import json
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import imagecodecs
import numpy as np
from PIL import Image
from scipy.interpolate import PchipInterpolator

from darkroom_atlas.mobile.integrity import _canonical
from darkroom_atlas.readout.scan import SCAN_D_REF, SCAN_G_REF, SCAN_Y_REF, scan_inversion
from tools.build_phone import MOBILE, MODULES, highlight_safe, matched_wasm
from tools.check_exposure import javascript
from tools.check_phone_strip import compare
from tools.mobile_editor_draw import BUNDLE_FILES, FROZEN
from tools.mobile_reference import TIMES, collect, metol_only, model, probes
from tools.phone_photo_reference import (
    EXPORTS,
    PLAN,
    PRECISION_CASES,
    crc,
    current_viewer,
    direct,
    levels,
    sha,
)
from tools.phone_strip import Result


def check_plan():
    plan = json.loads(PLAN.read_bytes())
    if plan["solver"] != FROZEN or set(plan["files"]) != set(BUNDLE_FILES):
        raise ValueError("not the frozen solver")
    for key, digest in plan["files"].items():
        if sha((MOBILE / key).read_bytes()) != digest:
            raise ValueError(f"regenerate controls after a fresh freeze, {key} changed")
    pairs = plan["metol_kbr_g_per_l"]
    if len(set(map(tuple, pairs.values()))) != len(pairs) or len(pairs) != 98:
        raise ValueError("unexpected post-freeze coverage")
    return plan


def controls(directory, plan, workers):
    directory.mkdir(exist_ok=True, parents=True)
    pairs = plan["metol_kbr_g_per_l"]
    jobs = [(directory, k, metol_only(*p), plan["seed"]) for k, p in pairs.items()]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for msg in pool.map(collect, jobs):
            print(msg, file=sys.stderr, flush=True)


def references(directory, plan):
    s = model()
    q = probes(s.log_h, plan["seed"])
    for key, pair in plan["metol_kbr_g_per_l"].items():
        with np.load(directory / (key + ".npz")) as archive:
            amounts = s.editor.prepare(metol_only(*pair), volume_l=3.785).amounts
            if json.loads(str(archive["metadata"])) != {
                "model": s.metadata(),
                "amounts": amounts,
                "times": list(TIMES),
                "probes": q.tolist(),
            }:
                raise ValueError(f"stale reference {key}")
            np.testing.assert_array_equal(
                archive["weights"], np.r_[np.ones(36) / 36, np.zeros(140)]
            )
            np.testing.assert_allclose(
                archive["scan"][:, :36], archive["control_scan"], rtol=0, atol=1e-10
            )
            for i, t in enumerate(TIMES):
                yield (
                    (key, int(t)),
                    {
                        "amounts": amounts,
                        "time": int(t),
                        "scan": archive["scan"][i],
                        "silver": archive["silver"][i, :36],
                        "bulk": archive["bulk"][i],
                        "probes": q,
                        "refined": None,
                    },
                )


def score(refs, manifest):
    # Reexecute both caps, even for drafts. A screen is never treated as truth.
    jobs = []
    for ref in refs.values():
        for refine in (False, True):
            jobs.append(
                {
                    "vector": [ref["amounts"].get(k, 0) for k in manifest["ingredients"]],
                    "seconds": ref["time"],
                    "refined": refine,
                }
            )
    results = matched_wasm(MOBILE, manifest, jobs)["results"]
    rows, tests, scipy = {}, [], []
    for index, key in enumerate(refs):
        ref = refs[key]
        rows[key] = []
        for n in (2 * index, 2 * index + 1):
            result = results[n]
            out = Result.from_buffer_copy(np.asarray(result["values"], dtype=np.float64))
            out.validate()
            row, prediction = compare(ref, out)
            curve = np.roll(out.density, 1).tolist()
            safe = highlight_safe(curve, manifest["model"])
            if result["highlightSafe"] != safe or (result["accepted"] and not safe):
                raise ValueError(f"incorrect clipping guard at {key}")
            tests.append({"settings": None, "control": [curve], "x": ref["probes"].tolist()})
            scipy.append(prediction[36:])
            if not row["combined_pct"] < 1:
                raise ValueError(f"unclipped budget exceeded at {key}: {row}")
            rows[key].append(
                {
                    "accepted": result["accepted"],
                    "estimate": result["estimatePct"],
                    "refined": jobs[n]["refined"],
                    "curve": curve,
                    "stats": row,
                    "vector": jobs[n]["vector"],
                    "bulk": list(out.bulk),
                    "diagnostics": dict(
                        zip(manifest["statistics"], result["values"][196:], strict=True)
                    ),
                    "exposure": result["exposurePct"],
                    "indicator": result["indicator"],
                }
            )
    if len(rows) * 2 != len(results):
        raise ValueError("missing Wasm results")
    for expected, actual in zip(scipy, javascript(tests), strict=True):
        np.testing.assert_allclose(actual[0]["probes"], expected, rtol=0, atol=2e-14)
    return rows


def chosen(pair):
    return next((row for row in pair if row["accepted"]), None)


def check_worker_receipts(entries):
    # Check the exact bytes the browser hashed. Python and ECMAScript use
    # different decimal spelling for some binary64 values. Pass the numbers
    # as JSON data, never executable code, and replay JSON.stringify in Node.
    if not entries:
        return
    script = """
    const fs = require('node:fs'), crypto = require('node:crypto');
    const records = JSON.parse(fs.readFileSync(0, 'utf8'));
    const sums = records.map(r => {
      if (r.key!==JSON.stringify(JSON.parse(r.key))) return null;
      return crypto.createHash('sha256').update(JSON.stringify(r)).digest('hex');
    });
    process.stdout.write(JSON.stringify(sums));
    """
    data = json.dumps([entry["record"] for entry in entries], allow_nan=False)
    run = subprocess.run(
        ["node", "-e", script], input=data, capture_output=True, text=True, check=True
    )
    for entry, digest in zip(entries, json.loads(run.stdout), strict=True):
        if not digest or entry.get("checksum") != digest:
            raise ValueError("changed worker record or noncanonical key")


def verify_cases(records, scores, identity, module="strip-simd.wasm"):
    if module not in MODULES:
        raise ValueError("unknown Wasm module")
    actual = {(r["key"], r["time"]): r for r in records}
    if len(actual) != len(records) or actual.keys() != scores.keys():
        raise ValueError("incomplete or repeated browser coverage")
    for key, pair in scores.items():
        expected = chosen(pair)
        entry = actual[key]
        if expected is None:
            if "record" in entry or "uncertainty" not in entry.get("draft", ""):
                raise ValueError(f"uncertain result shown at {key}")
            continue
        if expected["stats"]["clip_mismatches"]:
            raise ValueError(f"selected curve changes a clipping decision at {key}")
        record = entry["record"]
        if (
            set(record)
            != {
                "identity",
                "moduleName",
                "key",
                "seconds",
                "curve",
                "bulk",
                "stats",
                "refined",
                "exposurePct",
                "indicator",
                "estimatePct",
                "status",
                "precision",
                "interpolation",
            }
            or record["identity"] != identity
            or record["moduleName"] != module
            or _canonical(json.loads(record["key"]))
            != _canonical([identity, module, key[1], expected["vector"]])
            or record["seconds"] != key[1]
            or record["refined"] is not expected["refined"]
            or _canonical(record["curve"]) != _canonical(expected["curve"])
            or _canonical(record["bulk"]) != _canonical(expected["bulk"])
            or _canonical(record["stats"]) != _canonical(expected["diagnostics"])
            or record["precision"] != "binary64"
            or record["interpolation"] != "logH-pchip-linear-fog-v1"
            or record["status"] != "experimental"
            or "draft" in entry
        ):
            raise ValueError(f"wrong revision, input or result at {key}")
        np.testing.assert_allclose(
            [record["estimatePct"], record["exposurePct"], record["indicator"]],
            [expected["estimate"], expected["exposure"], expected["indicator"]],
            rtol=0,
            atol=1e-12,
        )
        if expected["stats"]["combined_pct"] > expected["estimate"]:
            raise ValueError(f"underestimated error at {key}")
    check_worker_receipts([entry for entry in records if "record" in entry])
    return actual


def summarize(scores, examples=EXPORTS):
    result = {}
    for name, select in [
        ("primary", lambda pair: pair[0]),
        ("refined", lambda pair: pair[1]),
        ("shown", chosen),
    ]:
        rows = {k: select(pair) for k, pair in scores.items() if select(pair) is not None}
        worst = max(rows, key=lambda k: rows[k]["stats"]["combined_pct"])
        fields = (
            "combined_pct",
            "fog_pct",
            "random_pct",
            "quarter_pct",
            "knots_pct",
            "max_delta_D",
            "silver_g_m2",
            "bulk_mol_L",
            "balance_mol_L_um",
            "silver_closure_g_m2",
        )
        result[name] = {
            "curves": len(rows),
            "points": len(rows) * 176,
            "worst": worst,
            "max": {k: max(r["stats"][k] for r in rows.values()) for k in fields},
            "clip_mismatches": sum(r["stats"]["clip_mismatches"] for r in rows.values()),
            "clipped": sum(r["stats"]["clipped"] for r in rows.values()),
            "counts_by_seconds": {str(t): sum(k[1] == t for k in rows) for t in TIMES},
            "refined": sum(r["refined"] for r in rows.values()),
        }
    for key in examples:
        result[key] = chosen(scores[key, 480])["stats"]["combined_pct"]
    return result


def verify_record(
    record,
    ref,
    worker,
    manifest,
    script_hash,
    source_crc,
    shape,
    source_info=None,
    *,
    expected_ev=0,
    expected_storage="rgba16f",
    expected_encoding="deflate",
    white_pixels,
    expected_revision,
):
    data = dict(record)
    integrity = data.pop("integrity")
    tag = "atlas-png-run-v4"
    expected = {"format": tag, "sha256": sha((tag + "\n" + _canonical(data)).encode())}
    if integrity != expected:
        raise ValueError("PNG run integrity mismatch")
    model_fields = (
        "base",
        "solverHash",
        "inputHash",
        "startHash",
        "exposureHash",
        "illuminant",
        "exposureSeconds",
        "agitation",
        "units",
        "logH",
        "precision",
        "interpolation",
        "volumeML",
        "dilution",
        "film",
        "format",
    )
    height, width = shape
    factor = min(1, 1100 / max(shape))
    revision = expected_revision
    if (
        type(data.get("revision")) is not int
        or type(revision) is not int
        or revision < 1
        or expected_storage not in ("rgba16f", "rgba8")
        or expected_encoding not in ("deflate", "deflate-stored")
    ):
        raise ValueError("invalid local PNG run")
    # Even a save without a separate canvas readback must describe the
    # correct preview dimensions, precision, encoding and complete readout.
    required = {
        **{key: manifest["model"][key] for key in model_fields},
        "revision": revision,
        "version": 4,
        "input": source_info or {"decoder": "png-srgb", "bits": 8, "type": 2},
        "mode": "local",
        "status": "experimental",
        "seed": None,
        "grain": False,
        "temperatureC": 20,
        "tableSha256": manifest["files"]["trix.json"],
        "editorSha256": script_hash,
        "amounts": ref["amounts"],
        "seconds": ref["time"],
        "curve": worker["record"]["curve"],
        "local": {"manifest": manifest, "record": worker["record"], "checksum": worker["checksum"]},
        "scan": {"density": SCAN_D_REF, "gradient": SCAN_G_REF, "grey": SCAN_Y_REF},
        "luminanceCRC32": source_crc,
        "ev": expected_ev,
        "height": height,
        "width": width,
        "preview": {
            "width": max(1, int(width * factor + 0.5)),
            "height": max(1, int(height * factor + 0.5)),
            "storage": expected_storage,
        },
        "encoding": expected_encoding,
        "readout": "sRGB gray, 16 bit, tone only",
        "whitePixels": white_pixels,
    }
    if data.keys() != required.keys():
        raise ValueError("unexpected local PNG fields")
    for key, value in required.items():
        if _canonical(data[key]) != _canonical(value):
            raise ValueError(f"local PNG mismatch in {key}")


def decode(code, max_code):
    s = code.astype(float) / max_code
    return np.where(s < 0.04045, s / 12.92, ((s + 0.055) / 1.055) ** 2.4)


def max_pct(actual, expected):
    if not (np.all(np.isfinite(actual)) and np.all(expected > 0)):
        raise ValueError("invalid readout")
    return float(100 * np.max(np.abs(actual / expected - 1)))


def continuous_readout(record, luminance):
    # This PCHIP implementation is independent of the shipped JavaScript.
    x = record["logH"]
    d = np.asarray(record["curve"])
    h = luminance * (10 / 400) * 2 ** record.get("ev", 0) / 0.18
    first = 10 ** x[0]
    pred = PchipInterpolator(x, d[1:], extrapolate=False)(np.log10(np.maximum(h, first)))
    pred[h < first] = np.interp(h[h < first], [0, first], d[:2])
    return scan_inversion(pred, record["base"])


def local_readout(record, used):
    linear = continuous_readout(record, used / 65535.0)
    clipped = np.minimum(linear, 1)
    srgb = np.where(clipped <= 0.0031308, 12.92 * clipped, 1.055 * clipped ** (1 / 2.4) - 0.055)
    codes = np.zeros(65536, dtype=np.int32)
    codes[used] = np.rint(srgb * 65535)
    return codes, linear


def readout(record, used, truth):
    codes, linear = local_readout(record, used)
    expected = scan_inversion(truth[used], record["base"])
    numerical = max_pct(linear, expected)
    if not numerical < 1:
        raise ValueError("direct image numerical budget exceeded")
    clipped = np.minimum(linear, 1)
    return (
        codes,
        clipped,
        np.minimum(expected, 1),
        {
            "direct_codes": len(used),
            "numerical_pct": numerical,
            "clip_mismatch_levels": int(np.count_nonzero((linear >= 1) != (expected >= 1))),
        },
    )


def gray8_limit(linear):
    """Best pointwise linear Y possible with one grayscale sRGB8 code."""
    if linear.shape != (65536,) or not np.all((linear > 0) & (linear <= 1)):
        raise ValueError("expected a positive, clipped 16-bit sweep")
    gray = decode(np.arange(256), 255)
    above = np.searchsorted(gray, linear)
    below = above - 1
    # The transfer is increasing. No other grayscale code can be closer.
    lower = 100 * np.abs(gray[below] / linear - 1)
    upper = 100 * np.abs(gray[above] / linear - 1)
    best = np.minimum(lower, upper)
    i = int(np.argmax(best))
    return {
        "worst_input": i,
        "target_y": float(linear[i]),
        "adjacent_codes": [int(below[i]), int(above[i])],
        "adjacent_errors_pct": [float(lower[i]), float(upper[i])],
        "best_possible_pct": float(best[i]),
        "over_0_8_pct": int(np.count_nonzero(best > 0.8)),
    }


def check_canvas_png(raw, rgba):
    """Check Chromium's diagnostic PNG separately from the saved 16-bit photo.

    The float canvas serializer multiplies by 65535 in binary32 before rounding.
    An exhaustive ramp in check_phone_offsets distinguishes this from binary64.
    """
    floating = raw.dtype == np.float16
    maximum = 65535 if floating else 255
    if (
        raw.dtype not in (np.uint8, np.float16)
        or rgba.dtype != (np.uint16 if floating else np.uint8)
        or rgba.shape != (*raw.shape, 4)
        or np.any(rgba[..., 3] != maximum)
    ):
        raise ValueError("wrong preview PNG depth, dimensions or alpha")
    expected = np.rint(raw.astype(np.float32) * np.float32(maximum)) if floating else raw
    if np.any(rgba[..., :3] != expected[..., None]):
        raise ValueError("preview PNG and canvas differ")
    result = {"paired_preview_code_error": 0}
    if floating:
        discrepancy = np.abs(np.rint(raw.astype(float) * maximum) - expected)
        if np.any(discrepancy):
            result["preview_png_vs_binary64_codes"] = int(discrepancy.max())
            result["preview_png_vs_binary64_pixels"] = int(np.count_nonzero(discrepancy))
    return result


def verify_photo(y, truth, png, preview, metadata):
    with Image.open(png) as image:
        record = json.loads(image.info["Atlas"])
        actual = np.asarray(image)
        if actual.dtype != np.uint16 or image.info["srgb"] != 0 or y.shape != actual.shape:
            raise ValueError("not a full-size 16-bit sRGB gray PNG")
        verify_record(
            record, **metadata, shape=y.shape, white_pixels=int(np.count_nonzero(actual == 65535))
        )
    used = np.flatnonzero(np.bincount(y.ravel()))
    codes, view, target, result = readout(record, used, truth)
    low = np.full(65536, 65535, dtype=np.uint16)
    high = np.zeros(65536, dtype=np.uint16)
    # Check all pixels. Extrema group equal inputs without averaging errors.
    np.minimum.at(low, y, actual)
    np.maximum.at(high, y, actual)
    if not np.array_equal(low[used], high[used]):
        raise ValueError("same input produced multiple output codes")
    result["export_code_error"] = int(np.max(np.abs(codes[used] - low[used])))
    if result["export_code_error"] != 0:
        raise ValueError("decoded PNG differs from its curve")
    output = decode(low[used], 65535)
    result["export_render_pct"] = max_pct(output, view)
    result["export_vs_d1_pct"] = max_pct(output, target)
    result["sha256"] = sha(png.read_bytes())
    result["revision"] = record["revision"]
    result["encoding"] = record["encoding"]
    if result["export_render_pct"] >= 0.8 or result["clip_mismatch_levels"]:
        raise ValueError("export rendering limit or clip disagreement")
    if preview is None:
        return result
    # Pillow reduces RGBA16 to eight bits, so read the preview at native depth.
    rgb = imagecodecs.png_decode(preview.read_bytes())
    ph, pw = rgb.shape[:2]
    storage = record["preview"]["storage"]
    if storage not in ("rgba16f", "rgba8") or record["preview"] != {
        "width": pw,
        "height": ph,
        "storage": storage,
    }:
        raise ValueError("incompatible preview metadata")
    floating = storage == "rgba16f"
    raw = np.fromfile(preview.with_suffix(".raw"), dtype="<f2" if floating else "u1").reshape(
        ph, pw
    )
    iy = np.floor((np.arange(ph) + 0.5) * y.shape[0] / ph).astype(int)
    ix = np.floor((np.arange(pw) + 0.5) * y.shape[1] / pw).astype(int)
    sample = y[np.ix_(iy, ix)]
    corresponding = actual[np.ix_(iy, ix)]
    expected = (corresponding / 65535).astype("<f2") if floating else np.rint(corresponding / 257)
    np.testing.assert_array_equal(raw, expected)
    result.update(check_canvas_png(raw, rgb))
    result["storage"] = storage
    index = np.searchsorted(used, sample)
    displayed = decode(raw, 1 if floating else 255)
    result["preview_render_pct"] = max_pct(displayed, view[index])
    result["preview_vs_d1_pct"] = max_pct(displayed, target[index])
    if floating and result["preview_render_pct"] >= 0.8:
        raise ValueError("float canvas rendering limit exceeded")
    return result


def verify_precision(root, name, backend, truth, meta, editor_sha):
    folder = root / name
    source = root / f"{name}.png"
    y = levels(source)
    capture = json.loads((folder / f"{backend}-precision.json").read_bytes())
    info = {"decoder": "png-srgb", "bits": 16, "type": 0 if name == "ramp" else 2}
    checksum = crc(y)
    if (
        capture["sourceSha256"] != sha(source.read_bytes())
        or capture["editorSha256"] != editor_sha
        or capture["backend"] != backend
        or capture["requests"] != ["https://offline.invalid/viewer"]
        or capture["capture"]["input"] != info
        or capture["capture"]["crc"] != checksum
    ):
        raise ValueError("stale or quantized high-bit input")
    result = verify_photo(
        y,
        truth,
        folder / f"{backend}-capture.png",
        folder / f"{backend}-preview.png",
        {
            **meta,
            "source_crc": checksum,
            "source_info": info,
            "expected_revision": capture["capture"]["revision"],
        },
    )
    if (
        result["revision"] != capture["capture"]["revision"]
        or result["revision"] != capture["saved"]["revision"]
        or result["revision"] != capture["preview"]["revision"]
        or result["sha256"] != capture["saved"]["sha256"]
        or result["storage"] != "rgba16f"
        or result["direct_codes"] != capture["capture"]["distinct"]
        or result["export_code_error"]
    ):
        raise ValueError("high-precision input and output disagree")
    browser = capture["browser8"]
    if not (
        1 <= browser["distinct"] <= min(65536, y.size)
        and 0 <= browser["outputChanges"] <= browser["inputChanges"] <= y.size
        and 0 <= browser["peakY"] <= 65535
        and np.isfinite(browser["peakPct"])
        and browser["peakPct"] >= 0
    ):
        raise ValueError("invalid browser input control")
    return {
        **result,
        "inputSha256": capture["sourceSha256"],
        "luminanceCRC32": checksum,
        "browser8": browser,
    }


def display_codes(y, records, *, stock=False):
    """Independently reproduce both quantizations for the exact preview pixels."""
    if y.shape != (3000, 4000):
        raise ValueError("expected the 12 MP test image")
    rows = ((np.arange(825) + 0.5) * 3000 / 825).astype(int)
    cols = ((np.arange(1100) + 0.5) * 4000 / 1100).astype(int)
    used = np.unique(y[np.ix_(rows, cols)])
    table = json.loads((MOBILE / "trix.json").read_bytes())
    curves = {k: r["record"]["curve"] for (k, t), r in records.items() if t == 480}
    if stock:
        curves["stock"] = table["grid"][2][2][1]
    result = {}
    for key, curve in curves.items():
        codes, _ = local_readout({"curve": curve, **table}, used)
        result[key] = (
            (codes[used] / 65535).astype(np.float16),
            np.rint(codes[used] / 257).astype(np.uint8),
        )
    return result


def check_rate(group, rows, previous, images):
    """Recount changes at both display precisions, including the very first frame."""
    count = 0
    for row in rows:
        current = images[row["key"]]
        distinct = all(not np.array_equal(a, b) for a, b in zip(previous, current, strict=True))
        if distinct != row["distinct"]:
            raise ValueError("miscounted a change in the rendered image")
        previous = current
        count += int(distinct)
    elapsed = group["elapsed"]
    if not 0 < elapsed < np.inf or group["fps"] != 1000 * count / elapsed:
        raise ValueError("incorrect frame rate or elapsed time")


def check_workload(report, names, images, records):
    """A changed recipe or a completed worker message alone is not a frame."""
    batches = report["batches"]
    expected = {
        "uncached": names,
        "cache": names[-4:] * 24,
        "add": [k for k in names if k.startswith("joint-")][:12],
        "remove": [k for k in names if k.startswith("zero-")][:8],
        "cold": names[:10],
    }
    if batches.keys() != expected.keys() or report["previewCodes"] != len(images["stock"][0]):
        raise ValueError("incomplete edit batches or preview lattice")
    previous = images["stock"]
    last = 0
    for key, order in expected.items():
        group = batches[key]
        rows = group["rows"]
        if [row["key"] for row in rows] != order:
            raise ValueError("different edit order or coverage")
        for row in rows:
            receipt = records[row["key"], 480]
            if (
                row["id"] <= last
                or row["refined"] != receipt["record"]["refined"]
                or row["cached"] != (key == "cache")
                or (key == "uncached" and row["id"] != receipt["id"])
                or not 0 <= row["workerMs"] <= row["ms"] + 1
                or not 0 < row["ms"] < np.inf
            ):
                raise ValueError("stale or inconsistent timed edit")
            last = row["id"]
        if key in ("uncached", "cache"):
            if sum(row["ms"] for row in rows) > group["elapsed"] + 1e-5:
                raise ValueError("serial edits exceed the elapsed time")
            check_rate(group, rows, previous, images)
        previous = images[order[-1]]
    group = report["drag"]
    frames = group["frames"]
    starts = {int(i): t for i, t in group["starts"].items()}
    if (
        list(starts) != list(range(last + 1, last + 91))
        or np.any(np.diff(list(starts.values())) < 0)
        or not frames
        or frames[-1]["id"] != last + 90
        or group["completed"] != len(frames)
        or group["cancelled"] != 90 - len(frames)
        or group["discarded"] < 0
    ):
        raise ValueError("unaccounted paced edit")
    current = last
    for row in frames:
        index = row["id"]
        if (
            not current < index <= last + 90
            or names[index - last - 1] != row["key"]
            or row["refined"] != records[row["key"], 480]["record"]["refined"]
            or not 0 <= row["workerMs"] <= row["ms"] + 1
            or not 0 < row["ms"] <= group["elapsed"]
            or starts[index] - starts[last + 1] + row["ms"] > group["elapsed"] + 1e-5
        ):
            raise ValueError("stale or inconsistent paced frame")
        current = index
    check_rate(group, frames, previous, images)


def timings(samples):
    if not len(samples) or not np.all(np.isfinite(samples)) or np.min(samples) < 0:
        raise ValueError("missing or invalid timing samples")
    return {
        "count": len(samples),
        "median": float(np.median(samples)),
        "p95": float(np.percentile(samples, 95)),
        "worst": float(max(samples)),
    }


def benchmark(report, interval=100):
    pss = report["pss"]
    if (
        report["dimensions"] != [4000, 3000, 1100, 825]
        or pss["intervalMs"] != interval
        or not pss["samples"]
        or pss["peak"] != max(pss["stages"].values())
        or not {"load", "save", "readback"} <= pss["stages"].keys()
    ):
        raise ValueError("unexpected image geometry or missing memory sample")
    groups = {}
    for key, batch in report.get("batches", {}).items():
        rows = batch["rows"]
        if len(rows) != {"uncached": 98, "cache": 96, "cold": 10, "add": 12, "remove": 8}[
            key
        ] or any(r["cached"] != (key == "cache") for r in rows):
            raise ValueError("missing edit or unexpected cache reuse")
        groups[key] = {
            "ms": timings([r["ms"] for r in rows]),
            "worker_ms": timings([r["workerMs"] for r in rows]),
            "changed": sum(r["distinct"] for r in rows),
            "fps": batch.get("fps"),
            "elapsed_ms": batch.get("elapsed"),
        }
    if "drag" in report:
        drag = report["drag"]
        if (
            len(drag["starts"]) != 90
            or len(drag["starts"]) != drag["completed"] + drag["cancelled"]
            or len(drag["frames"]) != drag["completed"]
        ):
            raise ValueError("unaccounted paced edit")
        groups["drag"] = {
            "completed": drag["completed"],
            "discarded": drag["discarded"],
            "ms": timings([r["ms"] for r in drag["frames"]]),
            "changed": sum(r["distinct"] for r in drag["frames"]),
            "sent": len(drag["starts"]),
            "fps": drag["fps"],
            "elapsed_ms": drag["elapsed"],
            "cancelled": drag["cancelled"],
        }
    for edit, name in ((False, "save"), (True, "save_while_editing")):
        saves = [row for row in report["saves"] if row["editing"] == edit]
        if len(saves) != 10 or any(not 0 <= row["handoffMs"] <= row["ms"] for row in saves):
            raise ValueError("invalid download handoff")
        groups[name] = timings([row["ms"] for row in saves])
        groups[name]["download_event"] = timings([row["handoffMs"] for row in saves])
        groups[name]["after_event"] = timings([row["ms"] - row["handoffMs"] for row in saves])
    return {
        "chromium": report["chromium"],
        "module": report["moduleName"],
        "pss": report["pss"],
        "timings": groups,
    }


def analyze(args, refs, plan):
    html = current_viewer(args.viewer)
    script = html.split(b"<script>")[1].split(b"</script>")[0]
    manifest = json.loads((MOBILE / "phone.json").read_bytes())
    scores = score(refs, manifest)
    result = {
        "drawSha256": sha(PLAN.read_bytes()),
        "editorSha256": sha(html),
        "solver": plan["solver"],
        "numerical": summarize(scores),
    }
    y = levels(args.source)
    source_crc = crc(y)
    source_hash = sha(args.source.read_bytes())
    result["sourceSha256"] = source_hash
    retained = {}
    if args.ramp:
        ramp = np.arange(65536, dtype=np.uint16)
        truth_ramp = direct(args.ramp, None, ramp, "requested", refs["requested", 480]["scan"][:36])
        if args.noise:
            noisy_y = levels(args.noise_source)
        if args.high_saves or args.high_edits:
            high_y = levels(args.precision / "large.png")
    for backend in ("cpu", "webgl"):
        root = args.browser
        replay = json.loads((root / f"{backend}-test.json").read_bytes())
        bench = json.loads((root / f"{backend}-bench.json").read_bytes())
        for reports in (replay, bench):
            if (
                reports["editorSha256"] != sha(html)
                or reports["sourceSha256"] != source_hash
                or reports["moduleName"] != "strip-simd.wasm"
                or reports["backend"] != backend
                or reports["compositor"] != "swiftshader"
                or reports["requests"] != ["https://offline.invalid/viewer"]
            ):
                raise ValueError("stale browser exercise")
        if args.fallback:
            low = json.loads((args.fallback / f"{backend}-test.json").read_bytes())
            for field in (
                "editorSha256",
                "sourceSha256",
                "backend",
                "requests",
                "moduleName",
                "compositor",
            ):
                if low[field] != replay[field]:
                    raise ValueError(f"stale fallback run, {field} changed")
        identity = plan["files"]["phone.json"]
        actual = verify_cases(bench["records"], scores, identity, bench["moduleName"])
        check_workload(
            bench, list(plan["metol_kbr_g_per_l"]), display_codes(y, actual, stock=True), actual
        )
        images, fallback, scalar = {}, {}, {}
        if args.scalar:
            alt = json.loads((args.scalar / f"{backend}-test.json").read_bytes())
            if alt["moduleName"] != "strip.wasm" or any(
                alt[field] != replay[field]
                for field in ("editorSha256", "sourceSha256", "backend", "requests", "compositor")
            ):
                raise ValueError("stale scalar replay")
            alternate = verify_cases(
                [
                    dict(entry, key=entry["label"], time=entry["seconds"])
                    for entry in alt["exports"]
                ],
                {(k, 480): scores[k, 480] for k in EXPORTS},
                identity,
                alt["moduleName"],
            )
        for key in EXPORTS:
            ref = refs[key, 480]
            truth = direct(args.pixels, args.source, y, key, ref["scan"][:36])
            if args.ramp and key == "requested":
                used = np.isfinite(truth)
                np.testing.assert_allclose(truth[used], truth_ramp[used], rtol=0, atol=1e-10)
            png = root / f"{backend}-{key}.png"
            trace = next(e for e in replay["exports"] if e["label"] == key)
            metadata = {
                "expected_revision": trace["revision"],
                "ref": ref,
                "worker": actual[key, 480],
                "manifest": manifest,
                "script_hash": sha(script),
                "source_crc": source_crc,
            }
            images[key] = verify_photo(
                y, truth, png, root / f"{backend}-{key}-preview.png", metadata
            )
            if args.scalar:
                # The two files must identify their *different* modules. The
                # decoded pixels and selected physics must be identical.
                captured = alternate[key, 480]
                alt_png = args.scalar / f"{backend}-{key}.png"
                scalar[key] = verify_photo(
                    y,
                    truth,
                    alt_png,
                    args.scalar / f"{backend}-{key}-preview.png",
                    {**metadata, "worker": captured, "expected_revision": captured["revision"]},
                )
                if (
                    scalar[key]["sha256"] != captured["sha256"]
                    or scalar[key]["revision"] != captured["revision"]
                    or scalar[key]["storage"] != "rgba16f"
                    or scalar[key]["sha256"] == images[key]["sha256"]
                    or captured["checksum"] == actual[key, 480]["checksum"]
                    or retained.setdefault(("scalar", key), scalar[key]) != scalar[key]
                ):
                    raise ValueError("scalar export provenance or backend mismatch")
                with Image.open(alt_png) as a, Image.open(png) as b:
                    np.testing.assert_array_equal(np.asarray(a), np.asarray(b))
            if args.fallback:
                captured = next(e for e in low["exports"] if e["label"] == key)
                fallback[key] = verify_photo(
                    y,
                    truth,
                    args.fallback / f"{backend}-{key}.png",
                    args.fallback / f"{backend}-{key}-preview.png",
                    {
                        **metadata,
                        "expected_storage": "rgba8",
                        "expected_revision": captured["revision"],
                    },
                )
                if (
                    fallback[key]["storage"] != "rgba8"
                    or images[key]["storage"] != "rgba16f"
                    or fallback[key]["revision"] != captured["revision"]
                    or fallback[key]["sha256"] != captured["sha256"]
                ):
                    raise ValueError("missing precision mode or stale fallback capture")
                if retained.setdefault(("fallback", key), fallback[key]) != fallback[key]:
                    raise ValueError("fallback backend disagreement")
            if args.ramp and key == "requested":
                with Image.open(png) as image:
                    record = json.loads(image.info["Atlas"])
                codes, linear, d1, summary = readout(record, ramp, truth_ramp)
                with (root / f"{backend}-lut.raw").open("rb") as stream:
                    lut = np.frombuffer(stream.read(), dtype="<u2")
                if lut.shape != (65536,) or not np.all(np.diff(lut.astype(int)) >= 0):
                    raise ValueError("bad full lookup")
                summary["export_code_error"] = int(np.abs(codes - lut).max())
                summary["render_pct"] = max_pct(decode(lut, 65535), linear)
                summary["vs_d1_pct"] = max_pct(decode(lut, 65535), d1)
                summary["gray8_limit"] = gray8_limit(linear)
                if (
                    summary["export_code_error"] != 0
                    or summary["render_pct"] >= 0.8
                    or summary["clip_mismatch_levels"]
                    or result.setdefault("ramp", summary) != summary
                ):
                    raise ValueError("inconsistent full lookup")
            if (
                trace["sha256"] != images[key]["sha256"]
                or trace["revision"] != images[key]["revision"]
                or retained.setdefault(key, images[key]) != images[key]
            ):
                raise ValueError("incorrect saved revision or backend disagreement")
        trace = [
            {
                k: v
                for k, v in row.items()
                if k not in {"identity", "workerMs", "estimate", "command"}
            }
            for row in replay["trace"]
        ]
        result[backend] = {
            "trace": trace,
            "images": images,
            "fallback": fallback,
            "scalar": scalar,
            "stats": replay["stats"],
            **benchmark(bench),
        }
        if args.precision:
            high = {}
            for image in PRECISION_CASES:
                meta = {
                    "ref": refs["requested", 480],
                    "worker": actual["requested", 480],
                    "manifest": manifest,
                    "script_hash": sha(script),
                }
                item = verify_precision(
                    args.precision, image, backend, truth_ramp, meta, result["editorSha256"]
                )
                if retained.setdefault(("precision", image), item) != item:
                    raise ValueError("high-precision backend disagreement")
                high[image] = item
            result[backend]["precision"] = high
        for group, folder, path, bits, encoding in (
            ("stress", args.noise, args.noise_source, 8, "deflate-stored"),
            (
                "high_bit_saves",
                args.high_saves,
                args.precision / "large.png" if args.high_saves else None,
                16,
                "deflate",
            ),
            (
                "high_bit_edits",
                args.high_edits,
                args.precision / "large.png" if args.high_edits else None,
                16,
                "deflate",
            ),
        ):
            if not folder:
                continue
            run = json.loads((folder / f"{backend}-bench.json").read_bytes())
            if (
                run["editorSha256"] != sha(html)
                or run["sourceSha256"] == source_hash
                or run["moduleName"] != bench["moduleName"]
                or run["backend"] != backend
                or run["compositor"] != "swiftshader"
                or run["requests"] != bench["requests"]
            ):
                raise ValueError("stale stress exercise or network access")
            stress = {"sourceSha256": run["sourceSha256"], **benchmark(run)}
            if group == "high_bit_edits":
                # The photo affects the histogram, visible levels and output
                # pixels. It must not change any chemical response or draft.
                if run["records"] != bench["records"] or run["chromium"] != bench["chromium"]:
                    raise ValueError("the active RGB16 workload changed the browser or strip")
                check_workload(
                    run,
                    list(plan["metol_kbr_g_per_l"]),
                    display_codes(high_y, actual, stock=True),
                    actual,
                )
                stress["previewCodes"] = run["previewCodes"]
                stress["traceSha256"] = sha((folder / f"{backend}-bench.json").read_bytes())
            elif "batches" in run:
                raise ValueError("expected a save-only stress run")
            if args.ramp:
                if sha(path.read_bytes()) != run["sourceSha256"]:
                    raise ValueError("incorrect stress input")
                pixels = noisy_y if bits == 8 else high_y
                metadata = {
                    "ref": refs["requested", 480],
                    "worker": actual["requested", 480],
                    "manifest": manifest,
                    "script_hash": sha(script),
                    "source_crc": crc(pixels),
                    "source_info": {"decoder": "png-srgb", "bits": bits, "type": 2},
                    "expected_encoding": encoding,
                }
                for edit, label in ((False, "save"), (True, "editing")):
                    last = next(r for r in reversed(run["saves"]) if r["editing"] == edit)
                    item = verify_photo(
                        pixels,
                        truth_ramp,
                        folder / f"{backend}-{label}.png",
                        None,
                        {**metadata, "expected_revision": last["revision"]},
                    )
                    if (
                        item["encoding"] != encoding
                        or last["sha256"] != item["sha256"]
                        or item["revision"] != last["revision"]
                    ):
                        raise ValueError("unexpected stress encoder, contents or revision")
                    stress[label] = item
            result[backend][group] = stress
    return result, scores


def receipt(scores):
    # Portable evidence contains errors and screen decisions only. No responses.
    body = []
    for (k, t), pair in scores.items():
        row = [k, t]
        for item in pair:
            stats = item["stats"]
            row.extend(
                [
                    item["accepted"],
                    item["estimate"],
                    stats["combined_pct"],
                    stats["worst_index"],
                    stats["clip_mismatches"],
                ]
            )
        body.append(row)
    return {
        "solver": FROZEN,
        "manifestSha256": sha((MOBILE / "phone.json").read_bytes()),
        "drawSha256": sha(PLAN.read_bytes()),
        "columns": [
            "draw",
            "seconds",
            *[
                f"{mode}_{key}"
                for mode in ("primary", "refined")
                for key in ("accepted", "estimate_pct", "max_pct", "worst_index", "clip_mismatches")
            ],
        ],
        "rows": body,
    }


def write_receipt(path, scores):
    """One line per curve for review. Preserve every binary64 score as JSON."""
    data = receipt(scores)
    rows = data.pop("rows")
    with path.open("x") as out:
        out.write(json.dumps(data, indent=2, allow_nan=False).removesuffix("\n}"))
        out.write(',\n  "rows": [\n')
        out.write(",\n".join("    " + json.dumps(row, allow_nan=False) for row in rows))
        out.write("\n  ]\n}\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--collect", action="store_true", help="generate direct controls and exit")
    p.add_argument("--pixels", type=Path)
    p.add_argument("--viewer", type=Path)
    p.add_argument("--browser", type=Path)
    p.add_argument("--source", type=Path)
    p.add_argument("--fallback", type=Path)
    p.add_argument("--scalar", type=Path, help="check portable Wasm replay and decoded images")
    p.add_argument("--noise", type=Path)
    p.add_argument("--noise-source", type=Path)
    p.add_argument("--high-saves", type=Path, help="12 MP RGB16 input save benchmarks")
    p.add_argument("--high-edits", type=Path, help="full edit sequence on the 12 MP RGB16 source")
    p.add_argument("--ramp", type=Path)
    p.add_argument("--receipt", type=Path)
    p.add_argument("--precision", type=Path, help="replay 16-bit PNG test inputs and exports")
    args = p.parse_args()
    plan = check_plan()
    if args.collect:
        controls(args.directory, plan, args.workers)
        return
    if not all((args.pixels, args.viewer, args.browser, args.source)):
        p.error("supply --pixels, --viewer, --browser and --source")
    if (args.high_saves or args.high_edits) and not args.precision:
        p.error("supply --precision to check the high-bit save benchmarks")
    if args.precision and not args.ramp:
        p.error("supply --ramp to compare high-bit inputs against direct D1")
    if args.ramp and args.noise and not args.noise_source:
        p.error("supply --noise-source for the dense comparison")
    result, scores = analyze(args, dict(references(args.directory, plan)), plan)
    if args.receipt:
        write_receipt(args.receipt, scores)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
