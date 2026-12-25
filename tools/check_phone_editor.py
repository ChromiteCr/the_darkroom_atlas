"""Compare post-freeze editor replays, PNGs and previews with fresh D1 controls."""

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import imagecodecs
import numpy as np
from PIL import Image
from scipy.interpolate import PchipInterpolator

from darkroom_atlas.mobile.integrity import _canonical
from darkroom_atlas.readout.scan import SCAN_D_REF, SCAN_G_REF, SCAN_Y_REF, scan_inversion
from tools.build_phone import MOBILE, run_wasm
from tools.check_exposure import javascript
from tools.check_phone_strip import compare
from tools.mobile_editor_draw import FROZEN
from tools.mobile_reference import TIMES, collect, metol_only, model, probes
from tools.phone_photo_reference import EXPORTS, PLAN, PRECISION_CASES, crc, direct, levels, sha
from tools.phone_strip import Result


def check_plan():
    plan = json.loads(PLAN.read_bytes())
    if plan["solver"] != FROZEN:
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
    results = run_wasm(MOBILE / "strip.wasm", manifest, jobs)["results"]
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
                }
            )
    if len(rows) * 2 != len(results):
        raise ValueError("missing Wasm results")
    for expected, actual in zip(scipy, javascript(tests), strict=True):
        np.testing.assert_allclose(actual[0]["probes"], expected, rtol=0, atol=2e-14)
    return rows


def chosen(pair):
    return next((row for row in pair if row["accepted"]), None)


def verify_cases(records, scores, identity):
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
            record["identity"] != identity
            or json.loads(record["key"]) != [identity, key[1], expected["vector"]]
            or record["seconds"] != key[1]
            or record["refined"] != expected["refined"]
            or record["curve"] != expected["curve"]
            or record["bulk"] != expected["bulk"]
            or record["status"] != "experimental"
            or "draft" in entry
        ):
            raise ValueError(f"wrong revision, input or result at {key}")
        np.testing.assert_allclose(record["estimatePct"], expected["estimate"], rtol=0, atol=1e-12)
        if expected["stats"]["combined_pct"] > expected["estimate"]:
            raise ValueError(f"underestimated error at {key}")
    return actual


def summarize(scores):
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
    for key in EXPORTS:
        result[key] = chosen(scores[key, 480])["stats"]["combined_pct"]
    return result


def verify_record(record, ref, worker, manifest, script_hash, source_crc, shape, source_info=None):
    data = dict(record)
    integrity = data.pop("integrity")
    tag = "atlas-png-run-v4"
    expected = {"format": tag, "sha256": sha((tag + "\n" + _canonical(data)).encode())}
    if integrity != expected:
        raise ValueError("PNG run integrity mismatch")
    for key in (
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
    ):
        if data[key] != manifest["model"][key]:
            raise ValueError(f"stale PNG {key}")
    if (
        data["version"] != 4
        or data["input"] != (source_info or {"decoder": "png-srgb", "bits": 8, "type": 2})
        or data["mode"] != "local"
        or data["status"] != "experimental"
        or data["seed"] is not None
        or data["grain"] is not False
        or data["temperatureC"] != 20
        or data["tableSha256"] != manifest["files"]["trix.json"]
        or data["editorSha256"] != script_hash
        or data["amounts"] != ref["amounts"]
        or data["seconds"] != ref["time"]
        or data["curve"] != worker["record"]["curve"]
        or data["local"]
        != {"manifest": manifest, "record": worker["record"], "checksum": worker["checksum"]}
        or data["scan"] != {"density": SCAN_D_REF, "gradient": SCAN_G_REF, "grey": SCAN_Y_REF}
        or data["luminanceCRC32"] != source_crc
        or data["ev"] != 0
        or shape != (data["height"], data["width"])
    ):
        raise ValueError("PNG does not replay the selected result")


def decode(code, max_code):
    s = code.astype(float) / max_code
    return np.where(s < 0.04045, s / 12.92, ((s + 0.055) / 1.055) ** 2.4)


def max_pct(actual, expected):
    if not (np.all(np.isfinite(actual)) and np.all(expected > 0)):
        raise ValueError("invalid readout")
    return float(100 * np.max(np.abs(actual / expected - 1)))


def readout(record, used, truth):
    # This PCHIP implementation is independent of the shipped JS. Only the
    # other input (truth) comes from direct D1 development of each exact code.
    x = record["logH"]
    d = np.asarray(record["curve"])
    h = (used / 65535.0) * (10 / 400) / 0.18
    first = 10 ** x[0]
    pred = PchipInterpolator(x, d[1:], extrapolate=False)(np.log10(np.maximum(h, first)))
    pred[h < first] = np.interp(h[h < first], [0, first], d[:2])
    linear = scan_inversion(pred, record["base"])
    expected = scan_inversion(truth[used], record["base"])
    numerical = max_pct(linear, expected)
    if not numerical < 1:
        raise ValueError("direct image numerical budget exceeded")
    clipped = np.minimum(linear, 1)
    srgb = np.where(clipped <= 0.0031308, 12.92 * clipped, 1.055 * clipped ** (1 / 2.4) - 0.055)
    codes = np.zeros(65536, dtype=np.int32)
    codes[used] = np.rint(srgb * 65535)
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


def verify_photo(y, truth, png, preview, metadata):
    with Image.open(png) as image:
        record = json.loads(image.info["Atlas"])
        actual = np.asarray(image)
        if actual.dtype != np.uint16 or image.info["srgb"] != 0 or y.shape != actual.shape:
            raise ValueError("not a full-size 16-bit sRGB gray PNG")
        verify_record(record, **metadata, shape=y.shape)
    if np.count_nonzero(actual == 65535) != record["whitePixels"]:
        raise ValueError("incorrect white pixel count")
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
    if result["export_code_error"] > 1:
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
    maximum = np.iinfo(rgb.dtype).max
    expected_codes = np.rint(raw.astype(float) * maximum) if floating else raw.astype(float)
    error = np.abs(rgb[:, :, :3].astype(int) - expected_codes[:, :, None])
    result["paired_preview_code_error"] = int(error.max())
    result["storage"] = storage
    if error.max() > 0:
        raise ValueError("preview PNG and canvas differ")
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
        {**meta, "source_crc": checksum, "source_info": info},
    )
    if (
        result["revision"] != capture["capture"]["revision"]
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


def timings(samples):
    return {
        "count": len(samples),
        "median": float(np.median(samples)),
        "p95": float(np.percentile(samples, 95)),
        "worst": float(max(samples)),
    }


def benchmark(report):
    groups = {}
    for key, batch in report.get("batches", {}).items():
        rows = batch["rows"]
        groups[key] = {
            "ms": timings([r["ms"] for r in rows]),
            "worker_ms": timings([r["workerMs"] for r in rows]),
            "changed": sum(r["distinct"] for r in rows),
            "fps": batch.get("fps"),
        }
    if "drag" in report:
        drag = report["drag"]
        groups["drag"] = {
            "ms": timings([r["ms"] for r in drag["frames"]]),
            "changed": sum(r["distinct"] for r in drag["frames"]),
            "sent": len(drag["starts"]),
            "fps": drag["fps"],
            "cancelled": drag["cancelled"],
        }
    for edit, name in ((False, "save"), (True, "save_while_editing")):
        groups[name] = timings([row["ms"] for row in report["saves"] if row["editing"] == edit])
    return {"chromium": report["chromium"], "pss": report["pss"], "timings": groups}


def analyze(args, refs, plan):
    html = args.viewer.read_bytes()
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
    for backend in ("cpu", "webgl"):
        root = args.browser
        replay = json.loads((root / f"{backend}-test.json").read_bytes())
        bench = json.loads((root / f"{backend}-bench.json").read_bytes())
        for reports in (replay, bench):
            if (
                reports["editorSha256"] != sha(html)
                or reports["sourceSha256"] != source_hash
                or reports["backend"] != backend
                or reports["requests"] != ["https://offline.invalid/viewer"]
            ):
                raise ValueError("stale browser exercise")
        if args.fallback:
            low = json.loads((args.fallback / f"{backend}-test.json").read_bytes())
            for field in ("editorSha256", "sourceSha256", "backend", "requests"):
                if low[field] != replay[field]:
                    raise ValueError(f"stale fallback run, {field} changed")
        actual = verify_cases(bench["records"], scores, plan["files"]["phone.json"])
        images, fallback = {}, {}
        for key in EXPORTS:
            ref = refs[key, 480]
            truth = direct(args.pixels, args.source, y, key, ref["scan"][:36])
            if args.ramp and key == "requested":
                used = np.isfinite(truth)
                np.testing.assert_allclose(truth[used], truth_ramp[used], rtol=0, atol=1e-10)
            png = root / f"{backend}-{key}.png"
            metadata = {
                "ref": ref,
                "worker": actual[key, 480],
                "manifest": manifest,
                "script_hash": sha(script),
                "source_crc": source_crc,
            }
            images[key] = verify_photo(
                y, truth, png, root / f"{backend}-{key}-preview.png", metadata
            )
            if args.fallback:
                fallback[key] = verify_photo(
                    y,
                    truth,
                    args.fallback / f"{backend}-{key}.png",
                    args.fallback / f"{backend}-{key}-preview.png",
                    metadata,
                )
                captured = next(e for e in low["exports"] if e["label"] == key)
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
                if (
                    summary["export_code_error"] > 1
                    or summary["render_pct"] >= 0.8
                    or summary["clip_mismatch_levels"]
                    or result.setdefault("ramp", summary) != summary
                ):
                    raise ValueError("inconsistent full lookup")
            trace = next(e for e in replay["exports"] if e["label"] == key)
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
        if args.noise:
            noisy = json.loads((args.noise / f"{backend}-bench.json").read_bytes())
            if noisy["editorSha256"] != sha(html) or noisy["sourceSha256"] == source_hash:
                raise ValueError("stale compression stress exercise")
            stress = {"sourceSha256": noisy["sourceSha256"], **benchmark(noisy)}
            if args.ramp:
                if (
                    sha(args.noise_source.read_bytes()) != noisy["sourceSha256"]
                    or noisy["backend"] != backend
                    or noisy["requests"] != bench["requests"]
                ):
                    raise ValueError("incorrect stress input or network access")
                metadata = {
                    "ref": refs["requested", 480],
                    "worker": actual["requested", 480],
                    "manifest": manifest,
                    "script_hash": sha(script),
                    "source_crc": crc(noisy_y),
                }
                for edit, label in ((False, "save"), (True, "editing")):
                    item = verify_photo(
                        noisy_y, truth_ramp, args.noise / f"{backend}-{label}.png", None, metadata
                    )
                    last = next(r for r in reversed(noisy["saves"]) if r["editing"] == edit)
                    if (
                        item["encoding"] != "deflate-stored"
                        or last["sha256"] != item["sha256"]
                        or item["revision"] != last["revision"]
                    ):
                        raise ValueError("unexpected stress encoder, contents or revision")
                    stress[label] = item
            result[backend]["stress"] = stress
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
    p.add_argument("--noise", type=Path)
    p.add_argument("--noise-source", type=Path)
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
