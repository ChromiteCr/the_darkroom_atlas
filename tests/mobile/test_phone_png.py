"""Native PNG input, actual float surface capability and lossless precision."""

import json
import os
import shutil
import struct
import subprocess
import zlib

import imagecodecs
import numpy as np
import pytest
from PIL import Image
from PIL.PngImagePlugin import PngInfo

from darkroom_atlas.mobile.integrity import _canonical
from darkroom_atlas.mobile.viewer import write_viewer
from tools.check_mobile_png import check as check_stock
from tools.check_phone_editor import (
    check_canvas_png,
    check_worker_receipts,
    local_readout,
    verify_record,
)
from tools.check_phone_offsets import CASES, STOPS, fixture, native_levels
from tools.mobile_reference import ROOT
from tools.phone_photo_reference import PLAN, PRECISION_CASES, crc, current_viewer, levels, sha

NODE = shutil.which("node")
MOBILE = ROOT / "src/darkroom_atlas/mobile"


def chunk(name, payload):
    return (
        struct.pack(">I", len(payload))
        + name
        + payload
        + struct.pack(">I", zlib.crc32(name + payload))
    )


def png(raw, bits, color, shape, *, ancillary=b"", interlace=0):
    h, w = shape
    header = struct.pack(">IIBBBBB", w, h, bits, color, 0, 0, interlace)
    source = zlib.compress(raw)
    # Split across the zlib header, compressed data, checksum and empty chunks.
    blocks = (source[:1], b"", source[1:7], source[7:-1], source[-1:])
    return (
        b"\x89PNG\r\n\x1a\n"
        + chunk(b"IHDR", header)
        + ancillary
        + b"".join(chunk(b"IDAT", block) for block in blocks)
        + chunk(b"IEND", b"")
    )


def filters(pixels, bits):
    """Independent forward filters defined over bytes, including high channels."""
    h, w, c = pixels.shape
    stride = c * (bits // 8)
    rows = pixels.astype(">u2" if bits == 16 else "u1").view("u1").reshape(h, w * stride)
    filtered = bytearray()
    for y, row in enumerate(rows):
        mode = y % 5
        filtered.append(mode)
        for x, v in enumerate(row):
            a = int(row[x - stride]) if x >= stride else 0
            b = int(rows[y - 1, x]) if y else 0
            c = int(rows[y - 1, x - stride]) if y and x >= stride else 0
            estimate = a + b - c
            prediction = min((a, b, c), key=lambda j: abs(j - estimate))
            filtered.append((int(v) - (0, a, b, (a + b) // 2, prediction)[mode]) % 256)
    return bytes(filtered)


def decoder():
    js = (MOBILE / "viewer.js").read_text()
    tone = (MOBILE / "tone.js").read_text()
    return (
        'const fs=require("node:fs"),assert=require("node:assert/strict");\n'
        + js[js.index("const crcTable = ") : js.index("function u32(")]
        + tone[tone.index("const srgb = ") : tone.index("function lookup(")]
        + js[js.index("function dimensions(") : js.index("function status(")]
    )


@pytest.mark.skipif(not NODE, reason="requires Node with Compression Streams")
def test_png_all_row_filters_and_full_precision(tmp_path):
    rng = np.random.default_rng(46243)
    names = []
    for cc, nc in ((0, 1), (2, 3), (4, 2), (6, 4)):
        for bits in (8, 16):
            dtype = "u1" if bits == 8 else "u2"
            samples = rng.integers(0, 2**bits, (10, 37, nc), dtype=dtype)
            if cc in (4, 6):
                samples[:, :, -1] = 2**bits - 1
            raw = filters(samples, bits)
            path = tmp_path / f"test-{cc}-{bits}.png"
            path.write_bytes(png(raw, bits, cc, samples.shape[:2], ancillary=chunk(b"sRGB", b"\0")))
            expected = samples[:, :, 0] if nc == 1 else samples
            np.testing.assert_array_equal(imagecodecs.png_decode(path.read_bytes()), expected)
            names.append([path.name, bits, cc])
            rgb = samples[:, :, :3] if cc in (2, 6) else samples[:, :, :1]
            srgb = rgb.astype(float) / (2**bits - 1)
            linear = np.where(srgb <= 0.04045, srgb / 12.92, ((srgb + 0.055) / 1.055) ** 2.4)
            y = linear @ np.array([0.2126, 0.7152, 0.0722]) if cc in (2, 6) else linear[:, :, 0]
            np.floor(65535 * y + 0.5).astype("<u2").tofile(str(path) + ".u16")
    code = (
        decoder()
        + """
    (async()=>{
      for (const [name,bits,type] of CASES) {
        const bytes=fs.readFileSync(name);
        const record=await readPng(new Blob([bytes]),new AbortController().signal);
        assert.deepEqual(record.input,{decoder:"png-srgb",bits,type});
        assert.equal(record.w,37);assert.equal(record.h,10);
        assert.deepEqual(Buffer.from(record.data.buffer),fs.readFileSync(name+".u16"));
        const values=[], replay=pngRows(record.w,record.h,bits,type);
        // Force every possible block boundary, even before a filter byte.
        const blocks=[];
        for(let i=8;i<bytes.length;) {
          const len=bytes.readUInt32BE(i);
          if(bytes.toString("ascii",i+4,i+8)==="IDAT") blocks.push(bytes.subarray(i+8,i+8+len));
          i+=12+len;
        }
        const stream=require("node:zlib").inflateSync(Buffer.concat(blocks));
        for(const byte of stream) replay.write(Uint8Array.of(byte));
        replay.close();
        assert.deepEqual(replay.data,record.data);
      }
    })().catch(e=>{console.error(e);process.exitCode=1;});
    """.replace("CASES", json.dumps(names))
    )
    subprocess.run([NODE, "-"], input=code, text=True, check=True, cwd=tmp_path, timeout=20)


@pytest.mark.skipif(not NODE, reason="requires Node with Compression Streams")
def test_damaged_unsupported_or_aborted_inputs_never_publish(tmp_path):
    raw = bytes([0, 123, 45, 208, 42])
    original = png(raw, 16, 0, (1, 2))
    altered = bytearray(original)
    altered[altered.index(b"IDAT") + 5] ^= 1
    for name, data in {
        "crc": bytes(altered),
        "truncated": original[:-3],
        "extra": original + b"trailing",
        "short": png(raw[:-1], 16, 0, (1, 2)),
        "extra_row": png(raw * 2, 16, 0, (1, 2)),
        "filter": png(bytes([5]) + raw[1:], 16, 0, (1, 2)),
        "profile": png(raw, 16, 0, (1, 2), ancillary=chunk(b"iCCP", b"profile")),
        "gamma": png(raw, 16, 0, (1, 2), ancillary=chunk(b"gAMA", struct.pack(">I", 100000))),
        "interlace": png(raw, 16, 0, (1, 2), interlace=1),
        "transparent": png(raw, 16, 4, (1, 1)),
        "huge": png(raw, 16, 0, (20000, 20000)),
        "critical": png(raw, 16, 0, (1, 2), ancillary=chunk(b"XLAT", b"")),
    }.items():
        (tmp_path / name).write_bytes(data)
    code = (
        decoder()
        + """
    (async()=>{
      const signal=new AbortController().signal;
      assert.equal(await readPng(new Blob(["JPEG"]),signal),null);
      for(const name of fs.readdirSync(".")) {
        await assert.rejects(readPng(new Blob([fs.readFileSync(name)]),signal),Error,name);
      }
      const aborted=new AbortController(); aborted.abort();
      await assert.rejects(readPng(new Blob([Buffer.from(HEX,"hex")]),aborted.signal),{name:"AbortError"});
    })().catch(e=>{console.error(e);process.exitCode=1;});
    """.replace("HEX", json.dumps(original.hex()))
    )
    subprocess.run([NODE, "-"], input=code, text=True, cwd=tmp_path, check=True, timeout=20)


def test_viewer_must_match_even_when_the_capture_names_that_file(tmp_path):
    file = tmp_path / "editor.html"
    write_viewer(file)
    assert current_viewer(file) == file.read_bytes()
    file.write_bytes(file.read_bytes() + b"<!-- another editor -->")
    with pytest.raises(ValueError, match="differs from this checkout"):
        current_viewer(file)


@pytest.mark.skipif(not NODE, reason="requires Node")
def test_receipts_check_js_numeric_spelling_and_the_exact_key():
    # Python writes this exponent with a leading zero. The worker hashes
    # JSON.stringify, so using the Python serialization would reject it.
    raw = b'{"key":"[1e-7]","input":1e-7}'
    entry = {"record": json.loads(raw), "checksum": sha(raw)}
    check_worker_receipts([entry])
    for variant in (
        {**entry, "checksum": "0" * 64},
        {**entry, "record": {**entry["record"], "input": 2e-7}},
        {"record": entry["record"]},
    ):
        with pytest.raises(ValueError, match="changed worker record"):
            check_worker_receipts([entry, variant])
    # A valid checksum over a number spelled differently inside the key
    # must not represent the key the browser would actually have issued.
    changed = raw.replace(b"[1e-7]", b"[1e-07]")
    with pytest.raises(ValueError, match="noncanonical key"):
        check_worker_receipts([{"record": json.loads(changed), "checksum": sha(changed)}])


def check_local_record(record, checksum, script_hash, revision):
    manifest = json.loads((MOBILE / "phone.json").read_bytes())
    amounts = json.loads((MOBILE / "trix.json").read_bytes())["stock"]
    del amounts["hydroquinone"]
    amounts.update({"metol-sulfate": 1.625, "potassium-bromide": 0.25})
    metadata = {
        "manifest": manifest,
        "worker": record["local"],
        "ref": {"amounts": amounts, "time": 480},
        "source_info": {"decoder": "png-srgb", "bits": 16, "type": 0},
        "source_crc": checksum,
        "script_hash": script_hash,
        "expected_revision": revision,
        "shape": (256, 256),
        "white_pixels": 0,
    }
    verify_record(record, **metadata)
    for patch in (
        {"revision": revision + 1},
        {"revision": True},
        {"preview": {**record["preview"], "width": 257}},
        {"preview": {**record["preview"], "storage": "rgba8"}},
        {"input": {**record["input"], "bits": 8}},
        {"encoding": "deflate-stored"},
        {"readout": "unknown"},
        {"whitePixels": False},
        {"ev": False},
        {"extra": 0},
        {"local": {**record["local"], "checksum": "0" * 64}},
        {"editorSha256": "0" * 64},
        {"exposureHash": "0" * 64},
        {"amounts": {**amounts, "hydroquinone": 0}},
    ):
        forged = {**record, **patch}
        tag = forged.pop("integrity")["format"]
        forged["integrity"] = {
            "format": tag,
            "sha256": sha((tag + "\n" + _canonical(forged)).encode()),
        }
        with pytest.raises(ValueError, match="local PNG"):
            verify_record(forged, **metadata)


@pytest.mark.slow
def test_true_16_bit_gray_input_and_masked_half_constructor(tmp_path):
    chromium = os.environ.get("CHROMIUM")
    if not NODE or not chromium or not shutil.which(chromium):
        pytest.skip("requires Node, Playwright and CHROMIUM")
    if subprocess.run(
        [NODE, "-e", "require.resolve('playwright')"], check=False, capture_output=True
    ).returncode:
        pytest.skip("requires Playwright")
    path = tmp_path / "gray16.png"
    ramp = np.arange(65536, dtype=np.uint16).reshape((256, 256))
    path.write_bytes(imagecodecs.png_encode(ramp))
    expected = levels(path)
    viewer = tmp_path / "editor.html"
    write_viewer(viewer)
    subprocess.run(
        [NODE, ROOT / "tools/check_phone_input.cjs", viewer, path, tmp_path, "--stock"],
        check=True,
        timeout=100,
    )
    for k in ("cpu", "webgl"):
        check_stock(path, tmp_path / f"{k}-stock.png")
        capture = json.loads((tmp_path / f"{k}-precision.json").read_bytes())["capture"]
        assert capture["distinct"] == len(np.unique(expected)) > 45000
        assert capture["crc"] == crc(expected)
        with Image.open(tmp_path / f"{k}-capture.png") as photo:
            record = json.loads(photo.info["Atlas"])
            assert record["version"] == 4
            assert record["preview"]["storage"] == "rgba16f"
            assert record["input"] == {"decoder": "png-srgb", "bits": 16, "type": 0}
            assert record["luminanceCRC32"] == crc(expected)
            assert np.unique(np.asarray(photo)).size > 256
            script = viewer.read_bytes().split(b"<script>", 1)[1].split(b"</script>", 1)[0]
            check_local_record(record, crc(expected), sha(script), capture["revision"])
    assert (tmp_path / "cpu-capture.png").read_bytes() == (
        tmp_path / "webgl-capture.png"
    ).read_bytes()
    stock = tmp_path / "cpu-stock.png"
    with Image.open(stock) as photo:
        out = np.array(photo)
        out[0, 0] += 1
        info = PngInfo()
        info.add_text("Atlas", photo.info["Atlas"])
        info.add(b"sRGB", b"\0")
        changed = tmp_path / "one-code.png"
        Image.fromarray(out).save(changed, pnginfo=info)
    with pytest.raises(ValueError, match="maximum code error 1"):
        check_stock(path, changed)
    reversed_input = tmp_path / "different.png"
    reversed_input.write_bytes(imagecodecs.png_encode(ramp[::-1].copy()))
    with pytest.raises(ValueError, match="luminanceCRC32"):
        check_stock(reversed_input, stock)
    with Image.open(stock) as photo:
        metadata = json.loads(photo.info["Atlas"])
        metadata["revision"] += 1
        info = PngInfo()
        info.add_text("Atlas", json.dumps(metadata))
        info.add(b"sRGB", b"\0")
        changed = tmp_path / "changed.png"
        photo.save(changed, pnginfo=info)
    with pytest.raises(ValueError, match="integrity"):
        check_stock(path, changed)
    # Recomputing an unkeyed checksum must not bless someone else's script.
    metadata["editorSha256"] = "0" * 64
    tag = metadata.pop("integrity")["format"]
    metadata["integrity"] = {
        "format": tag,
        "sha256": sha((tag + "\n" + _canonical(metadata)).encode()),
    }
    info = PngInfo()
    info.add_text("Atlas", json.dumps(metadata))
    info.add(b"sRGB", b"\0")
    with Image.open(stock) as photo:
        photo.save(changed, pnginfo=info)
    with pytest.raises(ValueError, match="editorSha256"):
        check_stock(path, changed)


def test_independent_exposure_mapping_covers_fog_and_both_slider_limits(tmp_path):
    rgb = tmp_path / "source.png"
    rgb.write_bytes(imagecodecs.png_encode(fixture()))
    values = np.unique(levels(rgb))
    assert len(values) == 48 and values[[0, 1, -1]].tolist() == [0, 1, 65535]
    original = native_levels(values)
    assert original[[0, -1]].tolist() == [0, 1]
    assert 0.4 < np.max(abs(original * 65535 - values)) < 0.5
    with pytest.raises(AssertionError):
        native_levels(values[::-1])
    table = json.loads((MOBILE / "trix.json").read_bytes())
    curve = {**table, "curve": table["grid"][2][2][1]}
    # Increasing exposure by 6 stops multiplies linear input by exactly 64.
    small = np.arange(1024)
    _, lower = local_readout({**curve, "ev": -3}, small * 64)
    _, upper = local_readout({**curve, "ev": 3}, small)
    np.testing.assert_array_equal(lower, upper)
    assert np.all(np.diff(upper) >= 0) and upper[0] < upper[-1]


def test_chromium_preview_serialization_distinguishes_a_half_float_tie():
    raw = np.array([[0, 0.50048828125, 1]], dtype=np.float16)
    rgba = np.full((1, 3, 4), 65535, dtype=np.uint16)
    rgba[..., :3] = np.array([0, 32800, 65535])[:, None]
    assert np.rint(float(raw[0, 1]) * 65535) == 32799
    assert check_canvas_png(raw, rgba) == {
        "paired_preview_code_error": 0,
        "preview_png_vs_binary64_codes": 1,
        "preview_png_vs_binary64_pixels": 1,
    }
    rgba[0, 1, 2] = 32799
    with pytest.raises(ValueError, match="PNG and canvas differ"):
        check_canvas_png(raw, rgba)
    with pytest.raises(ValueError, match="depth"):
        check_canvas_png(raw, (rgba >> 8).astype(np.uint8))
    with pytest.raises(ValueError, match="alpha"):
        check_canvas_png(raw, rgba[..., :3])


def test_recorded_rgb16_offsets_match_both_renderers():
    recorded = json.loads(PLAN.with_name("editor-offsets-v4.json").read_bytes())
    draw = json.loads(PLAN.read_bytes())
    assert recorded["drawSha256"] == sha(PLAN.read_bytes())
    assert recorded["manifestSha256"] == draw["files"]["phone.json"]
    assert recorded["levels"] == 48
    for backend in ("cpu", "webgl"):
        assert recorded["serialization"][backend] == {
            "levels": 65536,
            "paired_preview_code_error": 0,
            "preview_png_vs_binary64_codes": 1,
            "preview_png_vs_binary64_pixels": 128,
        }
    rows = recorded["comparisons"]
    assert [(r["case"], r["seconds"], r["ev"]) for r in rows] == [
        (name, seconds, ev) for name, seconds in CASES for ev in STOPS
    ]
    assert len({r["revision"] for r in rows}) == len(rows) == 20
    assert [
        (r["case"], r["seconds"], r["ev"], r["preview_png_vs_binary64_pixels"])
        for r in rows
        if r.get("preview_png_vs_binary64_codes")
    ] == [("joint-00", 600, 3, 576)]
    for row in rows:
        assert row["cached"] == (row["ev"] != STOPS[0])
        assert row["direct_codes"] == 48
        assert row["export_code_error"] == row["paired_preview_code_error"] == 0
        assert row["clip_mismatch_levels"] == 0 and row["numerical_pct"] < 1
        assert max(row["preview_render_pct"], row["export_render_pct"]) < 0.8
        actual = row["unrounded_input"]
        assert 0 < actual["numerical_pct"] < 1
        assert max(actual["preview_render_pct"], actual["export_render_pct"]) < 0.8
    assert max(r["unrounded_input"]["export_render_pct"] for r in rows) > max(
        r["export_render_pct"] for r in rows
    )


def test_archived_high_bit_replay_matches_the_original_numerical_draw():
    directory = ROOT / "docs/research/d1.5"
    report = json.loads((directory / "editor-input-v1.json").read_bytes())
    prior = json.loads((directory / "editor-results-v1.json").read_bytes())
    assert report["editorSha256"] != prior["editorSha256"]
    assert report["drawSha256"] == sha((directory / "editor-draw-v1.json").read_bytes())
    assert all(report[x] == prior[x] for x in ("solver", "numerical", "drawSha256", "sourceSha256"))
    assert report["cpu"]["precision"] == report["webgl"]["precision"]
    for backend in ("cpu", "webgl"):
        data = report[backend]
        assert set(data["precision"]) == set(PRECISION_CASES)
        assert data["precision"]["ramp"]["browser8"]["distinct"] == 256
        assert data["precision"]["ramp"]["browser8"]["peakPct"] > 0.8
        for image in data["precision"].values():
            assert image["storage"] == "rgba16f"
            assert image["export_code_error"] == image["paired_preview_code_error"] == 0
            assert image["clip_mismatch_levels"] == 0
            assert max(image["preview_render_pct"], image["export_render_pct"]) < 0.8
            assert image["numerical_pct"] < 1
        assert data["fallback"]["requested"]["preview_render_pct"] > 0.8
        for bench in (data, data["stress"]):
            assert bench["pss"]["missing"] == 0
            assert bench["pss"]["peak"] == max(bench["pss"]["stages"].values())
            assert "readback" in bench["pss"]["stages"]


@pytest.mark.skipif(not NODE, reason="requires Node")
def test_output_crc_with_unaligned_views_and_tails():
    source = (MOBILE / "viewer.js").read_text()
    code = (
        'const assert=require("node:assert/strict"), zlib=require("node:zlib");\n'
        + source[source.index("function crcBytes(") : source.index("function releaseBytes(")]
        + source[source.index("const crcTable = ") : source.index("async function useStored(")]
        + """
        for (const n of [0,1,2,3,4,5,7,8,9,65534,65535,65536,512064,2097216]) {
          const bytes=Uint8Array.from({length:n+5},(_,i)=>(i*109+(i>>>3))&255);
          for (let offset=0;offset<4;++offset) {
            const data=bytes.subarray(offset,offset+n);
            const [size,label,block,check]=chunk("IDAT",data);
            assert.equal(Buffer.from(size).readUInt32BE(),n);
            assert.equal(block,data);
            const input=Buffer.concat([label,data]);
            const crc=Buffer.from(check).readUInt32BE();
            assert.equal(crc,(crcBytes(0xffffffff,input)^0xffffffff)>>>0);
            if(zlib.crc32) assert.equal(crc,zlib.crc32(input));
          }
        }
        """
    )
    subprocess.run([NODE, "-"], input=code, text=True, check=True, timeout=20)
