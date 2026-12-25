"""Exact mode selection, post-freeze coverage and complete offline user flows."""

import json
import os
import shutil
import subprocess
import zlib

import numpy as np
import pytest
from PIL import Image

from darkroom_atlas.mobile.viewer import write_viewer
from tools.check_phone_editor import check_plan, chosen, verify_cases
from tools.mobile_reference import ROOT, TIMES
from tools.phone_photo_reference import PLAN, crc, levels, sha

NODE = shutil.which("node")


def test_independent_draw_is_not_in_the_application(tmp_path):
    plan = check_plan()
    assert (
        sha(PLAN.read_bytes()) == "227d92cc04d30677bede0665c0c2ea63230279781055342d406b7eae5682c39c"
    )
    pairs = plan["metol_kbr_g_per_l"]
    assert pairs["requested"] == [1.625, 0.25]
    assert pairs["removed"] == [2, 0]
    for label, count in (
        ("joint", 64),
        ("near-zero", 8),
        ("maximum", 8),
        ("low-metol", 8),
        ("zero", 8),
    ):
        assert sum(k.startswith(label + "-") for k in pairs) == count
    path = tmp_path / "viewer.html"
    write_viewer(path)
    html = path.read_text()
    for key, (met, br) in pairs.items():
        if key not in {"requested", "removed"}:
            assert key not in html and f"[{met},{br}]" not in html
        assert 1.5 <= met <= 2.5 and 0 <= br <= 0.25
        if key.startswith("zero-"):
            assert br == 0
        if key.startswith("near-zero-"):
            assert 0 < br < 1e-5


@pytest.mark.skipif(not NODE, reason="requires Node")
def test_complete_composition_routing_and_boundaries(tmp_path):
    path = tmp_path / "viewer.html"
    write_viewer(path)
    html = path.read_text()
    js = html.split("<script>")[1].split("</script>")[0]
    table = html.split('<script id="table" type="application/json">')[1].split("</script>")[0]
    source = (
        'const assert=require("node:assert/strict");'
        f"const table={table},settings={{custom:table.variants.off}};"
        + js[js.index("const ingredients = ") : js.index("const stock = ")]
        + js[
            js.index("function sameRecipe") : js.index("for (const id of Object.keys(ingredients))")
        ]
        + """
        for(const met of [1.5,1.625,1.6250000000000002,2,2.5]) {
          for(const br of [0,1e-10,.24999999999999997,.25]) {
            const mix=localFormula(met,br);
            const exact=selectFormula(mix);
            assert.deepEqual(exact,{mode:"local",met,br});
            assert.deepEqual(formula(exact),mix);
            assert.equal("hydroquinone" in mix,false);
            assert.equal("potassium-bromide" in mix,br!==0);
            for(const key of ["sodium-sulfite","borax-pentahydrate","dtpa"]) {
              assert.equal(mix[key],table.stock[key]);
              assert.equal(selectFormula({...mix,[key]:mix[key]+1e-12}).mode,"draft");
            }
          }
        }
        for(const bad of [
          localFormula(1.4999999999999998,0),localFormula(2.5000000000000004,.1),
          localFormula(2,.25000000000000006),{...localFormula(2,.2),hydroquinone:1e-12},
          {...localFormula(2,0),"sodium-bromide":.1}
        ]) assert.equal(selectFormula(bad).mode,"draft");
        assert.equal(selectFormula(table.stock).mode,"grid");
        assert.equal(selectFormula(table.variants.off.amounts).mode,"local");
        assert.equal(selectFormula(table.variants.kbr.amounts).mode,"kbr");
        assert.match(formulaError({"potassium-bromide":.1}),/developing agent/);
        assert.match(formulaError({"hydroquinone":Infinity}),/invalid/);
        assert.match(formulaError({"metol-sulfate":-1}),/invalid/);
        assert.match(solveCommand(localFormula(1.625,.25)),/--set hydroquinone=0 .*metol-sulfate=1.625 .*potassium-bromide=0.25/);
        """
    )
    subprocess.run([NODE, "-"], input=source, text=True, check=True)


def test_reference_reader_uses_opaque_srgb_and_big_endian_crc(tmp_path):
    path = tmp_path / "test.png"
    rgb = np.array([[[0, 0, 0], [255, 255, 255], [255, 0, 0]]], dtype=np.uint8)
    Image.fromarray(rgb).save(path)
    y = levels(path)
    np.testing.assert_array_equal(y, [[0, 65535, 13933]])
    assert crc(y) == zlib.crc32(b"\x00\x00\xff\xff\x36\x6d")
    Image.fromarray(rgb).convert("RGBA").save(path)
    with pytest.raises(ValueError, match="opaque"):
        levels(path)


def test_replay_cannot_omit_drafts_or_relabel_a_result():
    blocked = {"accepted": False}
    accepted = {"accepted": True, "refined": True}
    assert chosen([blocked, accepted]) is accepted
    decisions = {("unresolved", 720): [blocked, blocked]}
    entry = {"key": "unresolved", "time": 720, "draft": "uncertainty"}
    assert verify_cases([entry], decisions, "a") == {("unresolved", 720): entry}
    for cases in ([], [entry, entry]):
        with pytest.raises(ValueError, match="coverage"):
            verify_cases(cases, decisions, "a")
    with pytest.raises(ValueError, match="uncertain"):
        verify_cases([{**entry, "record": {}}], decisions, "a")
    mismatched = {**accepted, "stats": {"clip_mismatches": 1}}
    with pytest.raises(ValueError, match="clipping"):
        verify_cases([entry], {("unresolved", 720): [blocked, mismatched]}, "a")


@pytest.mark.parametrize("version", ("v1", "v4"))
def test_archived_editor_errors_cover_all_cases_and_shown_clipping_decisions(version):
    draw = PLAN.with_name(f"editor-draw-{version}.json")
    plan = json.loads(draw.read_bytes())
    receipt = json.loads(PLAN.with_name(f"editor-errors-{version}.json").read_bytes())
    results = json.loads(PLAN.with_name(f"editor-results-{version}.json").read_bytes())
    assert receipt["solver"] == results["solver"] == plan["solver"]
    assert receipt["manifestSha256"] == plan["files"]["phone.json"]
    assert receipt["drawSha256"] == results["drawSha256"] == sha(draw.read_bytes())
    rows = {(x[0], x[1]): dict(zip(receipt["columns"], x, strict=True)) for x in receipt["rows"]}
    assert len(rows) == len(receipt["rows"])
    assert set(rows) == {(name, t) for name in plan["metol_kbr_g_per_l"] for t in TIMES}
    selected = {}
    for key, row in rows.items():
        for stage in ("primary", "refined"):
            assert 0 <= row[stage + "_max_pct"] < 1
            assert 0 <= row[stage + "_worst_index"] < 176
            if key not in selected and row[stage + "_accepted"]:
                assert row[stage + "_clip_mismatches"] == 0
                assert row[stage + "_max_pct"] <= row[stage + "_estimate_pct"] < 1
                selected[key] = row[stage + "_max_pct"]
        if key[1] == 480:
            assert key in selected
    reported = results["numerical"]["shown"]
    assert len(selected) == reported["curves"]
    assert len(selected) * 176 == reported["points"]
    assert reported["clip_mismatches"] == 0
    assert max(selected.values()) == reported["max"]["combined_pct"]
    assert list(max(selected, key=selected.get)) == reported["worst"]
    assert selected["requested", 480] == results["numerical"]["requested"]
    assert results["cpu"]["images"] == results["webgl"]["images"]
    assert results["ramp"]["direct_codes"] == 65536
    assert results["ramp"]["numerical_pct"] < 1
    assert results["ramp"]["render_pct"] < 0.8
    assert results["ramp"]["clip_mismatch_levels"] == results["ramp"]["export_code_error"] == 0


@pytest.mark.slow
def test_interrupted_editor_and_download(tmp_path):
    chromium = os.environ.get("CHROMIUM")
    if not NODE or not chromium or not shutil.which(chromium):
        pytest.skip("requires Node, Playwright and CHROMIUM")
    if subprocess.run(
        [NODE, "-e", "require.resolve('playwright')"], check=False, capture_output=True
    ).returncode:
        pytest.skip("requires Playwright")
    viewer = tmp_path / "viewer.html"
    write_viewer(viewer)
    subprocess.run(
        [
            NODE,
            ROOT / "tools/check_phone_editor.cjs",
            viewer,
            ROOT / "tests/assets/sample.png",
            tmp_path,
            "--rgba8",
        ],
        check=True,
        timeout=150,
    )
    for label in ("joint-00", "requested", "removed"):
        png = (tmp_path / f"cpu-{label}.png").read_bytes()
        assert png == (tmp_path / f"webgl-{label}.png").read_bytes()
        with Image.open(tmp_path / f"cpu-{label}.png") as image:
            data = json.loads(image.info["Atlas"])
            assert image.mode == "I;16"
            assert data["preview"]["storage"] == "rgba8"
            assert data["local"]["record"]["identity"] == check_plan()["files"]["phone.json"]
            assert data["integrity"]["format"] == "atlas-png-run-v4"


@pytest.mark.skipif(not NODE, reason="requires Node and Web Streams")
def test_stored_stream_boundaries_and_adler(tmp_path):
    """The fast lossless path must be an ordinary, interoperable zlib stream."""
    path = tmp_path / "viewer.html"
    write_viewer(path)
    js = path.read_text().split("<script>")[1].split("</script>")[0]
    code = (
        'const assert=require("node:assert/strict"),zlib=require("node:zlib");'
        + js[js.index("function u32(") : js.index("const encode = ")]
        + js[js.index("function adler(") : js.index("const editorScript = ")]
        + """
        async function run(sizes) {
          const stream=storedStream(), writer=stream.writable.getWriter();
          const out=[], raw=[];
          const done=stream.readable.pipeTo(new WritableStream({write(v){out.push(v);}}));
          for(const size of sizes) {
            const bytes=Uint8Array.from({length:size},(_,i)=>i%5 ? 255 : i%256);
            raw.push(bytes);
            await writer.write(bytes);
          }
          await writer.close();
          await done;
          const data=Buffer.concat(out);
          assert.deepEqual(zlib.inflateSync(data),Buffer.concat(raw));
          data[data.length-1]^=1;
          assert.throws(()=>zlib.inflateSync(data));
        }
        (async()=>{
          for(const parts of [[],[0],[1],[5551,5552,5553],[65534],[65535],[65536],[131070],
              [65535,1,0,65537,512064,2097216]]) await run(parts);
          // Worst input and initial sums for the 5552-byte reduction interval.
          for(const n of [1,7,8,5551,5552,5553,65535,512064]) {
            const data=new Uint8Array(n).fill(255);
            let a=65520,b=65520;
            for(const x of data) { a=(a+x)%65521; b=(b+a)%65521; }
            assert.deepEqual(adler(data,0,n,65520,65520),[a,b]);
          }
        })().catch(e=>{console.error(e);process.exitCode=1;});
        """
    )
    subprocess.run([NODE, "-"], input=code, text=True, check=True, timeout=20)
