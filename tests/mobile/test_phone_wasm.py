"""Check the bundled program, its numerical gate and the offline boundary."""

import base64
import hashlib
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from darkroom_atlas.data.library import Library
from darkroom_atlas.mobile import viewer
from darkroom_atlas.mobile.response import StripSolver
from tools.build_phone import (
    MOBILE,
    MODULES,
    RECEIPT,
    derive_gate,
    encode,
    highlight_safe,
    initial_gate,
    matched_wasm,
)
from tools.mobile_reference import START, metol_only
from tools.phone_model import RECIPE
from tools.phone_strip import Native, Result


def test_assets_csp_and_gate(tmp_path):
    out = tmp_path / "mobile.html"
    viewer.write_viewer(out)
    content = out.read_text()
    manifest = json.loads((MOBILE / "phone.json").read_bytes())
    assert manifest["version"] == 2
    assert set(MODULES) == {"strip.wasm", "strip-simd.wasm"}
    assert manifest["files"]["strip.wasm"] != manifest["files"]["strip-simd.wasm"]
    assert manifest["compiler"]["flags"]["strip-simd.wasm"] == [
        *manifest["compiler"]["flags"]["strip.wasm"],
        "-msimd128",
    ]
    assert manifest["model"]["status"] == "experimental"
    assert manifest["model"]["precision"] == "binary64"
    assert manifest["geometry"]["exposureHash"] == manifest["model"]["exposureHash"]
    assert not ({"grid", "optics", "variants", "curves", "amounts"} & set(manifest))
    assert manifest["process"]["loadCm2"] == [1] * 36
    initial = {**manifest, "gate": initial_gate(manifest["model"])}
    assert derive_gate(initial, RECEIPT.read_bytes()) == manifest["gate"]
    with pytest.raises(ValueError, match="stale"):
        derive_gate({**initial, "tolerance": 1e-2}, RECEIPT.read_bytes())
    altered = json.loads(RECEIPT.read_bytes())
    altered["primary"][0][2] = 1.0
    with pytest.raises(ValueError, match="budget"):
        derive_gate(initial, encode(altered))
    for name, asset in (
        ("build", "phone.json"),
        ("worker", "worker.js"),
        ("wasm", "strip.wasm"),
        ("simd", "strip-simd.wasm"),
    ):
        text = content.split(f'<script id="atlas-{name}" type="application/octet-stream">')[
            1
        ].split("</script>")[0]
        assert base64.b64decode(text, validate=True) == (MOBILE / asset).read_bytes()
    script = content.split("<script>")[1].split("</script>")[0]
    signature = base64.b64encode(hashlib.sha256(script.encode()).digest()).decode()
    assert f"script-src 'sha256-{signature}' 'wasm-unsafe-eval'" in content
    assert "worker-src blob:" in content and "connect-src 'none'" in content
    assert "ATLAS_LOCAL_" not in content
    assert "fetch(" not in content and "XMLHttpRequest" not in content


@pytest.mark.parametrize("name", ["trix.json", *MODULES, "worker.js", "local.js", "tone.js"])
def test_mismatched_assets_never_build(tmp_path, name):
    assets = ("trix.json", *MODULES, "worker.js", "local.js", "tone.js", "phone.json")
    for source in assets:
        shutil.copyfile(MOBILE / source, tmp_path / source)
    path = tmp_path / name
    path.write_bytes(path.read_bytes() + b" ")
    with pytest.raises(ValueError, match="mismatched"):
        viewer._local_bundle(tmp_path, "", (tmp_path / "trix.json").read_bytes())


def test_worker_protocol():
    if not shutil.which("node"):
        pytest.skip("requires Node with Web Crypto")
    subprocess.run(
        ["node", Path(__file__).with_name("worker_protocol.cjs"), MOBILE], check=True, timeout=30
    )


def test_wasm_matches_native_on_both_paths_and_after_refusal(tmp_path, packaged_root):
    if not shutil.which("node") or not shutil.which("cc"):
        pytest.skip("requires Node and a C11 compiler")
    solver = StripSolver(Library(packaged_root), START)
    manifest = json.loads((MOBILE / "phone.json").read_bytes())
    native = Native(tmp_path, solver)
    jobs = []
    for met, br, seconds in [
        (1.625, 0.25, 480),
        (1.5, 0, 480),
        (1.5, 0, 720),
        (1.7700000000000002, 0.156, 480),
    ]:
        amounts = solver.editor.prepare(metol_only(met, br)).amounts
        for refined in (False, True):
            jobs.append(
                {
                    "vector": [amounts.get(key, 0) for key in RECIPE],
                    "seconds": seconds,
                    "refined": refined,
                }
            )
    batch = matched_wasm(MOBILE, manifest, jobs)
    results = batch["results"]
    for job, row in zip(jobs, results, strict=True):
        values = Result.from_buffer_copy(np.asarray(row["values"], dtype=np.float64))
        values.validate()
        expected = native.solve(
            dict(zip(RECIPE, job["vector"], strict=True)),
            job["seconds"],
            manifest["timeCaps"][int(job["refined"])],
        )
        for key in ("density", "bulk", "silver", "halide", "dissolved", "physical"):
            np.testing.assert_allclose(
                getattr(values, key), getattr(expected, key), atol=2e-12, rtol=0
            )
        assert values.discontinuities == job["seconds"] / 30
        if row["accepted"]:
            assert 0 <= row["estimatePct"] < 1
    assert results[0]["accepted"]
    assert not results[2]["accepted"] and results[3]["accepted"]
    assert not results[4]["accepted"] and not results[5]["accepted"]
    assert results[6]["accepted"]


def test_pinned_film_replay_requires_exact_geometry_and_bytes(packaged_root, monkeypatch):
    from tools.build_phone import INPUTS
    from tools.phone_film import Mesh, film_header

    s = StripSolver(Library(packaged_root), START)
    raw = INPUTS.read_bytes()
    manifest = json.loads((MOBILE / "phone.json").read_bytes())
    assert hashlib.sha256(raw).hexdigest() == manifest["fixedFilmSha256"]
    header, meta = film_header(s, frozen=raw)
    assert meta == manifest["geometry"]
    assert hashlib.sha256(header.encode()).hexdigest() == manifest["headerSha256"]["film.h"]
    bad = json.loads(raw)
    bad["arrays"]["capacity"][1] = np.nextafter(bad["arrays"]["capacity"][1], 1)
    with pytest.raises(ValueError, match="stale or corrupt"):
        film_header(s, frozen=encode(bad))
    with pytest.raises(ValueError, match="stale or corrupt"):
        film_header(s, Mesh(), frozen=raw)
    different = s.ev.copy()
    different[0, 0] = np.nextafter(different[0, 0], np.inf)
    monkeypatch.setattr(s, "ev", different)
    with pytest.raises(ValueError, match="stale or corrupt"):
        film_header(s, frozen=raw)


def test_highlight_guard_covers_the_entire_wedge_on_both_attempts():
    manifest = json.loads((MOBILE / "phone.json").read_bytes())
    meta = manifest["model"]
    rule = initial_gate(meta)["highlights"]
    assert rule == manifest["gate"]["highlights"]
    assert rule["cover"] == len(meta["logH"]) == 35
    assert rule["limit"] == 0.99
    low = rule["base"] + rule["gradient"] * np.log10(0.98 / rule["grey"])
    high = rule["base"] + rule["gradient"] * np.log10(1.02 / rule["grey"])
    white = rule["base"] + rule["gradient"] * np.log10(1 / rule["grey"])
    curve = np.full(36, low)
    assert highlight_safe(curve, meta)
    for index in range(36):
        unsafe = curve.copy()
        unsafe[index:] = white
        assert not highlight_safe(unsafe, meta)
        above = curve.copy()
        above[index:] = high
        assert not highlight_safe(above, meta)
    assert not highlight_safe(curve[:-1], meta)
    assert not highlight_safe(np.r_[curve, low], meta)
    assert not highlight_safe(np.r_[curve[:-1], np.nan], meta)
