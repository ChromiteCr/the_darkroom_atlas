"""Assemble a portable offline HTML viewer with no network or server dependency."""

import base64
import hashlib
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

from darkroom_atlas.chemistry.editor import MAX_WORKING_G_PER_L, DeveloperEditor
from darkroom_atlas.data.library import Library
from darkroom_atlas.mobile.integrity import solver_hash
from darkroom_atlas.mobile.response import read_optics
from darkroom_atlas.readout.scan import SCAN_D_REF, SCAN_G_REF, SCAN_Y_REF


def _encode(data: bytes) -> str:
    return base64.b64encode(data).decode("ascii")


def _local_bundle(folder: Path, html: str, table: bytes) -> str:
    """Refuse mixed worker, model, interpolation or numerical-gate builds."""
    raw = (folder / "phone.json").read_bytes()
    manifest = json.loads(raw)
    content = json.loads(table)
    model = {
        k: v
        for k, v in content.items()
        if k not in {"grid", "stock", "optics", "validation", "variants"}
    }
    if (
        manifest.get("version") != 2
        or manifest.get("model") != model
        or model.get("solverHash") != solver_hash()
        or not manifest.get("gate")
        or read_optics(content, model, (36, 4)) is None
    ):
        raise ValueError("stale phone model, rebuild the complete matching strip and worker")
    assets = {
        "trix.json": table,
        **{
            name: (folder / name).read_bytes()
            for name in ("local.js", "worker.js", "tone.js", "strip.wasm", "strip-simd.wasm")
        },
    }
    if manifest.get("files") != {k: hashlib.sha256(v).hexdigest() for k, v in assets.items()}:
        raise ValueError("mismatched phone assets, rebuild with tools/build_phone.py")
    html = html.replace("/* ATLAS_LOCAL */", assets["local.js"].decode("utf-8"))
    html = html.replace("ATLAS_LOCAL_ID", hashlib.sha256(raw).hexdigest())
    html = html.replace("ATLAS_LOCAL_BUILD", _encode(raw))
    html = html.replace("ATLAS_LOCAL_WORKER", _encode(assets["worker.js"]))
    html = html.replace("ATLAS_LOCAL_WASM", _encode(assets["strip.wasm"]))
    return html.replace("ATLAS_LOCAL_SIMD", _encode(assets["strip-simd.wasm"]))


def write_viewer(target: Path) -> None:
    if target.suffix.lower() != ".html":
        raise ValueError("use an .html output file")
    folder = Path(__file__).parent
    table = (folder / "trix.json").read_bytes()
    html = (folder / "viewer.html").read_text(encoding="utf-8")
    html = html.replace("/* ATLAS_SCRIPT */", (folder / "viewer.js").read_text(encoding="utf-8"))
    html = html.replace(
        "/* ATLAS_TONE */", (folder / "tone.js").read_text(encoding="utf-8").rstrip()
    )
    scan = {"density": SCAN_D_REF, "gradient": SCAN_G_REF, "grey": SCAN_Y_REF}
    html = html.replace("ATLAS_SCAN", json.dumps(scan, allow_nan=False))
    catalog = DeveloperEditor(Library(), "d-76").catalog
    ingredients = {
        key: bool(item.rates) for key, item in sorted(catalog.items()) if not item.exclusion
    }
    html = html.replace("ATLAS_INGREDIENTS", json.dumps(ingredients).replace("<", r"\u003c"))
    html = html.replace("ATLAS_MAX_CONCENTRATION", str(MAX_WORKING_G_PER_L))
    html = html.replace("ATLAS_DIGEST", hashlib.sha256(table).hexdigest())
    html = html.replace("ATLAS_TABLE", table.decode().replace("<", r"\u003c"))
    html = _local_bundle(folder, html, table)
    script = html.split("<script>", 1)[1].split("</script>", 1)[0]
    html = html.replace(
        "ATLAS_SCRIPT_HASH", _encode(hashlib.sha256(script.encode("utf-8")).digest())
    )
    target.parent.mkdir(exist_ok=True, parents=True)
    with NamedTemporaryFile(dir=target.parent, delete=False) as stream:
        tmp = Path(stream.name)
        try:
            stream.write(html.encode("utf-8"))
            stream.close()
            # Exclusive creation, even if two processes choose the same target.
            target.hardlink_to(tmp)
        finally:
            tmp.unlink(missing_ok=True)
