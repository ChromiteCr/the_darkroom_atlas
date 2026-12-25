"""Assemble a portable offline HTML viewer with no network or server dependency."""

import hashlib
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

from darkroom_atlas.chemistry.editor import MAX_WORKING_G_PER_L, DeveloperEditor
from darkroom_atlas.data.library import Library
from darkroom_atlas.readout.scan import SCAN_D_REF, SCAN_G_REF, SCAN_Y_REF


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
