import hashlib
import json
from pathlib import Path

import pytest
from typer.testing import CliRunner

from darkroom_atlas.cli import app
from darkroom_atlas.mobile.viewer import write_viewer


def test_viewer_cli_bundles_complete_table_and_script(tmp_path):
    path = tmp_path / "portable" / "editor.html"
    result = CliRunner().invoke(app, ["mobile-preview", str(path)])
    assert result.exit_code == 0, result.output
    html = path.read_text(encoding="utf-8")
    raw = html.split('<script id="table" type="application/json">')[1].split("</script>")[0]
    assert hashlib.sha256(raw.encode()).hexdigest() in html
    assert json.loads(raw)["status"] == "experimental"
    assert "<script src=" not in html and "ATLAS_SCRIPT" not in html
    assert "default-src 'none'" in html
    assert "fetch(" not in html
    assert "CompressionStream" in html
    assert "WebGL 2" in html
    catalog = json.loads(html.split("const ingredients = ")[1].split(";")[0])
    assert catalog["metol-sulfate"] and catalog["hydroquinone"]
    assert not catalog["potassium-bromide"]
    assert "bromide" not in catalog and "borate" not in catalog


def test_viewer_never_overwrites_existing_files(tmp_path):
    path = tmp_path / "editor.html"
    path.write_text("keep")
    with pytest.raises(FileExistsError):
        write_viewer(path)
    assert path.read_text() == "keep"
    with pytest.raises(ValueError):
        write_viewer(Path("data.yaml"))
    assert list(tmp_path.iterdir()) == [path]


def test_javascript_response_matches_reference_scan(tmp_path):
    """Independent D1 readout check for a new recipe across the entire luminance LUT."""
    import shutil
    import subprocess

    import numpy as np
    from scipy.interpolate import PchipInterpolator

    from darkroom_atlas.mobile import response
    from darkroom_atlas.readout.scan import scan_inversion

    node = shutil.which("node")
    if not node:
        pytest.skip("requires Node to test the standalone script")
    path = tmp_path / "atlas.html"
    write_viewer(path)
    html = path.read_text(encoding="utf-8")
    js = Path(response.__file__).with_name("tone.js").read_text()
    assert js.strip() in html
    raw = html.split('<script id="table" type="application/json">')[1].split("</script>")[0]
    scan = html.split("const scan = ")[1].split(";")[0]
    script = (
        f"const table={raw}, scan={scan};"
        + js
        + """
        const {curve}=response({mode:'grid',met:1.625,hq:5.25,time:2});
        process.stdout.write(Buffer.from(lookup(curve,-0.5).buffer));
        """
    )
    data = subprocess.run([node, "-"], input=script.encode(), capture_output=True, check=True)
    actual = np.frombuffer(data.stdout, dtype=np.uint16)
    table = json.loads(raw)
    weights = response.cubic_weights
    d = np.einsum("ijtk,i,j->tk", table["grid"], weights(0.5), weights(2.5))[2]
    h = np.linspace(0, 1, 65536) * 10 / 400 / 0.18 * 2**-0.5
    low = 10 ** table["logH"][0]
    density = PchipInterpolator(table["logH"], d[1:])(np.log10(np.maximum(h, low)))
    density[h < low] = np.interp(h[h < low], [0, low], d[:2])
    linear = np.minimum(1, scan_inversion(density, table["base"]))
    srgb = np.where(linear <= 0.0031308, linear * 12.92, 1.055 * linear ** (1 / 2.4) - 0.055)
    np.testing.assert_allclose(actual, np.rint(65535 * srgb), atol=1, rtol=0)


@pytest.mark.slow
def test_host_strip_integrity_in_offline_script(tmp_path, packaged_root):
    """A valid direct strip must survive Python -> JSON -> browser -> JSON."""
    import shutil
    import subprocess

    node = shutil.which("node")
    if not node:
        pytest.skip("requires Node with Web Crypto")
    start = Path(__file__).resolve().parents[2] / "docs/research/d1/d1-start-values.json"
    result = CliRunner().invoke(
        app,
        [
            "mobile-curve",
            "--data",
            str(packaged_root),
            "--start",
            str(start),
            "--set",
            "hydroquinone=0.25",
        ],
    )
    assert result.exit_code == 0, result.output
    path = tmp_path / "viewer.html"
    write_viewer(path)
    html = path.read_text(encoding="utf-8")
    raw = html.split('<script id="table" type="application/json">')[1].split("</script>")[0]
    js = html.split("<script>")[1].split("</script>")[0]
    script = (
        'const assert = require("node:assert/strict");\n'
        f"const table={raw}, valid={result.stdout.strip()};\n"
        + js[js.index("const ingredients = ") : js.index("const stock = ")]
        + js[js.index("function validateCurve") : js.index("const srgb = ")]
        + js[js.index("function sameRecipe") : js.index("function selectFormula")]
        + js[js.index("function hex(") : js.index('$("curve").onchange')]
        + """
        const encode = s => new TextEncoder().encode(s);
        const settings = {mode:"draft",draft:{...table.stock,hydroquinone:0.25}};
        (async()=>{
          const {stock,variants,validation,grid,optics,...meta} = table;
          const fake = {...meta,amounts:settings.draft,curves:variants.off.curves};
          await assert.rejects(checkImported(fake));
          await assert.rejects(checkImported({...valid,curves:variants.off.curves}),/checksum/);
          await assert.rejects(checkImported({...valid,exposureHash:"stale"}),/metadata/);
          await assert.rejects(checkImported({...valid,integrity:{}}),/integrity/);
          const reversed = Object.fromEntries(Object.entries(valid).reverse());
          const accepted = await checkImported(reversed);
          assert.deepEqual(JSON.parse(JSON.stringify(accepted)),valid);
          assert.ok(Object.isFrozen(accepted.curves[0]));
          settings.draft.hydroquinone = 0.5;
          await assert.rejects(checkImported(valid),/draft/);
          await assert.rejects(checkImported({...valid,amounts:settings.draft}),/checksum/);
        })().catch(err=>{console.error(err);process.exitCode=1;});
        """
    )
    subprocess.run([node, "-"], input=script, text=True, check=True)
