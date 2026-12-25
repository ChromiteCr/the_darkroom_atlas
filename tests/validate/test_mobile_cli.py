import json
from pathlib import Path

from typer.testing import CliRunner

from darkroom_atlas.cli import app


def test_assess_example():
    path = Path(__file__).resolve().parents[2] / "docs/d1.5-measurement-example.json"
    result = CliRunner().invoke(app, ["assess-mobile", str(path)])
    assert result.exit_code == 1, result.output
    report = json.loads(result.stdout)
    assert report["status"] == "experimental"
    assert not report["passed"]
    assert any("highlight" in r for r in report["reasons"])


def test_assess_invalid_json(tmp_path):
    path = tmp_path / "bad.json"
    path.write_text("{")
    result = CliRunner().invoke(app, ["assess-mobile", str(path)])
    assert result.exit_code == 2
    assert "error:" in result.stderr
    assert "Traceback" not in result.output
