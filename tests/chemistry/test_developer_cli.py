import json

from typer.testing import CliRunner

from darkroom_atlas.chemistry.editor import DeveloperEditor, DeveloperRecipe
from darkroom_atlas.cli import app
from darkroom_atlas.data.library import Library


def test_edit_and_replay_cli():
    res = CliRunner().invoke(
        app, ["developer", "d-76", "--set", "hydroquinone=0", "--set", "potassium-bromide=250:mg/L"]
    )
    assert res.exit_code == 0, res.output
    record = json.loads(res.stdout)
    replay = DeveloperEditor(Library(), "d-76").replay(DeveloperRecipe(**record["recipe"]))
    assert replay.amounts["potassium-bromide"] == 0.25
    assert "hydroquinone" not in replay.amounts
    assert record["status"] == "experimental"
    assert record["pH"] == replay.solution.ph


def test_invalid_cli_ingredient():
    for edit in ("foo", "hydroquinone=nan", "potassium-bromide=1:ml", "unknown=50"):
        res = CliRunner().invoke(app, ["developer", "--set", edit])
        assert res.exit_code == 2
        assert "error:" in res.stderr
        assert "Traceback" not in res.output
