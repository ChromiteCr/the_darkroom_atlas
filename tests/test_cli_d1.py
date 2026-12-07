"""``atlas validate``, ``atlas calibrate`` and ``atlas micro``: help, clean one-line failures."""

import pytest
from typer.testing import CliRunner

from darkroom_atlas.cli import app
from darkroom_atlas.data.library import ENV_DATA_ROOT


@pytest.fixture
def cli(monkeypatch):
    monkeypatch.delenv(ENV_DATA_ROOT, raising=False)
    return CliRunner()


def _one_line_error(result):
    assert result.exit_code == 2, result.output
    assert isinstance(result.exception, SystemExit), repr(result.exception)
    assert "Traceback" not in result.output
    lines = result.stderr.strip().splitlines()
    assert len(lines) == 1, result.stderr
    assert lines[0].startswith("error: ")
    return lines[0]


@pytest.mark.parametrize(
    ("command", "words"),
    [
        ("validate", ["--held-out", "--output"]),
        ("calibrate", ["--run-id", "--stages", "--starts", "--max-iterations", "--workers"]),
        ("micro", ["--process", "--net-density"]),
    ],
)
def test_help(cli, command, words):
    result = cli.invoke(app, [command, "--help"])
    assert result.exit_code == 0, result.output
    for word in words:
        assert word in result.stdout


def test_validate_unknown_material(cli, tmp_path):
    result = cli.invoke(app, ["validate", "nope/none", "-o", str(tmp_path / "r")])
    assert "nope/none" in _one_line_error(result)
    assert not (tmp_path / "r").exists()


def test_validate_material_without_pairs(cli, tmp_path):
    result = cli.invoke(app, ["validate", "ideal", "-o", str(tmp_path / "r")])
    assert "unknown material" in _one_line_error(result)


def test_validate_held_out_refused_without_frozen_record(cli, tmp_path):
    result = cli.invoke(
        app, ["validate", "kodak/tri-x-400", "--held-out", "-o", str(tmp_path / "r")]
    )
    assert "frozen" in _one_line_error(result)


def test_calibrate_unknown_stage(cli):
    result = cli.invoke(app, ["calibrate", "--stages", "Z"])
    assert "unknown stage" in _one_line_error(result)


def test_calibrate_bad_starts(cli):
    result = cli.invoke(app, ["calibrate", "--starts", "0"])
    _one_line_error(result)


def test_micro_unknown_material(cli, tmp_path):
    result = cli.invoke(app, ["micro", "nope/none", "-p", "identity", "-o", str(tmp_path)])
    assert "nope/none" in _one_line_error(result)


def test_micro_unknown_process(cli, tmp_path):
    result = cli.invoke(app, ["micro", "kodak/tri-x-400", "-p", "nope", "-o", str(tmp_path)])
    assert "nope" in _one_line_error(result)


def test_validate_partial_report(cli, tmp_path, monkeypatch):
    import numpy as np

    from darkroom_atlas.validate import report
    from darkroom_atlas.validate.sensitometer import StripResult

    def strips(conditions, ctx):
        grid = np.arange(-4.0, 1.0001, 0.05)
        out = []
        for c in conditions:
            d = np.tile(0.1 + 2.0 / (1 + np.exp(-3 * (grid + 1.5))), (len(c.times_s), 1))
            out.append(StripResult(c, grid, np.array(c.times_s), d, d, d[:, 0], d[:, 0]))
        return out

    monkeypatch.setattr(report, "_run_strips", strips)
    out = tmp_path / "r"
    result = cli.invoke(
        app,
        [
            "validate",
            "kodak/tri-x-400",
            "--pair",
            "d-76",
            "--only",
            "char-35mm-d76-08min",
            "-o",
            str(out),
        ],
    )
    assert result.exit_code == 0, result.output
    assert (out / "report.md").is_file() and "report:" in result.stdout
