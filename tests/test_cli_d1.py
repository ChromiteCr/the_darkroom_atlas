"""``atlas validate``, ``atlas calibrate`` and ``atlas micro``: help, clean one-line failures."""

import pytest
from typer.testing import CliRunner

from darkroom_atlas.cli import app


@pytest.fixture
def cli():
    # $DARKROOM_ATLAS_DATA is the session's data root (tests/conftest.py): the packaged data
    # before any calibration, without calibration records.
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
        (
            "calibrate",
            [
                "--run-id",
                "--stages",
                "--starts",
                "--workers",
                "--start",
                "--checkpoint",
                "--explore-iterations",
                "--refine-iterations",
                "--max-rounds",
                "--bc-rounds",
                "--profile-limits",
                "--profile-points",
            ],
        ),
        ("micro", ["--process", "--net-density"]),
        ("write-back", ["--run-id", "--data"]),
        ("freeze", ["--run-id", "--data"]),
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
        app, ["validate", "kodak/t-max-100", "--held-out", "-o", str(tmp_path / "r")]
    )
    assert "frozen" in _one_line_error(result)


def test_calibrate_unknown_stage(cli):
    result = cli.invoke(app, ["calibrate", "--stages", "Z"])
    assert "unknown stage" in _one_line_error(result)


def test_calibrate_bad_starts(cli):
    result = cli.invoke(app, ["calibrate", "--starts", "0"])
    _one_line_error(result)


@pytest.mark.parametrize(
    "arguments",
    [
        ["--explore-iterations", "0"],
        ["--refine-iterations", "0"],
        ["--max-rounds", "0"],
        ["--bc-rounds", "0"],
        ["--profile-limits", "4"],
        ["--profile-limits", "a,b"],
        ["--profile-points", "1"],
    ],
)
def test_calibrate_bad_budget(cli, arguments):
    result = cli.invoke(app, ["calibrate", *arguments])
    assert arguments[0] in _one_line_error(result)


@pytest.mark.parametrize("command", ["write-back", "freeze"])
def test_record_commands_without_a_record(cli, tmp_path, command):
    import shutil

    from darkroom_atlas.data.library import Library

    root = tmp_path / "data"
    shutil.copytree(Library().root, root)
    shutil.rmtree(root / "calibration", ignore_errors=True)
    result = cli.invoke(app, [command, "--data", str(root)])
    assert "no calibration record" in _one_line_error(result)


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


def test_micro_writes_png_and_granularity(cli, tmp_path, monkeypatch):
    import numpy as np
    from PIL import Image

    from darkroom_atlas import cli as cli_module
    from darkroom_atlas.micro import measure
    from darkroom_atlas.micro.grains import GrainSet
    from darkroom_atlas.validate.metrics import GranularityResult

    def patch(condition, ctx, *, net_density, patch_um, seed):
        n = 3
        grains = GrainSet(
            x_um=np.array([100.0, 250.0, 400.0]),
            y_um=np.array([100.0, 250.0, 400.0]),
            depth_index=np.zeros(n, dtype=np.int64),
            size_class=np.zeros(n, dtype=np.int64),
            cluster_size=np.full(n, 2, dtype=np.int64),
            init_time_s=np.ones(n),
            developed_fraction=np.ones(n),
        )
        return grains, np.array([400.0])

    monkeypatch.setattr(cli_module, "_micro_patch", patch)
    monkeypatch.setattr(
        measure,
        "micro_granularity",
        lambda *a, **k: GranularityResult(8.1, 0.2, float("nan"), 1.0, 1600),
    )
    result = cli.invoke(
        app,
        [
            "micro",
            "kodak/tri-x-400",
            "-p",
            "kodak/tri-x-400/d-76-stock-20c-large-tank-8min",
            "-o",
            str(tmp_path),
        ],
    )
    assert result.exit_code == 0, result.output
    assert "granularity: 8.1" in result.stdout and "image:" in result.stdout
    pngs = list(tmp_path.glob("*.png"))
    assert len(pngs) == 1
    with Image.open(pngs[0]) as im:
        assert im.size == (1000, 1000)
        assert np.asarray(im).min() == 0 and np.asarray(im).max() == 255
