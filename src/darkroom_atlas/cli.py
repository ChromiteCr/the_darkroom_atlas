"""The ``atlas`` command line.

* ``atlas run INPUT -m MATERIAL -p PROCESS -o DIR``: run an image through a material and a
  process (:func:`darkroom_atlas.runner.run_image`) and print where the image and its run
  manifest were written, then any warnings.
  ``--format``, ``--profile``, ``--workers``, ``--memory-gb``, ``--scratch`` and
  ``--keep-scratch`` set the D1 options of :func:`~darkroom_atlas.runner.run_image`.
* ``atlas check-data``: check every file of the data library and print each problem.
* ``atlas validate MATERIAL [--held-out] [-o DIR]``: write the validation report of a film
  (:func:`darkroom_atlas.validate.report.validation_report`).
* ``atlas calibrate``: run the calibration stages (:mod:`darkroom_atlas.calibrate.fit`).
* ``atlas micro MATERIAL -p PROCESS``: render a 0.5 mm microscope-mode patch to a PNG and
  print its RMS granularity (:mod:`darkroom_atlas.micro`).

Errors the user can fix (an unknown material, process or readout device, a missing input,
a bad ``--data`` directory, an output path that is a file, an invalid setting) are printed
to stderr as ``error: <message>`` without a traceback, and the command exits with
:data:`EXIT_USAGE` (2). ``check-data`` exits with :data:`EXIT_PROBLEMS` (1) when the library
has problems.
"""

from collections.abc import Mapping
from datetime import UTC, datetime
from pathlib import Path
from typing import Annotated, NoReturn

import typer

from darkroom_atlas.data.library import DataError, Library
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.registry import RegistryError
from darkroom_atlas.runner import DEFAULT_ISO, manifest_path, run_image

__all__ = ["EXIT_PROBLEMS", "EXIT_USAGE", "app"]

EXIT_USAGE = 2
"""Exit code for errors in what the user asked for (names, paths, settings)."""

EXIT_PROBLEMS = 1
"""Exit code of ``check-data`` when the library has problems."""

app = typer.Typer(
    name="atlas",
    help="The Darkroom Atlas: physically based film exposure, development and readout.",
    no_args_is_help=True,
    add_completion=False,
    pretty_exceptions_show_locals=False,
)

DataOption = Annotated[
    Path | None,
    typer.Option(
        "--data",
        help="Data library directory (default: $DARKROOM_ATLAS_DATA, else the repository's data/).",
        show_default=False,
    ),
]


@app.command("run")
def run_command(
    input_path: Annotated[
        Path,
        typer.Argument(
            metavar="INPUT", help="Input image (PNG, TIFF or JPEG).", show_default=False
        ),
    ],
    material: Annotated[
        str, typer.Option("--material", "-m", help="Material id, e.g. ideal.", show_default=False)
    ],
    process: Annotated[
        str, typer.Option("--process", "-p", help="Process id, e.g. identity.", show_default=False)
    ],
    output: Annotated[
        Path,
        typer.Option(
            "--output", "-o", help="Output directory (created if missing).", show_default=False
        ),
    ],
    readout: Annotated[
        str | None,
        typer.Option(
            "--readout", "-r", help="Readout device (default: the material's).", show_default=False
        ),
    ] = None,
    illuminant: Annotated[
        str, typer.Option("--illuminant", help="Scene illuminant: D65, D50, A or E.")
    ] = "D65",
    iso: Annotated[
        float | None,
        typer.Option(
            "--iso",
            help=f"Metering ISO (default: the material's, else {DEFAULT_ISO:g}).",
            show_default=False,
        ),
    ] = None,
    ev: Annotated[float, typer.Option("--ev", help="Exposure compensation in stops.")] = 0.0,
    time_s: Annotated[float, typer.Option("--time", help="Exposure time in seconds.")] = 1 / 125,
    seed: Annotated[int, typer.Option("--seed", help="Seed of all random numbers.")] = 0,
    tile: Annotated[
        int | None,
        typer.Option(
            "--tile",
            help="Tile size in pixels for processing (default: no tiling).",
            show_default=False,
        ),
    ] = None,
    long_edge_mm: Annotated[
        float, typer.Option("--long-edge-mm", help="Long edge of the frame on the film, mm.")
    ] = 36.0,
    film_format: Annotated[
        str | None,
        typer.Option(
            "--format", help="Film format, e.g. 135 (default: the material's).", show_default=False
        ),
    ] = None,
    profile: Annotated[
        str, typer.Option("--profile", help="Discretisation: image, calibration or reference.")
    ] = "image",
    workers: Annotated[
        int | None,
        typer.Option(
            "--workers",
            help="Worker processes (default: as many as the memory budget allows).",
            show_default=False,
        ),
    ] = None,
    memory_gb: Annotated[float, typer.Option("--memory-gb", help="Memory budget in GB.")] = 6.0,
    scratch: Annotated[
        Path | None,
        typer.Option(
            "--scratch",
            help="Directory for the run's temporary files (default: the system's).",
            show_default=False,
        ),
    ] = None,
    keep_scratch: Annotated[
        bool, typer.Option("--keep-scratch", help="Keep the run's temporary files.")
    ] = False,
    data: DataOption = None,
) -> None:
    """Run an image through a material and a process; write the image and its run manifest."""
    try:
        out_path, manifest = run_image(
            input_path,
            output,
            material_id=material,
            process_id=process,
            readout_device=readout,
            illuminant=illuminant,
            iso=iso,
            ev=ev,
            time_s=time_s,
            seed=seed,
            tile_px=tile,
            long_edge_mm=long_edge_mm,
            library=Library(data),
            film_format=film_format,
            profile=profile,
            workers=workers,
            memory_budget_gb=memory_gb,
            scratch_dir=scratch,
            keep_scratch=keep_scratch,
        )
    except (DataError, RegistryError, OSError, ValueError) as exc:
        _fail(exc)
    typer.echo(f"image:    {out_path}")
    typer.echo(f"manifest: {manifest_path(out_path)}")
    typer.echo(f"recipe:   {manifest.recipe_hash()}")
    for warning in manifest.warnings:
        typer.echo(f"warning: {warning}", err=True)


@app.command("check-data")
def check_data_command(data: DataOption = None) -> None:
    """Check every file of the data library; print each problem, or OK and what was found."""
    try:
        library = Library(data)
    except DataError as exc:
        _fail(exc)
    problems = library.validate()
    if problems:
        for problem in problems:
            typer.echo(problem)
        typer.echo(f"{_count(len(problems), 'problem')} in {library.root}", err=True)
        raise typer.Exit(EXIT_PROBLEMS)
    counts = ", ".join(
        [
            _count(len(library.ids("material")), "material"),
            _count(len(library.ids("bath")), "bath"),
            _count(len(library.ids("process")), "process", "processes"),
            _count(len(library.species()), "species", "species"),
        ]
    )
    typer.echo(f"OK: {library.root}: {counts}")


ValidateErrors = (DataError, RegistryError, OSError, ValueError, LookupError, RuntimeError)


@app.command("validate")
def validate_command(
    material: Annotated[
        str, typer.Argument(help="Film id, e.g. kodak/tri-x-400.", show_default=False)
    ],
    held_out: Annotated[
        bool,
        typer.Option(
            "--held-out",
            help="The one-time held-out evaluation (needs a frozen calibration record).",
        ),
    ] = False,
    after_unblinding: Annotated[
        bool, typer.Option("--after-unblinding", help="Mark a repeated held-out evaluation.")
    ] = False,
    output: Annotated[
        Path | None,
        typer.Option("--output", "-o", help="Report directory (default: validation/<material>)."),
    ] = None,
    run_id: Annotated[
        str | None,
        typer.Option("--run-id", help="Calibration record (default: the newest)."),
    ] = None,
    pair: Annotated[
        list[str] | None,
        typer.Option("--pair", help="Only this developer (repeatable): a quick partial report."),
    ] = None,
    only: Annotated[
        list[str] | None,
        typer.Option("--only", help="Only metrics whose id contains this text (repeatable)."),
    ] = None,
    profile: Annotated[
        str, typer.Option("--profile", help="Discretisation: image, calibration or reference.")
    ] = "calibration",
    workers: Annotated[int, typer.Option("--workers", help="Worker processes.")] = 1,
    memory_gb: Annotated[float, typer.Option("--memory-gb", help="Memory budget in GB.")] = 6.0,
    data: DataOption = None,
) -> None:
    """Write the validation report (report.md, SVG figures, CSV curves) of a film."""
    from darkroom_atlas.validate.report import FreezeError, validation_report

    try:
        library = Library(data)
        library.material(material)
        ctx = RunContext(
            library=library, profile=profile, workers=workers, memory_budget_gb=memory_gb
        )
        path = validation_report(
            material,
            ctx,
            output if output is not None else Path("validation") / material,
            held_out=held_out,
            after_unblinding=after_unblinding,
            run_id=run_id,
            pairs=pair,
            only=only,
        )
    except (FreezeError, *ValidateErrors) as exc:
        _fail(exc)
    typer.echo(f"report: {path}")


def _stage_names(stages: str | None) -> list[str]:
    from darkroom_atlas.data.models import StageRecord

    known = list(StageRecord.model_fields["name"].annotation.__args__)  # type: ignore[union-attr]
    if stages is None:
        return known
    chosen = []
    for part in (p.strip() for p in stages.split(",") if p.strip()):
        hits = [k for k in known if k == part or k.split("_", 1)[0] == part]
        if len(hits) != 1:
            raise ValueError(f"unknown stage {part!r}; stages: {', '.join(known)}")
        chosen.append(hits[0])
    return chosen


def _profile_limits(text: str) -> tuple[int, int]:
    parts = [p.strip() for p in text.split(",")]
    if len(parts) != 2 or not all(p.isdigit() for p in parts):
        raise ValueError(f"--profile-limits takes two counts such as 4,6, got {text!r}")
    return int(parts[0]), int(parts[1])


@app.command("calibrate")
def calibrate_command(
    run_id: Annotated[
        str | None,
        typer.Option("--run-id", help="Record id (default: d1-<UTC time>).", show_default=False),
    ] = None,
    stages: Annotated[
        str | None,
        typer.Option(
            "--stages",
            help="Comma-separated stages to run alone, e.g. C,D (default: the whole calibration).",
            show_default=False,
        ),
    ] = None,
    starts: Annotated[int, typer.Option("--starts", help="Starting points per stage.")] = 8,
    explore_iterations: Annotated[
        int,
        typer.Option("--explore-iterations", help="Robust-loss iterations per starting point."),
    ] = 10,
    refine_iterations: Annotated[
        int,
        typer.Option("--refine-iterations", help="Further iterations for the best starts."),
    ] = 20,
    max_rounds: Annotated[
        int, typer.Option("--max-rounds", help="Block-coordinate rounds of stage E at most.")
    ] = 5,
    bc_rounds: Annotated[
        int, typer.Option("--bc-rounds", help="Alternations of stages B and C (whole run).")
    ] = 2,
    profile_limits: Annotated[
        str,
        typer.Option(
            "--profile-limits",
            help="Profile likelihoods of stage F at most: chemistry block, each film block.",
        ),
    ] = "4,6",
    profile_points: Annotated[
        int, typer.Option("--profile-points", help="Points of one profile likelihood.")
    ] = 8,
    workers: Annotated[int, typer.Option("--workers", help="Worker processes.")] = 1,
    memory_gb: Annotated[float, typer.Option("--memory-gb", help="Memory budget in GB.")] = 6.0,
    start: Annotated[
        Path | None,
        typer.Option(
            "--start",
            help="JSON file with a 'values' object (parameter name to value): every fit "
            "starts from these values and no multi-start is run.",
            show_default=False,
        ),
    ] = None,
    checkpoint: Annotated[
        Path | None,
        typer.Option(
            "--checkpoint",
            help="JSON file rewritten after every fit with the current values, in the form "
            "that --start reads: a run that stopped can be started again from it.",
            show_default=False,
        ),
    ] = None,
    data: DataOption = None,
) -> None:
    """Calibrate the model on the training data; write the calibration record.

    Progress (stage, iteration, chi2, seconds) goes to stderr. The worker processes of
    ``--workers`` simulate the strips; each strip itself runs in one process. The defaults of
    the iteration, round and profile options are the budget of spec D1 7.3 to 7.5; smaller
    values make a run affordable and are written into the record. The record is written when
    the whole run has ended; ``--checkpoint`` keeps the values of the fits that are done.
    """
    try:
        names = _stage_names(stages)
        from darkroom_atlas.calibrate.fit import (
            calibrate,
            load_start_values,
            run_stage,
            start_library,
            write_start_values,
        )
        from darkroom_atlas.calibrate.objective import worker_pool
        from darkroom_atlas.validate.report import write_record
        from darkroom_atlas.validate.splits import TrainingLibrary

        library = Library(data)
        if starts < 1 or workers < 1:
            raise ValueError("--starts and --workers must be at least 1")
        if explore_iterations < 1 or refine_iterations < 1 or max_rounds < 1 or bc_rounds < 1:
            raise ValueError(
                "--explore-iterations, --refine-iterations, --max-rounds and --bc-rounds must "
                "be at least 1"
            )
        limits = _profile_limits(profile_limits)
        if profile_points < 2:
            raise ValueError("--profile-points must be at least 2")
        training = TrainingLibrary(library)
        # The pool of the calibration is the parallel level; a strip does not open its own.
        ctx = RunContext(library=training, profile="calibration", memory_budget_gb=memory_gb)
        given = load_start_values(start) if start is not None else None

        def progress(message: str) -> None:
            typer.echo(message, err=True)

        budget = {
            "explore_iterations": explore_iterations,
            "refine_iterations": refine_iterations,
        }
        if stages is not None:
            options = {"starts": starts, "workers": workers, "progress": progress, **budget}
            base = training
            if given is not None:  # each stage starts from the given values, on its own
                base = start_library(training, given)
                options.update(starts=1, start_given=tuple(given))
            with worker_pool(workers):
                for name in names:
                    extra = {"max_rounds": max_rounds} if name.startswith("E") else {}
                    rec = run_stage(name, base, ctx, **options, **extra)
                    typer.echo(
                        f"{rec.name}: chi2 {rec.chi2:.6g}, {rec.n_parameters} parameters, "
                        f"{'converged' if rec.converged else 'not converged'}"
                    )
            return
        new_id = run_id or f"d1-{datetime.now(UTC):%Y%m%d-%H%M%S}"
        target = library.root / "calibration" / f"{new_id}.yaml"
        if target.exists():
            raise ValueError(f"{target} exists; give another --run-id")

        def keep(label: str, values: Mapping[str, float]) -> None:
            write_start_values(checkpoint, values, note=f"atlas calibrate {new_id}: after {label}")

        record = calibrate(
            training,
            ctx,
            run_id=new_id,
            starts=starts,
            workers=workers,
            start=given,
            progress=progress,
            max_rounds=max_rounds,
            bc_rounds=bc_rounds,
            profile_limits=limits,
            profile_points=profile_points,
            checkpoint=keep if checkpoint is not None else None,
            **budget,
        )
        typer.echo(f"record: {write_record(library, record)}")
    except (ImportError, *ValidateErrors) as exc:
        _fail(exc)


RunIdOption = Annotated[
    str | None,
    typer.Option("--run-id", help="Calibration record (default: the newest).", show_default=False),
]


@app.command("write-back")
def write_back_command(run_id: RunIdOption = None, data: DataOption = None) -> None:
    """Write a calibration record's values into the data files (source: fitted or assumed)."""
    from darkroom_atlas.validate.report import FreezeError

    try:
        from darkroom_atlas.calibrate.writeback import write_back
        from darkroom_atlas.validate.report import _latest_record, _unwritten

        library = Library(data)
        record = _latest_record(library, run_id)
        if record is None:
            raise ValueError("no calibration record to write back")
        if record.frozen:
            raise ValueError(f"record {record.run_id!r} is frozen; its values are already written")
        if record.parameters and not _unwritten(record, library):
            # a second pass would fold s_abs into the unfitted absorption values twice
            raise ValueError(f"record {record.run_id!r} is already written back")
        written = write_back(record, library.root)
    except (ImportError, FreezeError, *ValidateErrors) as exc:
        _fail(exc)
    typer.echo(f"record {record.run_id}: {len(record.parameters)} parameters written")
    for path in written:
        typer.echo(f"  {path}")


@app.command("freeze")
def freeze_command(run_id: RunIdOption = None, data: DataOption = None) -> None:
    """Freeze a calibration record before the one held-out evaluation.

    Needs a clean, committed work tree and the record's values written back. Run it only after
    the thresholds of the training report are confirmed: they are written into the record.
    """
    from darkroom_atlas.validate.report import FreezeError, freeze_record

    try:
        record = freeze_record(Library(data), run_id)
    except (ImportError, FreezeError, *ValidateErrors) as exc:
        _fail(exc)
    typer.echo(f"record {record.run_id}: frozen at commit {str(record.git_commit)[:10]}")


@app.command("micro")
def micro_command(
    material: Annotated[str, typer.Argument(help="Film id.", show_default=False)],
    process: Annotated[
        str,
        typer.Option("--process", "-p", help="Process id (one develop step).", show_default=False),
    ],
    output: Annotated[
        Path, typer.Option("--output", "-o", help="Output directory (created if missing).")
    ] = Path("micro"),
    net_density: Annotated[
        float, typer.Option("--net-density", help="Net visual density of the patch.")
    ] = 1.0,
    patch_um: Annotated[
        float, typer.Option("--patch-um", help="Side of the patch used for the granularity, um.")
    ] = 2000.0,
    pitch_um: Annotated[
        float, typer.Option("--pitch-um", help="Raster pitch of the PNG, um.")
    ] = 0.5,
    seed: Annotated[int, typer.Option("--seed", help="Seed of all random numbers.")] = 0,
    film_format: Annotated[
        str | None, typer.Option("--format", help="Film format.", show_default=False)
    ] = None,
    data: DataOption = None,
) -> None:
    """Render a 0.5 mm microscope-mode patch to a PNG and print its RMS granularity."""
    try:
        if net_density <= 0 or patch_um <= 0 or pitch_um <= 0:
            raise ValueError("--net-density, --patch-um and --pitch-um must be positive")
        library = Library(data)
        library.material(material)
        condition = _condition_of(library, material, process, film_format)
        ctx = RunContext(library=library, profile="calibration", film_format=condition.film_format)
        output.mkdir(parents=True, exist_ok=True)
        from darkroom_atlas.micro.measure import micro_granularity

        g = micro_granularity(condition, ctx, net_density=net_density, patch_um=patch_um, seed=seed)
    except (ImportError, *ValidateErrors) as exc:
        _fail(exc)
    # the granularity is printed even when the rendering below fails
    typer.echo(
        f"granularity: {g.rms:.4g} +- {g.standard_error:.2g} "
        f"(expected {g.expected_rms:.4g}) at net density {g.net_density:g}, "
        f"{g.n_apertures} apertures"
    )
    try:
        png = _micro_png(condition, ctx, output, net_density, pitch_um, seed)
    except (ImportError, *ValidateErrors) as exc:
        _fail(exc)
    typer.echo(f"image: {png}")


def _condition_of(library: Library, material: str, process_id: str, film_format: str | None):
    """The one develop step of ``process_id`` as a sensitometric condition."""
    from darkroom_atlas.validate.conditions import Condition

    steps = [s for s in library.process(process_id).steps if s.kind.value == "develop"]
    if len(steps) != 1 or steps[0].temperature is None or steps[0].time_s is None:
        raise ValueError(
            f"process {process_id!r} needs exactly one develop step with a temperature"
        )
    step = steps[0]
    if step.agitation is None or step.tank is None:
        raise ValueError(f"process {process_id!r}: the develop step needs agitation and a tank")
    return Condition(
        material_id=material,
        film_format=film_format or "135",
        developer=str(step.bath),
        dilution=str(step.dilution),
        temperature_c=float(step.temperature.value),  # type: ignore[arg-type]
        agitation=step.agitation,
        times_s=(float(step.time_s),),
        tank=step.tank,
        source=process_id,
    )


def _micro_png(
    condition, ctx, output: Path, net_density: float, pitch_um: float, seed: int
) -> Path:
    """Render the 0.5 mm patch as an 8-bit grey PNG (white = clear film)."""
    import numpy as np
    from PIL import Image

    from darkroom_atlas.micro.render import render_coverage

    side = MICRO_PNG_UM
    grains, areas = _micro_patch(condition, ctx, net_density=net_density, patch_um=side, seed=seed)
    covered = render_coverage(grains, areas, (0.0, 0.0, side, side), pitch_um)
    image = np.round(255.0 * (1.0 - np.clip(covered, 0.0, 1.0))).astype(np.uint8)
    path = output / f"{material_slug(condition)}.png"
    Image.fromarray(image, mode="L").save(path)
    return path


MICRO_PNG_UM = 500.0
"""Side of the rendered microscope patch, um (the 0.5 mm patch of spec D1 section 10, D1f)."""


def _micro_patch(condition, ctx, *, net_density: float, patch_um: float, seed: int):
    """Developed grains of a uniform ``patch_um`` square and the disk area per class.

    Mirrors the patch that :func:`darkroom_atlas.micro.measure.micro_granularity` measures:
    the exposure from ``exposure_for_net_density``, the strip column's development
    (``_column_run``), stop, fix and wash, then ``place_grains`` and ``develop_grains`` on the
    column's histories, the stop continued per class and disks of area ``a_c (1 + phi)``
    (spec D1 2.7.1). Returns ``(GrainSet, areas_um2)`` for ``render_coverage``.
    """
    import math

    import numpy as np

    from darkroom_atlas.imaging.silver import chemical_silver_density, imaging_constants
    from darkroom_atlas.micro.develop import _column_run, develop_grains
    from darkroom_atlas.micro.grains import GrainSet, place_grains
    from darkroom_atlas.micro.measure import _stop_factors
    from darkroom_atlas.validate import sensitometer as sen

    sen._check(condition, ctx)
    h = sen.exposure_for_net_density(condition, float(net_density), ctx)
    if not math.isfinite(h):
        raise ValueError(f"the strip does not reach net density {net_density:g}")
    film = sen._film(condition, ctx)
    unit = sen.photons_per_lux_s(condition.illuminant, ctx.grid)
    ev, es = sen._exposures(film, (h * unit)[None, :])  # the patch column and a zero column
    step = sen._develop_step(condition, condition.times_s[-1], sen.STEP_AREA_CM2 * ev.shape[0])
    res, column = _column_run(
        film.material, film.film_format, (ev, es), condition.exposure_time_s, step, ctx, 64
    )
    state = sen._post(sen._state(film, res, ctx), ctx)
    const = imaging_constants(state)
    silver = np.asarray(state.get("emulsion", "silver"))[0, 0]
    physical = float(np.asarray(state.get("emulsion", "silver_physical"))[0, 0])
    pre_x = np.asarray(res.silver[0]) / const.class_silver_g_m2
    post_x = silver / const.class_silver_g_m2
    stop = _stop_factors(pre_x, post_x, np.asarray(res.initiated[0]))
    chemical = float(chemical_silver_density(silver, const.covering_power))
    physical_density = const.physical_covering_ratio * const.covering_power_ref * physical
    phi = physical_density / chemical if chemical > 0.0 else 0.0  # spec D1 2.7.1
    areas = np.asarray(const.developed_areas_um2) * (1.0 + phi)
    hist = res.cell_history
    first = type(hist)(
        times_s=hist.times_s,
        lambda_clock=hist.lambda_clock[:, :1],
        kappa_integral=hist.kappa_integral[:, :1],
        cell_spacing_um=hist.cell_spacing_um,
    )
    grains = place_grains(column.classes, (patch_um, patch_um), column.grid.n_z, int(seed))
    grains = develop_grains(grains, (ev[0], es[0]), first, column, int(seed))
    init = np.isfinite(grains.init_time_s)
    x = np.where(init, 1.0 - (1.0 - grains.developed_fraction) * stop[grains.size_class], 0.0)
    grains = GrainSet(
        x_um=grains.x_um,
        y_um=grains.y_um,
        depth_index=grains.depth_index,
        size_class=grains.size_class,
        cluster_size=grains.cluster_size,
        init_time_s=grains.init_time_s,
        developed_fraction=np.clip(x, 0.0, 1.0),
    )
    return grains, areas


def material_slug(condition) -> str:
    return f"{condition.material_id.replace('/', '_')}__{condition.source.replace('/', '_')}__micro"


def _fail(exc: Exception) -> NoReturn:
    message = str(exc).strip() or type(exc).__name__
    for line in message.splitlines():
        typer.echo(f"error: {line}", err=True)
    raise typer.Exit(EXIT_USAGE)


def _count(n: int, singular: str, plural: str | None = None) -> str:
    return f"{n} {singular if n == 1 else (plural or singular + 's')}"


@app.command("assess-mobile")
def assess_mobile_command(worksheet: Path) -> None:
    """Score a preregistered physical worksheet. Exit 1 for unverified results."""
    import json

    from darkroom_atlas.validate.mobile import assess_file

    try:
        report = assess_file(worksheet)
        output = json.dumps(report, indent=2, allow_nan=False)
    except (OSError, ValueError) as exc:
        _fail(exc)
    typer.echo(output)
    if not report["passed"]:
        raise typer.Exit(EXIT_PROBLEMS)


def _ingredient_edits(changes: list[str]):
    from darkroom_atlas.chemistry.editor import IngredientEdit

    edits = []
    for change in changes:
        name, _, text = change.partition("=")
        amount, separator, unit = text.partition(":")
        try:
            value = float(amount)
        except ValueError as exc:
            raise ValueError(f"expected SPECIES=AMOUNT[:UNIT], got {change!r}") from exc
        edits.append(IngredientEdit(species=name, amount=value, unit=unit if separator else "g/L"))
    return edits


@app.command("developer")
def developer_command(
    developer: Annotated[str, typer.Argument(help="Stock developer id.")] = "d-76",
    changes: Annotated[
        list[str] | None,
        typer.Option(
            "--set",
            help="SPECIES=AMOUNT[:UNIT], default g/L. Set zero to remove. Repeat per species.",
        ),
    ] = None,
    dilution: Annotated[str, typer.Option()] = "stock",
    temperature: Annotated[float, typer.Option(help="Bath temperature in °C.")] = 20.0,
    volume: Annotated[float, typer.Option(help="Final volume in L.")] = 1.0,
    data: DataOption = None,
) -> None:
    """Resolve the chemistry of an edited developer and print its replayable recipe."""
    import json

    from darkroom_atlas.chemistry.editor import prepare_developer

    try:
        prepared = prepare_developer(
            Library(data),
            developer,
            _ingredient_edits(changes or []),
            dilution=dilution,
            temperature_c=temperature,
            volume_l=volume,
        )
        typer.echo(
            json.dumps(
                {
                    "recipe": prepared.recipe.model_dump(mode="json"),
                    "status": prepared.status,
                    "warnings": prepared.warnings,
                    "pH": prepared.solution.ph,
                    "ionic_strength_mol_l": prepared.solution.ionic_strength,
                    "buffer_capacity_mol_l_ph": prepared.buffer_capacity,
                    "charge_residual_mol_l": prepared.charge_residual,
                    "agents": prepared.kinetics.agent_ids,
                },
                allow_nan=False,
                indent=2,
            )
        )
    except (OSError, DataError, ValueError) as exc:
        _fail(exc)


@app.command("mobile-curve")
def mobile_curve_command(
    start: Annotated[Path, typer.Option(help="D1 starting values JSON for this response set.")],
    changes: Annotated[
        list[str] | None,
        typer.Option(
            "--set", help="SPECIES=AMOUNT[:UNIT], default g/L. Repeat once per ingredient."
        ),
    ] = None,
    data: DataOption = None,
) -> None:
    """Solve an edited D-76 bath on Tri-X at 20 °C and print four scan response curves."""
    import json

    from darkroom_atlas.mobile.response import StripSolver, compact

    try:
        edits = _ingredient_edits(changes or [])
        solver = StripSolver(Library(data), start)
        curve = solver.solve(edits)
        typer.echo(
            json.dumps(
                {
                    **solver.metadata(),
                    **compact(curve),
                    "pH": curve["pH"],
                    "warning": "Experimental strip response. Mixture solubility is unverified.",
                },
                allow_nan=False,
            )
        )
    except (OSError, ValueError, DataError, ArithmeticError, RuntimeError, KeyError) as exc:
        _fail(exc)


@app.command("mobile-preview")
def mobile_preview_command(output: Path) -> None:
    """Create a standalone experimental Tri-X editor as a new HTML file."""
    from darkroom_atlas.mobile.viewer import write_viewer

    try:
        write_viewer(output)
    except (OSError, ValueError) as exc:
        _fail(exc)
    typer.echo(f"Experimental preview saved to {output}")
