"""Benchmark D1.5 whole-frame and batched ROS2 column workspace on Linux.

Run from the repository root in a fresh process for each batch size. Uses a
synthetic nonuniform raster and a prescribed bath. The digest covers every
output array and the flux history. No calibration is written.
"""

import argparse
import dataclasses
import hashlib
import json
import resource
import time
from pathlib import Path

import numpy as np

from darkroom_atlas.calibrate.parameters import LibraryOverlay
from darkroom_atlas.data.library import Library
from darkroom_atlas.develop import ensemble as engine
from darkroom_atlas.develop import step
from darkroom_atlas.validate.splits import TrainingLibrary

FILM = "kodak/tri-x-400"
PROCESS = FILM + "/d-76-stock-20c-small-tank-6.75min"
START = Path("docs/research/d1/d1-start-values.json")


def measure(side, steps, batch):
    library = LibraryOverlay(TrainingLibrary(Library()), json.loads(START.read_text())["values"])
    process = library.process(PROCESS).steps[0]
    c = step._conditions(
        library.material(FILM), "135", 1 / 125, "image", process, library.bath("d-76"), library
    )
    schedule = c.schedule
    if steps is not None:
        if steps < 1 or steps > schedule.n_steps:
            raise ValueError("Invalid prefix length")
        schedule = dataclasses.replace(
            schedule, times_s=schedule.times_s[: steps + 1], agitated=schedule.agitated[:steps]
        )
    # Synthetic nonuniform exposure at one pixel per cell; all pixels are owned.
    # The bath is fixed at the fresh concentration throughout, to isolate one block.
    nz = c.film.grid.n_z
    shape = (side, side, nz)
    rng = np.random.default_rng(173)
    ev = 10.0 ** rng.uniform(-1.5, 3.0, size=shape)
    es = 10.0 ** rng.uniform(-2, 1, size=shape)
    members = engine.Members(ev, es, "raster", pixel_um=engine.CHEM_CELL_UM)
    nt = len(schedule.times_s)
    bulk = engine.BulkTrajectory(
        schedule.times_s, np.tile(c.solution.totals, (nt, 1)), np.full(nt, c.solution.toth)
    )
    lateral = engine.Lateral((side, side), engine.CHEM_CELL_UM, "neumann")
    start = time.perf_counter()
    result = engine.run_ensemble(
        c.film,
        c.solution,
        c.kin,
        schedule,
        members,
        n_cells=side**2,
        cell_weights=np.ones(side**2),
        lateral=lateral,
        bulk=bulk,
        method="fixed",
        cell_batch_size=batch or None,
    )
    seconds = time.perf_counter() - start
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024
    digest = hashlib.sha256()
    for a in (
        result.silver,
        result.initiated,
        result.silver_m2,
        result.silver_physical,
        result.halide,
        result.growth_rate,
        result.flux_mean,
        np.array([result.min_scaled_concentration]),
    ):
        if not np.all(np.isfinite(a)):
            raise ValueError("Nonfinite simulation result")
        digest.update(np.ascontiguousarray(a))
    return {
        "side": side,
        "steps": schedule.n_steps,
        "batch": batch,
        "seconds": seconds,
        "peak_bytes": rss,
        "max_silver": float(result.silver.sum(axis=1).max()),
        "sha256": digest.hexdigest(),
    }


if __name__ == "__main__":
    parse = argparse.ArgumentParser(description=__doc__)
    parse.add_argument("--side", type=int, default=33)
    parse.add_argument("--steps", type=int, help="Number of initial steps, default all 193")
    parse.add_argument("--batch", type=int, default=0, help="0 runs the original code")
    args = parse.parse_args()
    if args.batch < 0 or args.side <= 0:
        parse.error("batch must be non-negative and side positive")
    print(json.dumps(measure(args.side, args.steps, args.batch)))
