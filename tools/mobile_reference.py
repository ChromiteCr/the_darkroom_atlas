"""D1 calibration-profile controls and additional zero-area training probes.

The reference always develops the original 36 columns together, including fog.
The extra probes draw no developer. Nothing in this file ships with the viewer.
"""

import argparse
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from functools import cache
from pathlib import Path
from time import perf_counter

import numpy as np

from darkroom_atlas.chemistry.editor import IngredientEdit
from darkroom_atlas.data.library import Library
from darkroom_atlas.develop.ensemble import Members
from darkroom_atlas.develop.prepass import coupled_columns, developed_silver
from darkroom_atlas.develop.step import _conditions
from darkroom_atlas.mobile.response import (
    CONDITION,
    HQ,
    METOL,
    TIMES,
    StripSolver,
    _Edited,
    grid_points,
    variants,
)
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.readout.densitometer import density_frame
from darkroom_atlas.readout.products import scan_product
from darkroom_atlas.validate import sensitometer as sen

ROOT = Path(__file__).resolve().parents[1]
START = ROOT / "docs/research/d1/d1-start-values.json"
KBR = "potassium-bromide"


def metol_only(metol, bromide):
    return [
        IngredientEdit(species=key, amount=value)
        for key, value in ((METOL, metol), (HQ, 0), (KBR, bromide))
    ]


def cases():
    for i, j, edits in grid_points():
        yield f"grid-{i}-{j}", edits
    yield from variants().items()
    for name, m, k in [
        ("example", 1.625, 0.250),
        ("no-kbr", 1.723, 0),
        ("low-kbr", 1.517, 0.00037),
        ("middle", 2.083, 0.133),
        ("high", 2.471, 0.241),
    ]:
        yield name, metol_only(m, k)


def probes(log_h, seed):
    """Quarter points for reproduction, then a different fraction per interval."""
    rng = np.random.default_rng(seed)
    quarter = np.tile([0.25, 0.5, 0.75], (len(log_h), 1))
    result = []
    for fractions in (quarter, rng.uniform(0.03, 0.97, (len(log_h), 1))):
        low = log_h[0] + np.log10(fractions[0])
        interior = log_h[:-1, None] + np.diff(log_h)[:, None] * fractions[1:]
        result.extend([low, interior.ravel()])
    return np.concatenate(result)


@cache
def model():
    return StripSolver(Library(), START)


def setup(solver, edits, times=TIMES):
    bath = solver.editor.prepare(edits, volume_l=3.785).bath
    library = _Edited(solver.library, bath)
    ctx = RunContext(library, profile="calibration", workers=1)
    step = sen._develop_step(replace(CONDITION, developer=bath.id), times[-1], 36)
    cond = _conditions(
        solver.film.material,
        "135",
        CONDITION.exposure_time_s,
        ctx.profile,
        step,
        bath,
        library,
        times,
    )
    return ctx, cond


def measure(solver, ctx, cond, extra, times=TIMES):
    unit = sen.photons_per_lux_s(CONDITION.illuminant, ctx.grid)
    v, s = sen._column_exposures(solver.film, unit, extra, zero=False)
    members = Members(np.vstack([solver.ev, v]), np.vstack([solver.es, s]), "columns")
    weights = np.r_[np.full(36, 1 / 36), np.zeros(extra.size)]
    if cond.tank.film_area_um2 != 36e8 or len(weights) != len(members.exposure_volume):
        raise ValueError("invalid load")
    run = coupled_columns(
        cond.film,
        cond.solution,
        cond.kin,
        cond.schedule,
        members,
        weights,
        cond.tank,
        False,
        method=cond.method,
    )
    densities, visual, silver, bulk = [], [], [], []
    for t in times:
        snap = run if t == times[-1] else run.snapshots[t]
        state = sen._post(sen._state(solver.film, snap, ctx), ctx)
        densities.append(density_frame(state, scan_product(state.grid))[0][0])
        visual.append(sen._read(state)[0])
        silver.append(developed_silver(snap))
        idx = np.flatnonzero(run.bulk.times_s == t).item()
        bulk.append(np.r_[run.bulk.totals[idx], run.bulk.toth[idx]])
    return {
        "scan": np.asarray(densities),
        "visual": np.asarray(visual),
        "silver": np.asarray(silver),
        "bulk": np.asarray(bulk),
        "components": [*cond.solution.component_ids, "toth"],
        "minimum": run.min_scaled_concentration,
        "flux": run.flux_mean,
        "time_s": run.bulk.times_s,
        "weights": weights,
    }


def collect(job):
    root, name, edits, seed = job
    out = root / (name + ".npz")
    solver = model()
    extra = probes(solver.log_h, seed)
    metadata = json.dumps(
        {
            "model": solver.metadata(),
            "probes": extra.tolist(),
            "times": TIMES,
            "amounts": solver.editor.prepare(edits, volume_l=3.785).amounts,
        },
        sort_keys=True,
    )
    if out.is_file():
        with np.load(out) as archive:
            if str(archive["metadata"]) != metadata:
                raise ValueError(f"{out} is stale, choose a fresh directory")
        return f"{name} reusing {out}"
    start = perf_counter()
    ctx, cond = setup(solver, edits)
    data = measure(solver, ctx, cond, extra)
    control = solver.solve(edits)
    # Repeat the strip without extra probes to detect a change in depletion.
    for key, fog in (("scan", "scan_fog"), ("visual", "fog")):
        original = np.column_stack([control["density" if key == "visual" else key], control[fog]])
        np.testing.assert_allclose(data[key][:, :36], original, rtol=0, atol=1e-10)
        data[f"control_{key}"] = original
    with out.with_suffix(".tmp").open("wb") as f:
        np.savez_compressed(f, metadata=metadata, **data)
    out.with_suffix(".tmp").replace(out)
    return f"{name} {perf_counter() - start:.2f}s {hashlib.sha256(out.read_bytes()).hexdigest()}"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--seed", type=int, default=150305)
    p.add_argument("--only", nargs="+")
    args = p.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    recipes = dict(cases())
    selected = args.only or recipes.keys()
    jobs = [(args.directory, key, recipes[key], args.seed) for key in selected]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for message in pool.map(collect, jobs):
            print(message, flush=True)


if __name__ == "__main__":
    main()
