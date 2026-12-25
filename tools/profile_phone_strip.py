"""Time the full desktop D1 calibration path, and tighten only its time grid."""

import argparse
import cProfile
import io
import json
import pstats
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path
from time import perf_counter

import numpy as np

from tools.check_exposure import relative
from tools.mobile_reference import TIMES, measure, metol_only, model, setup
from tools.phone_model import ROOT

PLAN = ROOT / "docs/research/d1.5/experiment-v1.json"
DEV_NAMES = (
    "corner-0",
    "corner-1",
    "corner-2",
    "corner-3",
    "example",
    "no-kbr",
    "low-kbr",
    "middle",
    "high",
)


def recipes(split="development"):
    plan = json.loads(PLAN.read_text())["simulation_only"]
    if split == "development":
        return dict(zip(DEV_NAMES, plan["solver_development_metol_kbr"], strict=True)), plan[
            "exposure_probe_seed"
        ]
    if split == "estimator":
        return {
            f"estimator-{i}": v for i, v in enumerate(plan["numerical_estimator_metol_kbr"])
        }, plan["estimator_probe_seed"]
    raise ValueError("unknown split")


def run_reference(job):
    directory, name, met, br, cap = job
    s = model()
    ctx, c = setup(s, metol_only(met, br))
    schedule = c.schedule.refine_startup(through_s=TIMES[-1], max_step_s=cap)
    t = perf_counter()
    values = measure(s, ctx, replace(c, schedule=schedule), np.array([]))
    elapsed = perf_counter() - t
    with np.load(directory / f"{name}.npz") as data:
        info = json.loads(str(data["metadata"]))
        if (
            info["model"] != s.metadata()
            or info["amounts"] != s.editor.prepare(metol_only(met, br)).amounts
        ):
            raise ValueError("stale primary control")
        delta = values["scan"] - data["control_scan"]
    return name, {
        "seconds": elapsed,
        "steps": schedule.n_steps,
        "min_scaled_concentration": values["minimum"],
        "difference_pct": float(relative(delta).max()),
        "scan": values["scan"].tolist(),
        "bulk": values["bulk"].tolist(),
        "silver": values["silver"].tolist(),
    }


def profile():
    import resource

    start = perf_counter()
    s = model()
    ready = perf_counter()
    # Exclude imports and first spectral lookup from the warm development time.
    ctx, c = setup(s, metol_only(1.625, 0.25), [480])
    from darkroom_atlas.validate import sensitometer as sen

    sen.photons_per_lux_s("iso_daylight", ctx.grid)
    t = perf_counter()
    ref = measure(s, ctx, c, np.array([]), [480])
    elapsed = perf_counter() - t
    profiler = cProfile.Profile()
    again = profiler.runcall(measure, s, ctx, c, np.array([]), [480])
    np.testing.assert_array_equal(again["scan"], ref["scan"])
    stream = io.StringIO()
    stats = pstats.Stats(profiler, stream=stream).strip_dirs().sort_stats("cumulative")
    stats.print_stats(
        "ensemble.py|tank.py|rosenbrock.py|speciation.py|sensitometer.py|post.py|densitometer.py"
    )
    return {
        "model": s.metadata(),
        "construction_s": ready - start,
        "setup_s": t - ready,
        "warm_36_s": elapsed,
        "profile": stream.getvalue(),
        "peak_rss_kib_linux": resource.getrusage(0).ru_maxrss,
        "time_steps": c.schedule.n_steps,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--cap", type=float, default=0.75)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    results = profile()
    results["cap"] = args.cap
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs = [(args.directory, k, *pair, args.cap) for k, pair in recipes()[0].items()]
        results["refined"] = dict(pool.map(run_reference, jobs))
    args.out.write_text(json.dumps(results, allow_nan=False, indent=2) + "\n")
