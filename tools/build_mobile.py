"""Rebuild all knots, variants and midpoint diagnostics together, never patch a digest."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from pathlib import Path
from tempfile import NamedTemporaryFile

from darkroom_atlas.data.library import Library
from darkroom_atlas.mobile.response import TABLE, StripSolver, bundle, grid_points, variants

ROOT = Path(__file__).resolve().parents[1]


@cache
def solver(native):
    return StripSolver(
        Library(ROOT / "data"),
        ROOT / "docs/research/d1/d1-start-values.json",
        native_exposure=native,
    )


def solve(job):
    native, expected, edits = job
    model = solver(native)
    if model.metadata() != expected:
        raise ValueError("worker has different model or optical inputs")
    return model.solve(edits)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--native-exposure", action="store_true", help="recompute optical inputs")
    args = parser.parse_args()
    model = solver(args.native_exposure)
    expected = model.metadata()
    print(model.exposure_source, expected["exposureHash"], flush=True)
    cases = {(i, j): edits for i, j, edits in grid_points()} | variants()
    jobs = [(args.native_exposure, expected, edits) for edits in cases.values()]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        results = dict(zip(cases, pool.map(solve, jobs), strict=True))
    extra = {key: results.pop(key) for key in variants()}
    table = bundle(model, results, extra)
    print(json.dumps(table["validation"], indent=2))
    payload = json.dumps(table, allow_nan=False, separators=(",", ":")) + "\n"
    with NamedTemporaryFile(dir=TABLE.parent, delete=False) as tmp:
        tmp.write(payload.encode())
    Path(tmp.name).replace(TABLE)


if __name__ == "__main__":
    main()
