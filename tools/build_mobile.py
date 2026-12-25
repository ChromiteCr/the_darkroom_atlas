"""Rebuild the offline D1.5e response table in the repository checkout."""

import json
from pathlib import Path

from darkroom_atlas.data.library import Library
from darkroom_atlas.mobile.response import StripSolver, bundle, grid_points, variants

ROOT = Path(__file__).resolve().parents[1]


def main():
    solver = StripSolver(Library(ROOT / "data"), ROOT / "docs/research/d1/d1-start-values.json")
    rows = {(i, j): solver.solve(edits) for i, j, edits in grid_points()}
    extra = {name: solver.solve(edits) for name, edits in variants().items()}
    table = bundle(solver, rows, extra)
    print(json.dumps(table["validation"], indent=2))
    out = ROOT / "src/darkroom_atlas/mobile/trix.json"
    out.write_text(json.dumps(table, allow_nan=False, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
