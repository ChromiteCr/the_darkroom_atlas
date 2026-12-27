"""Test whether a common offset could rescue the T-Max D-76 density curves."""

import argparse
from pathlib import Path

import numpy as np

from darkroom_atlas.calibrate.fit import load_start_values, start_library
from darkroom_atlas.data.library import Library
from darkroom_atlas.validate.report import THRESHOLDS
from darkroom_atlas.validate.splits import TrainingLibrary

FILM = "kodak/t-max-100"
START = Path("docs/research/d1/d1-start-values.json")


def correction_limits(error):
    """Unconstrained, per-curve minima for e + offset under L2 and L-infinity."""
    if not len(error) or not np.isfinite(error).all():
        raise ValueError("missing or nonfinite density residual")
    return float(np.std(error)), float(np.ptp(error) / 2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path, help="T-Max report directory from atlas validate")
    parser.add_argument("--start", type=Path, default=START, help="Same start as in the report")
    args = parser.parse_args()
    train = TrainingLibrary(Library())
    lib = start_library(train, load_start_values(args.start))
    base = lib.material(FILM).base_density("135")
    margin = THRESHOLDS["fog_upper_bound"]["training"]
    print(f"Processed 135 base alone: {base:.6f} D")
    print("minutes points mean_error RMS min_RMS min_max_absolute max_base_for_fog")
    for minutes in ("06", "07.5", "10"):
        curve = train.reference_curve(f"{FILM}/char-d76-{minutes}min.csv")
        stem = f"kodak_t_max_100_char_d76_{minutes}min.csv"
        path = args.report / "csv" / stem
        if not path.exists():
            path = path.with_suffix(".csv.csv")
        _, ref, sim = np.loadtxt(path, delimiter=",", skiprows=1, unpack=True, ndmin=2)
        error = sim - ref
        best_rms, best_max = correction_limits(error)
        print(
            minutes,
            error.size,
            *(
                f"{v:.6f}"
                for v in (
                    error.mean(),
                    np.sqrt(np.mean(error**2)),
                    best_rms,
                    best_max,
                    curve.y[0] + margin,
                )
            ),
        )


if __name__ == "__main__":
    main()
