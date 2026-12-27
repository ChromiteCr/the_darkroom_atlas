"""Compare 35 mm and 120 Tri-X on overlapping exposures in a training report."""

import argparse
import re
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

CURVE = re.compile(r"kodak_tri_x_400_char_(35mm|120)_(d76|tmax_dev)_(\d+)min\.csv(?:\.csv)?")
MINUTES = {"d76": (6, 8, 10, 12), "tmax_dev": (6, 7, 9, 11)}


def load(directory):
    curves = {}
    for file in sorted((directory / "csv").glob("*.csv")):
        match = CURVE.fullmatch(file.name)
        if not match:
            continue
        film_format, developer, minute = match.groups()
        key = (developer, int(minute), film_format)
        if key in curves:
            raise ValueError(f"duplicate report curve {key}")
        data = np.loadtxt(file, delimiter=",", skiprows=1, ndmin=2)
        if data.shape[1] != 3 or not np.isfinite(data).all():
            raise ValueError(f"{file} needs three finite columns")
        curves[key] = data
    return curves


def compare(small, roll):
    """Both columns are 35 mm minus 120. Do not extrapolate either toe."""
    low = max(small[0, 0], roll[0, 0])
    high = min(small[-1, 0], roll[-1, 0])
    if not low < high:
        raise ValueError("the two format curves have no common exposure interval")
    x = np.linspace(low, high, 101)

    def interpolate(data):
        return PchipInterpolator(data[:, 0], data[:, 1:], extrapolate=False)(x)

    return interpolate(small) - interpolate(roll)


def generate(out_dir, overlay):
    """Use the actual §8.3 preview path for a complete set of training densities."""
    from darkroom_atlas.calibrate.fit import load_start_values, write_start_values
    from darkroom_atlas.data.library import Library
    from darkroom_atlas.pipeline import RunContext
    from darkroom_atlas.validate.report import validation_report

    start = Path("docs/research/d1/d1-start-values.json")
    if overlay:
        values = load_start_values(start)
        values.update(load_start_values(overlay))
        start = out_dir / "combined-start.json"
        out_dir.mkdir(parents=True, exist_ok=True)
        write_start_values(start, values, note="D1 training start plus Stage A overlay")
    context = RunContext(library=Library(), profile="calibration")
    validation_report(
        "kodak/tri-x-400",
        context,
        out_dir,
        start=start,
        pairs=["d-76", "t-max-dev"],
        only=["char-"],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "report", type=Path, help="Tri-X training report containing all characteristic curves"
    )
    parser.add_argument(
        "--generate",
        action="store_true",
        help="Simulate training curves from the published start first",
    )
    parser.add_argument(
        "--overlay", type=Path, help="Additional start values for --generate, e.g. a Stage A refit"
    )
    args = parser.parse_args()
    if args.overlay and not args.generate:
        parser.error("--overlay needs --generate")
    if args.generate:
        generate(args.report, args.overlay)
    curves = load(args.report)
    print(
        "developer min   mean ref gap   mean sim gap   mean gap error   end ref gap   end sim gap"
    )
    for dev, minutes in MINUTES.items():
        gaps = []
        for minute in minutes:
            try:
                gap = compare(curves[dev, minute, "35mm"], curves[dev, minute, "120"])
            except KeyError as exc:
                raise ValueError(f"missing curve {exc}") from None
            gaps.append(gap)
            ref, sim = gap.mean(axis=0)
            print(dev, minute, *(f"{v:+.6f}" for v in (ref, sim, sim - ref, *gap[-1])))
        error = np.vstack(gaps) @ [-1, 1]
        print(
            dev,
            "mean gap error",
            f"{error.mean():+.6f}",
            "RMS",
            f"{np.sqrt(np.mean(error**2)):.6f}",
            "RMS after removing one constant",
            f"{error.std():.6f}",
        )
        for fmt in ("35mm", "120"):
            rows = [curves[dev, m, fmt] for m in minutes]
            errors = [r[:, 2] - r[:, 1] for r in rows]
            print(
                dev,
                fmt,
                "per-curve RMS",
                *(f"{np.sqrt(np.mean(e**2)):.6f}" for e in errors),
                "max",
                f"{np.max(np.abs(np.concatenate(errors))):.6f}",
            )


if __name__ == "__main__":
    main()
