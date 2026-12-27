"""Summarize D-76 training contrast from one or two d1_residuals.py ledgers.

The optional --match START simulates the 20 °C time/volume control on that start
file. All other results use the supplied training predictions only.
"""

import argparse
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import fmean

TX = "kodak/tri-x-400"
TM = "kodak/t-max-100"
FILMS = {TX: "Tri-X", TM: "T-Max"}
BATHS = {"inversion": "small", "lift": "large", "rotary": "rotary", "tray": "tray"}


def group(row):
    return row["film"], row["kind"], row["agitation"], row["tank"], row["dilution"]


def condition(row):
    return (*group(row), row["format"], row["temp"], tuple(row["x"]), tuple(row["ref"]))


def load(path):
    keyed = {}
    for row in json.loads(path.read_text()):
        if row["dev"] != "d-76" or row["kind"] not in ("ci", "table_ci"):
            continue
        key = (row["id"], condition(row))
        if key in keyed:
            raise ValueError(f"{path}: repeated source and condition {key}")
        if row["kind"] == "table_ci" and row["ref"] != [0.56]:
            raise ValueError(f"{path}: unexpected D-76 table aim for {row['id']}")
        if row["kind"] == "ci" and (row["temp"] != 20 or len(row["x"]) != 5):
            raise ValueError(f"{path}: unexpected D-76 CI(t) grid for {row['id']}")
        if row.get("penalised") or any(v is None for v in row["sim"]):
            raise ValueError(f"{path}: missing prediction for {row['id']}")
        rows = zip(row["sim"], row["ref"], row["weight"], row["sigma"], row["x"], strict=True)
        chi2 = sum(w * ((sim - ref) / sigma) ** 2 for sim, ref, w, sigma, _ in rows)
        if not math.isfinite(chi2) or not math.isclose(chi2, row["chi2"], abs_tol=1e-10):
            raise ValueError(f"{path}: invalid residuals in {row['id']}")
        keyed[key] = row
    counts = Counter((r["film"], r["kind"]) for r in keyed.values())
    if counts != {(TM, "ci"): 3, (TM, "table_ci"): 28, (TX, "ci"): 2, (TX, "table_ci"): 10}:
        raise ValueError(f"{path}: unexpected D1 §7.6 D-76 CI counts {counts}")
    return keyed


def errors(rows):
    return [a - b for r in rows for a, b in zip(r["sim"], r["ref"], strict=True)]


def stats(rows, *, chi2=None):
    diff = errors(rows)
    rms = math.sqrt(fmean(x * x for x in diff))
    if chi2 is None:
        chi2 = sum(r["chi2"] for r in rows)
    return f"{fmean(diff):+.4f} | {rms:.4f} | {max(map(abs, diff)):.4f} | {chi2:.2f}"


def class_key(row):
    return (*group(row), tuple(row["ref"]))


def unique_cells(cells):
    """Collapse repeated model conditions only for the diagnostic comparison."""
    shared = defaultdict(list)
    for r in cells:
        shared[condition(r)].append(r)
    for rows in shared.values():
        first = rows[0]
        for row in rows[1:]:
            if any(row[k] != first[k] for k in ("sim", "sigma", "weight")):
                raise ValueError(f"non-equivalent rows for {first['id']} and {row['id']}")
    return [rows[0] for rows in shared.values()]


def sensitivity(cells):
    """One copy per condition, recomputing the off-20 °C class size (§7.2)."""
    distinct = unique_cells(cells)
    raw = Counter(class_key(r) for r in cells if r["temp"] != 20)
    kept = Counter(class_key(r) for r in distinct if r["temp"] != 20)
    reweighted = sum(
        r["chi2"] * (1 if r["temp"] == 20 else raw[class_key(r)] / kept[class_key(r)])
        for r in distinct
    )
    return distinct, reweighted


def common_aim_bounds(cells):
    """Minimum RMS and minimum max over all constant changes to the T-Max aim."""
    diff = errors(cells)
    # The minima occur at the mean and the midrange, respectively.
    mean = fmean(diff)
    min_rms = math.sqrt(fmean((v - mean) ** 2 for v in diff))
    min_max = (max(diff) - min(diff)) / 2
    return min_rms, min_max


def table_summary(cells):
    distinct, reweighted = sensitivity(cells)
    print(f"{len(cells)} cells, {len(distinct)} distinct conditions | bias | RMS | max | χ²")
    print("published rows |", stats(cells))
    print("distinct, updated class sizes |", stats(distinct, chi2=reweighted))
    if cells[0]["film"] == TM:
        for label, sample in (("published", cells), ("distinct", distinct)):
            min_rms, min_max = common_aim_bounds(sample)
            print(f"{label}, common aim | min RMS {min_rms:.5f} | min max {min_max:.5f}")


def summarize(control, update=None):
    if update is not None and control.keys() != update.keys():
        raise ValueError("the ledgers must contain the same D-76 CI sources and conditions")
    groups = defaultdict(list)
    for key, row in control.items():
        if update is not None and any(update[key][k] != row[k] for k in ("weight", "sigma")):
            raise ValueError(f"weights or uncertainties differ for {row['id']}")
        groups[group(row)].append(key)
    ledgers = {"control": control}
    if update is not None:
        ledgers["overlay"] = update
    scores = " | ".join(f"{name} bias | RMS | max | χ²" for name in ledgers)
    print(f"film | metric | tank (mL) | dilution | rows | distinct | {scores}")
    for (film, kind, agitation, ml, dilution), keys in sorted(groups.items()):
        distinct = len({condition(control[k]) for k in keys})
        scores = " | ".join(stats([data[k] for k in keys]) for data in ledgers.values())
        print(
            f"{FILMS[film]} | {kind} | {BATHS[agitation]} ({ml:g}) | {dilution} | "
            f"{len(keys)} | {distinct} | {scores}"
        )
    for label, ledger in ledgers.items():
        diff = errors(ledger.values())
        print(
            f"{label} | {len(diff)} CI points | {sum(x < 0 for x in diff)} below reference | "
            f"χ² {sum(r['chi2'] for r in ledger.values()):.2f}"
        )
        for film in (TM, TX):
            rows = [r for r in ledger.values() if r["film"] == film]
            print(FILMS[film])
            table_summary([r for r in rows if r["kind"] == "table_ci"])
            for key in sorted(groups):
                if key[0] != film:
                    continue
                sample = [ledger[k] for k in groups[key]]
                if key[1] == "ci":
                    print(
                        BATHS[key[2]],
                        key[-1],
                        "curve at",
                        ", ".join(f"{x / 60:g}" for r in sample for x in r["x"]),
                        "min |",
                        ", ".join(f"{x:+.4f}" for x in errors(sample)),
                    )
                    continue
                cells = unique_cells(sample)
                values = {round(r["temp"] * 1.8 + 32): errors([r])[0] for r in cells}
                if len(values) != len(cells):
                    raise ValueError("multiple table times at one temperature in a group")
                print(
                    BATHS[key[2]],
                    key[-1],
                    "table (65, 68, 70, 72, 75 °F)",
                    " | ".join(
                        f"{values[f]:+.4f}" if f in values else "—" for f in (65, 68, 70, 72, 75)
                    ),
                )
        same_time = defaultdict(dict)
        for r in unique_cells([r for r in ledger.values() if r["kind"] == "table_ci"]):
            key = (r["film"], r["format"], r["temp"], r["dilution"], r["x"][0])
            same_time[key][r["agitation"]] = r["sim"][0]
        for (film, _, temp, dilution, seconds), predicted in sorted(same_time.items()):
            if "inversion" in predicted and "rotary" in predicted:
                print(
                    f"{FILMS[film]} {dilution} {temp * 1.8 + 32:g} °F, "
                    f"{seconds:g} s | rotary − small {predicted['rotary'] - predicted['inversion']:+.5f}"
                )


def matched_strips(start: Path):
    from dataclasses import replace

    import numpy as np

    from darkroom_atlas.calibrate.fit import load_start_values, start_library
    from darkroom_atlas.data.library import Library
    from darkroom_atlas.pipeline import RunContext
    from darkroom_atlas.validate.conditions import conditions_for
    from darkroom_atlas.validate.metrics import ci_at_times, contrast_index
    from darkroom_atlas.validate.sensitometer import sensitometric_strip
    from darkroom_atlas.validate.splits import TrainingLibrary

    training = TrainingLibrary(Library())
    curve = training.reference_curve(f"{TM}/ci-large-tank-d76.csv")
    sheet = ci_at_times(curve.x * 60.0, curve.y, np.array([435.0]))
    print(f"T-Max large-tank CI(t) at the 435 s sheet time | {sheet[0]:.6f}")
    values = load_start_values(start)
    ctx = RunContext(library=start_library(training, values), profile="calibration")
    stock = {
        c.agitation.method: c
        for c in conditions_for(TM, training, split="train")
        if c.developer == "d-76"
        and c.dilution == "stock"
        and c.temperature_c == 20
        and c.film_format == "135"
        and c.exposure_time_s == 0.02
        and c.illuminant == "iso_daylight"
    }
    # Match time and volume, changing only the agitation label and schedule.
    times = (345.0, 375.0)
    print("Matched 20 °C strips, method | mL | CI(345 s) | CI(375 s)")
    for method in ("tray", "rotary", "inversion"):
        for ml in (250.0, 1000.0):
            tank = stock["tray"].tank.model_copy(update={"volume_ml": ml})
            cond = replace(
                stock["tray"],
                times_s=times,
                tank=tank,
                agitation=stock[method].agitation,
                source="",
            )
            s = sensitometric_strip(cond, ctx)
            early, late = (
                contrast_index(s.log_h, y, f)
                for y, f in zip(s.visual, s.base_fog_visual, strict=True)
            )
            print(f"{method} | {ml:g} | {early:.6f} | {late:.6f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("control", type=Path)
    parser.add_argument("overlay", type=Path, nargs="?")
    parser.add_argument("--match", type=Path, metavar="START")
    args = parser.parse_args()
    summarize(load(args.control), load(args.overlay) if args.overlay else None)
    if args.match:
        matched_strips(args.match)


if __name__ == "__main__":
    main()
