"""Stage only the offline inputs before pytest's session fixture copies the data root."""

import argparse
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "data"


def stage(destination: Path):
    destination.mkdir(parents=True, exist_ok=False)
    for name in ("baths", "chemistry", "developers", "films", "processes"):
        shutil.copytree(ROOT / name, destination / name)
    for film in ("tri-x-400", "t-max-100"):
        curve = Path("reference/kodak") / film / "spectral-sensitivity-d0.3.csv"
        (destination / curve).parent.mkdir(parents=True)
        shutil.copyfile(ROOT / curve, destination / curve)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    stage(parser.parse_args().directory)
