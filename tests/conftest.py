"""The data root of the test suite.

The suite runs against the packaged data with the files that a calibration rewrites replaced
by their state before any calibration (``tests/prior_data``: the kinetics file, the three
developers with fitted amounts and the two films). The tests of the mechanics pin numbers at
those values, and they must not move each time the data are recalibrated. The root is built
once per session in a temporary directory and set as ``$DARKROOM_ATLAS_DATA`` before any test
module is imported, so ``Library()`` and worker processes see it.

Tests of the packaged data themselves (``tests/data``, the cross-mode gate, the packaged
smoke test) take the ``packaged_root`` fixture instead. If ``$DARKROOM_ATLAS_DATA`` is set
when the session starts, that directory is the packaged data under test.
"""

import atexit
import os
import shutil
import tempfile
from pathlib import Path

import pytest

from darkroom_atlas.data.library import ENV_DATA_ROOT, default_data_root

PRIOR_FILES = Path(__file__).resolve().parent / "prior_data"
_PACKAGED = default_data_root().resolve()


def _prior_root() -> Path:
    base = Path(tempfile.mkdtemp(prefix="atlas-prior-data-"))
    atexit.register(shutil.rmtree, base, ignore_errors=True)
    root = base / "data"
    shutil.copytree(_PACKAGED, root, ignore=shutil.ignore_patterns("calibration"))
    for path in sorted(PRIOR_FILES.rglob("*.yaml")):
        target = root / path.relative_to(PRIOR_FILES)
        if not target.is_file():
            raise RuntimeError(f"{path}: no such file in the packaged data ({target})")
        shutil.copyfile(path, target)
    return root


os.environ[ENV_DATA_ROOT] = str(_prior_root())


@pytest.fixture(scope="session")
def packaged_root() -> Path:
    """The packaged data as they are now (calibrated or not), not the prior snapshot."""
    return _PACKAGED
