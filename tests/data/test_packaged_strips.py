"""The packaged films develop a D-76 step wedge (the data as they are now, calibrated or not).

The rest of the suite runs on the prior snapshot (``tests/conftest.py``); this is the check
that the packaged values themselves still give a usable strip.
"""

import numpy as np
import pytest
from calibration_state import calibration_run

from darkroom_atlas.data.library import Library
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.validate import sensitometer as vs
from darkroom_atlas.validate.conditions import conditions_for

FILMS = {
    "kodak/tri-x-400": "char-35mm-d76-08min.csv",
    "kodak/t-max-100": "char-d76-07.5min.csv",
}


@pytest.fixture(scope="module")
def ctx(packaged_root) -> RunContext:
    return RunContext(library=Library(packaged_root), profile="image")


def _calibrated(library: Library, film: str) -> bool:
    (layer,) = library.material(film).emulsion_layers
    return calibration_run(layer.grain.silver_coverage) is not None


@pytest.mark.parametrize("film", sorted(FILMS))
def test_packaged_film_develops_a_strip(ctx, film) -> None:
    (condition,) = [
        c
        for c in conditions_for(film, ctx.library, split="train")
        if c.source.endswith(FILMS[film])
    ]
    strip = vs.sensitometric_strip(condition, ctx)
    assert np.all(np.isfinite(strip.visual))
    assert np.all(np.diff(strip.visual, axis=1) >= -1e-9)  # monotone in exposure
    assert np.all(strip.base_fog_visual <= strip.visual[:, 0] + 1e-12)
    if _calibrated(ctx.library, film):
        # a calibrated film reaches a usable density range at the reference time
        assert float(np.ptp(strip.visual[-1])) > 1.0
