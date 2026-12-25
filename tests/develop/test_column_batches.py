"""D1.5d bounded column workspace, including cross-batch coupling and snapshots."""

import numpy as np
import pytest

from darkroom_atlas.data.models import Agitation
from darkroom_atlas.develop import ensemble as eng
from darkroom_atlas.develop.schedule import agitation_periods, step_schedule


def _case(film, solution, live):
    periods = agitation_periods(Agitation(method="stand", initial_s=0.25), 0.8)
    schedule = step_schedule(periods, 0.8, h0_s=0.05, ratio=2, h_max_s=0.2, record_s=(0.25,))
    rng = np.random.default_rng(44)
    ev = rng.uniform(0, 100, (6, 10, film.grid.n_z))
    members = eng.Members(ev, ev * 0.03, layout="raster", pixel_um=12.0)
    weights = np.zeros((3, 5))
    weights[1, 1:-1] = [1, 2, 3]
    kw = {
        "schedule": schedule,
        "members": members,
        "n_cells": 15,
        "cell_weights": weights.ravel(),
        "lateral": eng.Lateral((3, 5), 24.0, "neumann"),
        "record_cells": 3,
    }
    if live:
        kw["tank"] = eng.TankSpec(film_area_um2=5e10, volume_l=0.4)
    else:
        n = schedule.times_s.size
        kw["bulk"] = eng.BulkTrajectory(
            schedule.times_s, np.tile(solution.totals, (n, 1)), np.full(n, solution.toth)
        )
    return kw


@pytest.mark.parametrize("live", [False, True])
def test_column_batches(film_image, d76, kin_test, live, monkeypatch):
    args = film_image, d76, kin_test
    kw = _case(film_image, d76, live)
    expected = eng.run_ensemble(*args, **kw)
    original = eng._evaluate
    sizes = set()

    def bounded(*args, **kwargs):
        sizes.add(len(args[2]))
        return original(*args, **kwargs)

    monkeypatch.setattr(eng, "_evaluate", bounded)
    actual = eng.run_ensemble(*args, **kw, cell_batch_size=4)
    assert sizes == {3, 4}
    for t in [None, 0.25]:
        a, b = (r.snapshots[t] if t else r for r in (actual, expected))
        for key in (
            "silver",
            "silver_m2",
            "silver_physical",
            "initiated",
            "halide",
            "growth_rate",
            "flux_mean",
            "min_scaled_concentration",
        ):
            np.testing.assert_array_equal(getattr(a, key), getattr(b, key), err_msg=key)
        np.testing.assert_array_equal(a.bulk.totals, b.bulk.totals)
        np.testing.assert_array_equal(a.bulk.toth, b.bulk.toth)
    np.testing.assert_array_equal(
        actual.cell_history.lambda_clock, expected.cell_history.lambda_clock
    )
    np.testing.assert_array_equal(
        actual.cell_history.kappa_integral, expected.cell_history.kappa_integral
    )


@pytest.mark.parametrize("size", [True, 0, -2, 1.1, "2"])
def test_invalid_batch_size(film_image, d76, kin_test, size):
    with pytest.raises(ValueError, match="cell_batch_size"):
        eng.run_ensemble(
            film_image, d76, kin_test, **_case(film_image, d76, True), cell_batch_size=size
        )
