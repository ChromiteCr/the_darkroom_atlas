"""The per-curve best offset gives a lower bound on any shared correction."""

import numpy as np
import pytest

from tools.d1_tmax_density import correction_limits


def test_bounds_are_attained_and_invariant_to_constant_offsets():
    error = np.array([-0.04, -0.08, 0.10, 0.08, -0.08])
    rms, worst = correction_limits(error)
    assert (rms, worst) == pytest.approx(correction_limits(error + 0.3))
    assert rms == pytest.approx(np.sqrt(np.mean((error + 0.004) ** 2)))
    assert worst == pytest.approx(np.max(np.abs(error - 0.01)))


def test_missing_exposure_fails_loudly():
    with pytest.raises(ValueError, match="nonfinite"):
        correction_limits(np.array([0.0, np.nan]))
