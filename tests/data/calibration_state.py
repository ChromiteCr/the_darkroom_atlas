"""Whether a data-file quantity still holds its pre-calibration value (spec D1 7.8, 7.3 F).

The write-back (``darkroom_atlas.calibrate.writeback``) leaves a parameter in one of three
forms: ``source: fitted`` with a ``fit`` record; ``source: assumed`` with a note saying that it
was not identifiable or prior dominated and is fixed at its stage E value; or, for an absorption
value that the record did not fit, the old quantity multiplied by ``10**s_abs`` with a note
saying so. The tests of the data files pin a placeholder value only while its quantity is in
none of these forms, and check the written ones with :func:`check_written`.
"""

import re

from darkroom_atlas.data.library import Library
from darkroom_atlas.data.provenance import Quantity, Source

_FIXED = re.compile(
    r"(?:not identifiable|prior dominated) in calibration ([^\s;]+); fixed at the stage E value"
)
_FOLDED = re.compile(r"s_abs = \S+ folded in \(spec D1 7\.1\) by calibration ([^\s;]+)")


def calibration_run(quantity: Quantity) -> str | None:
    """Run id of the calibration that wrote ``quantity``, ``None`` for a pre-calibration value."""
    if quantity.source is Source.FITTED:
        return quantity.fit.run_id
    note = quantity.note or ""
    match = _FIXED.search(note) or _FOLDED.search(note)
    return match.group(1) if match else None


def check_written(library: Library, quantity: Quantity, where: str) -> None:
    """Checks on a value that a calibration wrote: it lies inside its bounds, and the run it
    names is a calibration record of ``library`` that agrees with the fit record."""
    run_id = calibration_run(quantity)
    assert run_id is not None, f"{where}: not written by a calibration"
    record = library.calibration_record(run_id)  # DataNotFound for a run without a record
    if quantity.bounds is not None:
        lo, hi = quantity.bounds
        values = quantity.value if isinstance(quantity.value, list) else [quantity.value]
        assert all(lo <= v <= hi for v in values), where
    if quantity.source is Source.FITTED:
        fit = quantity.fit
        assert fit.identifiable, where  # a parameter that is not identifiable is not fitted
        assert fit.model_version == record.model_version, where
        assert fit.training_set_sha256 == record.training_set_sha256, where
    else:
        assert quantity.source is Source.ASSUMED, where
        assert quantity.fit is None, where
