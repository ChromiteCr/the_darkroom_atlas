"""D1.5a physical acceptance worksheet. No calibration or D1 reference access.

A protocol registers the split, acquisition plan and metrology before the blind
measurements arrive. Each independent observation is a roll processed in its own
fresh bath. See docs/d1.5-measurement.md for the estimand and capture protocol.
"""

import hashlib
import json
import math
from pathlib import Path
from statistics import fmean, stdev
from typing import Annotated, Literal, Self

from pydantic import BaseModel, ConfigDict, Field, StrictBool, model_validator
from scipy.stats import t

VERSION = "d1.5a-1"
ALPHA = 0.05
LIMIT_PCT = 5.0
REGIONS = ("shadow", "midtone", "highlight", "edge", "texture")
METRICS = (
    *(f"{quantity}.{region}" for quantity in ("transmission", "luminance") for region in REGIONS),
    "speed",
    "contrast",
    "overshoot",
    "halation_radius_um",
    "halation_energy",
    *(f"mtf.{freq}" for freq in ("2.5", "5", "10", "20", "30", "50")),
    "rms_48um",
    "power.0-10",
    "power.10-30",
    "power.30-50",
)
OUTPUTS = ("preview", "export")
# A lock prevents accidental edits. It is not an approval. No physical protocol
# has passed independent review at D0g3. Do not accept an approval from the input.
_APPROVED_PROTOCOLS: frozenset[str] = frozenset()

type Id = Annotated[str, Field(pattern=r"^[a-z0-9][a-z0-9._-]{0,95}$")]
type Digest = Annotated[str, Field(pattern=r"^[a-f0-9]{64}$")]
type Reading = Annotated[float, Field(ge=0)]


class _Record(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True, allow_inf_nan=False)


class Instrument(_Record):
    """Absolute bounds in that metric's native units for each side of a pair."""

    floor: Reading
    absolute_limit: Annotated[float, Field(gt=0)] | None
    reference_bound: Reading
    output_bound: Reading


class Case(_Record):
    """One exact formula, scene and assigned roll-to-bath inventory."""

    split: Literal["training", "uncertainty", "blind"]
    family: Id
    recipe_hash: Digest
    scene: Id
    rolls: Annotated[dict[Id, Id], Field(min_length=1)]


class Protocol(_Record):
    """A separately hashable preregistration. One build and device per plan."""

    version: Literal["d1.5a-1"]
    source: Literal["synthetic", "physical"]
    owner: Id
    build: Digest
    device: Id
    precision: Id
    scanner: Id
    acquisition_hash: Digest
    cases: dict[Id, Case]
    instruments: dict[Id, Instrument]

    @model_validator(mode="after")
    def check_inventory(self) -> Self:
        if self.instruments.keys() != set(METRICS):
            raise ValueError("instrument settings must cover exactly the D1.5a metrics")
        if {c.split for c in self.cases.values()} != {"training", "uncertainty", "blind"}:
            raise ValueError("register training, uncertainty and blind cases before scoring")
        assignments = {}
        rolls = set()
        baths = set()
        for case in self.cases.values():
            for attr in ("family", "recipe_hash", "scene"):
                key = (attr, getattr(case, attr))
                if assignments.setdefault(key, case.split) != case.split:
                    raise ValueError(f"{attr} occurs across splits")
            for roll, bath in case.rolls.items():
                if roll in rolls or bath in baths:
                    raise ValueError("independent units require distinct roll and bath ids")
                rolls.add(roll)
                baths.add(bath)
            if case.split == "blind" and len(case.rolls) < 2:
                raise ValueError("blind case needs at least two independent roll and bath pairs")
        return self

    def digest(self) -> str:
        payload = {
            "plan": self.model_dump(mode="json"),
            "alpha": ALPHA,
            "limit_pct": LIMIT_PCT,
            "metrics": METRICS,
            "outputs": OUTPUTS,
        }
        raw = json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False)
        return hashlib.sha256(raw.encode()).hexdigest()


class Observation(_Record):
    """One independently processed unit. Each triple is physical, preview, export."""

    record_hash: Digest
    clipping_matches: StrictBool
    polarity_matches: StrictBool
    detail_preserved: StrictBool
    registration_ok: StrictBool
    values: dict[Id, Annotated[list[Reading], Field(min_length=3, max_length=3)]]

    @model_validator(mode="after")
    def check_metrics(self) -> Self:
        if self.values.keys() - set(METRICS):
            raise ValueError("unknown metric in observation")
        for metric, values in self.values.items():
            if metric.startswith("transmission.") and max(values) > 1.0:
                raise ValueError("transmission must be a fraction in [0, 1]")
        return self


class Worksheet(_Record):
    protocol: Protocol
    protocol_hash: Digest
    observations: dict[Id, Observation]
    unsupported: dict[Id, Annotated[str, Field(min_length=1)]] = Field(default_factory=dict)

    @model_validator(mode="after")
    def check_binding(self) -> Self:
        if self.protocol.digest() != self.protocol_hash:
            raise ValueError("protocol hash mismatch")
        blind = {i: c for i, c in self.protocol.cases.items() if c.split == "blind"}
        if self.unsupported.keys() - blind.keys():
            raise ValueError("unsupported entry outside the blind cases")
        expected = {r for i, c in blind.items() if i not in self.unsupported for r in c.rolls}
        if self.observations.keys() - expected:
            raise ValueError("unexpected roll or output for unsupported chemistry")
        if len({o.record_hash for o in self.observations.values()}) != len(self.observations):
            raise ValueError("duplicate physical record")
        return self


def _critical(n: int, comparisons: int) -> float:
    # Two two-sided intervals per comparison, each with failure probability alpha/(2M).
    return float(t.isf(ALPHA / (4 * comparisons), n - 1))


def required_pairs(pilot_sd: float, half_width: float, comparisons: int) -> int:
    """Smallest number of independent pairs satisfying the planned t half-width."""
    if (
        not math.isfinite(pilot_sd)
        or pilot_sd < 0
        or not math.isfinite(half_width)
        or half_width <= 0
    ):
        raise ValueError("need finite nonnegative pilot SD and positive half-width")
    if type(comparisons) is not int or comparisons < 1:
        raise ValueError("comparison count must be a positive integer")
    low, high = 1, 2
    while _critical(high, comparisons) * pilot_sd > half_width * math.sqrt(high):
        low, high = high, 2 * high
        if high > 2**52:
            raise ValueError("required sample size exceeds numerical range")
    while high - low > 1:
        n = (high + low) // 2
        if _critical(n, comparisons) * pilot_sd <= half_width * math.sqrt(n):
            high = n
        else:
            low = n
    return high


def _score(pairs: list[tuple[float, float]], meter: Instrument, critical: float) -> dict:
    """Simultaneous bounds on the mean paired difference and the reference mean."""
    reference = [r for r, _ in pairs]
    delta = [p - r for r, p in pairs]
    multiplier = critical / math.sqrt(len(pairs))
    uncertainty = meter.reference_bound + meter.output_bound
    half_width = multiplier * stdev(reference) + meter.reference_bound
    lo, hi = fmean(reference) - half_width, fmean(reference) + half_width
    upper = abs(fmean(delta)) + multiplier * stdev(delta) + uncertainty
    result = {
        "n": len(pairs),
        "physical": fmean(reference),
        "output": fmean(p for _, p in pairs),
        "upper_abs": upper,
        "passed": False,
    }
    if lo > meter.floor and min(reference) > meter.floor:
        # Refuse a single failing pair even if its error cancels in the mean.
        worst = _at_limit(
            100 * max(abs(d) / r for d, r in zip(delta, reference, strict=True)), LIMIT_PCT
        )
        upper_pct = _at_limit(100 * upper / lo, LIMIT_PCT)
        result.update(
            upper_pct=upper_pct,
            worst_pct=worst,
            passed=max(upper_pct, worst) < LIMIT_PCT,
        )
    elif hi <= meter.floor and max(reference) <= meter.floor and meter.absolute_limit is not None:
        worst_abs = max(map(abs, delta))
        result.update(
            worst_abs=worst_abs,
            absolute_limit=meter.absolute_limit,
            passed=_at_limit(max(upper, worst_abs), meter.absolute_limit) < meter.absolute_limit,
        )
    else:
        result["reason"] = "measurement floor unresolved"
    if not all(math.isfinite(v) for v in result.values() if isinstance(v, float)):
        raise ValueError("nonfinite result while scoring measurements")
    return result


def _at_limit(error: float, limit: float) -> float:
    # Do not let the binary rounding of an exact 5.00% error turn it into a pass.
    return limit if math.isclose(error, limit, rel_tol=1e-12, abs_tol=0) else error


def assess(sheet: Worksheet) -> dict:
    """Return all failing cases, retaining the full preregistered multiplicity."""
    # Recheck the digest and observations even for callers with mutable nested models.
    sheet = Worksheet.model_validate(sheet.model_dump())
    plan = sheet.protocol
    cases = {key: c for key, c in plan.cases.items() if c.split == "blind"}
    count = len(cases) * len(OUTPUTS) * len(METRICS)
    reasons = []
    metrics = {}
    for key, case in cases.items():
        if key in sheet.unsupported:
            reasons.append(f"{key} unsupported chemistry: {sheet.unsupported[key]}")
            continue
        missing = case.rolls.keys() - sheet.observations.keys()
        if missing:
            reasons.append(f"{key} missing rolls: {', '.join(sorted(missing))}")
            continue
        rows = [sheet.observations[roll] for roll in case.rolls]
        for roll, obs in zip(case.rolls, rows, strict=True):
            for flag in (
                "clipping_matches",
                "polarity_matches",
                "detail_preserved",
                "registration_ok",
            ):
                if not getattr(obs, flag):
                    reasons.append(f"{key} {roll} failed {flag}")
        critical = _critical(len(rows), count)
        metrics[key] = {output: {} for output in OUTPUTS}
        for metric in METRICS:
            missing = [r for r in case.rolls if metric not in sheet.observations[r].values]
            if missing:
                reasons.append(f"{key} missing {metric}: {', '.join(sorted(missing))}")
                continue
            for col, output in enumerate(OUTPUTS, start=1):
                pairs = [(obs.values[metric][0], obs.values[metric][col]) for obs in rows]
                try:
                    score = _score(pairs, plan.instruments[metric], critical)
                except OverflowError as exc:
                    raise ValueError(f"{key} {metric} exceeds numerical range") from exc
                metrics[key][output][metric] = score
                if not score["passed"]:
                    reasons.append(
                        f"{key} {output} {metric}: {score.get('reason', 'limit failed')}"
                    )
    metrics_passed = not reasons
    if plan.source != "physical":
        reasons.append("synthetic measurements cannot verify a device")
    if sheet.protocol_hash not in _APPROVED_PROTOCOLS:
        reasons.append("physical protocol has no independent approval")
    status = "verified" if not reasons else "experimental"
    return {
        "version": VERSION,
        "protocol_hash": sheet.protocol_hash,
        "status": "unsupported" if sheet.unsupported else status,
        "passed": not reasons,
        "metrics_passed": metrics_passed,
        "confidence": 1 - ALPHA,
        "comparisons": count,
        "reasons": reasons,
        "metrics": metrics,
    }


def _unique_keys(items: list[tuple[str, object]]) -> dict:
    obj = {}
    for k, value in items:
        if k in obj:
            raise ValueError(f"duplicate JSON key: {k!r}")
        obj[k] = value
    return obj


def assess_file(path: Path) -> dict:
    """Load one UTF-8 JSON worksheet and reject ambiguous or malformed records."""
    obj = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_unique_keys)
    return assess(Worksheet.model_validate(obj))
