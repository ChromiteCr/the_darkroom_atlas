"""Validation report of one film (spec D1 8.1-8.4, 10 D1e).

:func:`validation_report` writes ``report.md`` (Chinese prose, English identifiers), one SVG per
figure (matplotlib, imported lazily: the ``report`` dependency group) and one CSV per curve.

Every applicable metric of the pair-metric table (:data:`~darkroom_atlas.validate.splits.
PAIR_METRICS`, spec 8.3) is evaluated against the preregistered :data:`THRESHOLDS`. The pair
status follows spec 8.2: a metric that has reference data but cannot be computed (NaN) fails the
pair. ``held_out=True`` needs a frozen calibration record whose freeze (registry hash, metrics
code hash, clean work tree, commit) matches the checkout, evaluates the held-out pairs once and
marks the record (spec 8.4). The simulation functions of ``validate.sensitometer``,
``validate.metrics`` and ``micro`` are imported inside the functions that use them; tests
replace the module-level ``_run_strips`` and ``_sim_*`` hooks.
"""

import csv
import dataclasses
import hashlib
import json
import math
import re
import subprocess
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import yaml
from scipy.interpolate import PchipInterpolator

from darkroom_atlas.data.library import Library
from darkroom_atlas.data.models import CalibrationRecord, PairStatus
from darkroom_atlas.pipeline import RunContext

__all__ = [
    "THRESHOLDS",
    "FreezeError",
    "MetricRow",
    "freeze_record",
    "metrics_code_sha256",
    "record_path",
    "thresholds_payload",
    "thresholds_sha256",
    "validation_report",
    "write_record",
]

# --------------------------------------------------------------------------------------
# Preregistered thresholds (spec 8.3; provisional until the owner confirms them, 8.4)
# --------------------------------------------------------------------------------------

THRESHOLDS: dict[str, dict[str, float | None]] = {
    # Spec 8.3 row 1: density RMS, D_ref = D_min* + 0.1 to the last point.
    "density_rms": {"training": 0.03, "held_out": 0.06},
    # Spec 8.3 row 2: maximum error.
    "density_max_error": {"training": 0.08, "held_out": 0.15},
    # Spec 8.3 row 3: |D_sim(x_left) - D_ref(x_left)|.
    "left_end_density": {"training": 0.03, "held_out": 0.05},
    # Spec 8.3 row 4: one-sided bound, D_sim(unexposed) - D_ref(x_left) <= 0.02.
    "fog_upper_bound": {"training": 0.02, "held_out": 0.02},
    # Spec 8.3 row 5: log H_m* difference.
    "log_h_m": {"training": 0.05, "held_out": 0.10},
    # Spec 8.3 row 6: density at log H_m* + 0.3 and + 0.6 (held out only).
    "toe_density": {"training": None, "held_out": 0.06},
    # Spec 8.3 rows 7 and 8: CI(t) points and table cells (training RMS and max, held out max).
    "ci_rms": {"training": 0.03, "held_out": None},
    "ci_max": {"training": 0.05, "held_out": 0.07},
    # Spec 8.3: T-Max RMS granularity |G - 8| <= 1.
    "granularity": {"training": 1.0, "held_out": None},
    # Spec 8.3: MTF tail RMS in percentage points.
    "mtf_tail": {"training": 3.0, "held_out": None},
    # Spec 8.3: spectral shape RMS in log S.
    "spectral_shape": {"training": 0.05, "held_out": None},
    # Spec 8.3: reciprocity fitted rows, one third of a stop.
    "reciprocity_fitted": {"training": 1.0 / 3.0, "held_out": None},
}
FOG_MARGIN = 0.02  # spec 8.3 row 4
TOE_OFFSETS = (0.3, 0.6)  # spec 8.3 row 6, log H above log H_m*
CI_TIME_TOL_S = 1e-6

# Internal checks (spec 8.3, flagged only, never counted in a status).
WITHIN_FLAGS: dict[str, float] = {
    "reciprocity": 0.5,  # unfitted rows, stops
    "granularity": 2.0,  # Tri-X x HC-110 B, |G - 17|
    "mtf_peak": 5.0,  # RMS above this is flagged, percentage points
    "spectral_absolute": 0.2,  # |mean difference| above this, log S
}
CI_REFERENCE_AIM = 0.56  # spec 8.1 item 3 baseline
_SMALL_TANK_ML = 473.0  # spec 6.1, fallback for the Tri-X time ratio in 8.1

_METRIC_CODE_FILES = ("metrics.py", "reference.py", "report.py", "splits.py")
_SPECTRAL_WINDOW_NM = (450.0, 600.0)  # spec 6.9 step 4
_SPECTRAL_STEP_NM = 5.0
_JOIN = " + "


class FreezeError(RuntimeError):
    """The held-out evaluation was refused (spec 8.4)."""


def thresholds_payload() -> dict[str, Any]:
    """The preregistered thresholds and the pair-metric table as a JSON-able dict (spec 8.4)."""
    from darkroom_atlas.validate.splits import PAIR_METRICS, PAIR_TIERS

    return {
        "thresholds": {k: dict(v) for k, v in sorted(THRESHOLDS.items())},
        "pair_metrics": {f"{m}|{b}": list(v) for (m, b), v in sorted(PAIR_METRICS.items())},
        "pair_tiers": {f"{m}|{b}": t for (m, b), t in sorted(PAIR_TIERS.items())},
    }


def thresholds_sha256() -> str:
    """SHA-256 of the canonical JSON of :func:`thresholds_payload`."""
    text = json.dumps(thresholds_payload(), sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def metrics_code_sha256() -> str:
    """Hash of ``validate/metrics.py``, ``reference.py``, ``report.py`` and ``splits.py`` (spec 8.4 step 3)."""
    here = Path(__file__).resolve().parent
    digest = hashlib.sha256()
    for name in _METRIC_CODE_FILES:
        digest.update(name.encode("utf-8") + b"\0")
        digest.update((here / name).read_bytes())
    return digest.hexdigest()


# --------------------------------------------------------------------------------------
# Rows
# --------------------------------------------------------------------------------------


@dataclass(frozen=True)
class MetricRow:
    """One scored metric: value, threshold and verdict. ``passed`` is None when not scored."""

    pair: str
    metric: str
    target: str
    value: float
    threshold: float | None
    unit: str
    passed: bool | None
    reason: str = ""

    @property
    def label(self) -> str:
        return f"{self.metric}:{self.target}"


def _row(
    pair: str, metric: str, target: str, value: float, tier: str, unit: str, reason: str = ""
) -> MetricRow:
    threshold = THRESHOLDS[metric][tier if tier in ("training", "held_out") else "training"]
    if threshold is None:
        return MetricRow(pair, metric, target, value, None, unit, None, reason)
    if not math.isfinite(value):
        return MetricRow(
            pair, metric, target, math.nan, threshold, unit, False, reason or "not computable"
        )
    return MetricRow(pair, metric, target, value, threshold, unit, value <= threshold, reason)


def _rms(err: np.ndarray) -> float:
    return float(np.sqrt(np.mean(err**2))) if err.size and np.all(np.isfinite(err)) else math.nan


def _amax(err: np.ndarray) -> float:
    return float(np.max(np.abs(err))) if err.size and np.all(np.isfinite(err)) else math.nan


# --------------------------------------------------------------------------------------
# Simulation hooks (replaced in tests)
# --------------------------------------------------------------------------------------


def _run_strips(conditions: Sequence[Any], ctx: RunContext) -> list[Any]:
    from darkroom_atlas.validate.sensitometer import sensitometric_batch

    return sensitometric_batch(conditions, ctx)


def _sim_metric(name: str) -> Callable[..., Any]:
    """Resolve a simulation metric of ``validate.metrics``; ``NotImplementedError`` if absent."""
    from darkroom_atlas.validate import metrics

    fn = getattr(metrics, name, None)
    if fn is None:
        raise NotImplementedError(f"validate.metrics.{name} is not available yet")
    return fn


def _sim_mtf(condition: Any, freqs: np.ndarray, ctx: RunContext) -> tuple[np.ndarray, np.ndarray]:
    mtf = _sim_metric("mtf_effective_exposure")
    periodic = mtf(
        condition,
        list(freqs),
        dataclasses.replace(ctx, profile="reference"),
        method="periodic",
        modulation=0.4,
    )
    small = mtf(
        condition,
        list(freqs),
        dataclasses.replace(ctx, profile="calibration"),
        method="small_signal",
    )
    return np.asarray(periodic), np.asarray(small)


def _sim_spectral(condition: Any, bands: np.ndarray, ctx: RunContext) -> np.ndarray:
    fn = _sim_metric("spectral_sensitivity")
    return np.asarray(
        fn(
            condition,
            ctx,
            exposure_time_s=condition.exposure_time_s,
            criteria=(0.3, 1.0),
            bands_nm=list(bands),
        )
    )


def _sim_granularity(condition: Any, ctx: RunContext) -> Any:
    return _sim_metric("rms_granularity")(condition, ctx, net_density=1.0, sample=True)


def _sim_reciprocity(
    condition: Any,
    times: np.ndarray,
    ctx: RunContext,
    *,
    development_percent: Sequence[float] | None = None,
    development_change: bool = True,
) -> np.ndarray:
    result = _sim_metric("reciprocity")(
        condition,
        list(times),
        ctx,
        development_change=development_change,
        development_percent=development_percent,
    )
    return np.asarray(result.stops, dtype=np.float64)


# --------------------------------------------------------------------------------------
# Evaluation of observations
# --------------------------------------------------------------------------------------


def _report_grid(obs: Any, curve_of: Callable[[str], Any]) -> Any:
    """Evaluate §8.3 on the source curve, independent of the §7.2 fit weights."""
    from darkroom_atlas.validate.metrics import speed_point

    if obs.kind not in ("density", "spectral"):
        return obs
    ref = curve_of(obs.item_id)
    curve = PchipInterpolator(ref.x, ref.y, extrapolate=False)
    if obs.kind == "density":
        start, _ = speed_point(ref.x, ref.y, ref.y[0])
        if not math.isfinite(start):
            raise ValueError(f"{obs.item_id}: reference does not reach D_min* + 0.10")
        # Include the exact crossing and every digitised point above it.
        x = np.r_[start, ref.x[ref.x > start]]
        y = curve(x)
    else:
        x = np.arange(420.0, 650.0 + 0.5 * _SPECTRAL_STEP_NM, _SPECTRAL_STEP_NM)
        x = x[(x >= ref.x[0]) & (x <= ref.x[-1])]
        lo, hi = _SPECTRAL_WINDOW_NM
        window = (lo <= x) & (x <= hi)
        if not window.any():
            raise ValueError(f"{obs.item_id}: no spectral normalisation window")
        y = curve(x) - np.max(curve(x[window]))
    return dataclasses.replace(
        obs,
        x=x,
        y=y,
        sigma=np.full(x.size, math.nan),
        weight=np.ones(x.size),
        n_effective=float(x.size),
        in_objective=False,
    )


@dataclass
class _Result:
    """Simulated values at the points of one observation; NaN where not computable."""

    obs: Any
    sim: np.ndarray
    reason: str = ""
    extra: dict[str, float] = field(default_factory=dict)

    @property
    def err(self) -> np.ndarray:
        return self.sim - self.obs.y


_ResultKey = tuple[str, str, str]


def _result_key(obs: Any) -> _ResultKey:
    """A developer publication can use one item id for a row of several temperatures."""
    return obs.kind, obs.item_id, repr(obs.condition)


def _group_key(cond: Any) -> str:
    return repr(dataclasses.replace(cond, times_s=(1.0,), source=""))


class _Evaluator:
    def __init__(
        self, ctx: RunContext, curve_of: Callable[[str], Any], time_of: dict[str, float]
    ) -> None:
        self.ctx = ctx
        self.diagnostics: list[str] = []
        self.curve_of = curve_of
        self.time_of = time_of
        self.strips: dict[str, Any] = {}
        self._ci: dict[str, dict[int, tuple[float, str]]] = {}
        self.reciprocity: dict[str, _Result] = {}  # every reciprocity row evaluated, by id

    def prepare(self, observations: Iterable[Any]) -> None:
        """Run one strip per condition class, over the union of the needed times."""
        groups: dict[str, tuple[Any, set[float]]] = {}
        for obs in observations:
            if obs.kind not in ("density", "ci", "table_ci", "speed") or obs.condition is None:
                continue
            key = _group_key(obs.condition)
            _cond, times = groups.setdefault(key, (obs.condition, set()))
            times.update(obs.condition.times_s)
        keys = []
        for key, (_, times) in groups.items():
            if key in self.strips:
                previous = self.strips[key].times_s
                if times.issubset(previous):
                    continue
                times.update(previous)
            keys.append(key)
        conditions = [
            dataclasses.replace(groups[k][0], times_s=tuple(sorted(groups[k][1])), source="")
            for k in keys
        ]
        if conditions:
            for key, strip in zip(keys, _run_strips(conditions, self.ctx), strict=True):
                self.strips[key] = strip
                # Inserting a snapshot can shift both row indices and integration steps.
                self._ci.pop(key, None)

    def _strip(self, obs: Any) -> tuple[Any, np.ndarray]:
        strip = self.strips[_group_key(obs.condition)]
        return strip, np.asarray(strip.times_s, dtype=np.float64)

    @staticmethod
    def _index(times: np.ndarray, t: float) -> int:
        i = int(np.argmin(np.abs(times - t)))
        if abs(times[i] - t) > CI_TIME_TOL_S * max(1.0, abs(t)):
            raise ValueError(f"time {t} s not in the simulated times {times}")
        return i

    def ci_at(self, obs: Any, t: float) -> tuple[float, str]:
        """CI of the strip at one development time; D_min is the unexposed patch (spec 6.5)."""
        from darkroom_atlas.validate.metrics import contrast_index_detail

        strip, times = self._strip(obs)
        i = self._index(times, t)
        cache = self._ci.setdefault(_group_key(obs.condition), {})
        if i not in cache:
            mv = contrast_index_detail(
                np.asarray(strip.log_h),
                np.asarray(strip.visual[i]),
                float(strip.base_fog_visual[i]),
            )
            cache[i] = (float(mv.value), mv.reason)
        return cache[i]

    def evaluate(self, obs: Any, *, absolute: bool = False) -> _Result:
        try:
            return getattr(self, f"_eval_{obs.kind}")(obs, absolute=absolute)
        except NotImplementedError as exc:
            return _Result(obs, np.full(obs.x.shape, math.nan), str(exc))
        except (ArithmeticError, ValueError, RuntimeError, OSError) as exc:
            return _Result(obs, np.full(obs.x.shape, math.nan), f"{type(exc).__name__}: {exc}")

    def _eval_density(self, obs: Any, *, absolute: bool) -> _Result:
        from darkroom_atlas.validate.metrics import d_min_star, speed_point

        strip, times = self._strip(obs)
        i = self._index(times, obs.condition.times_s[0])
        log_h, sim_d = np.asarray(strip.log_h), np.asarray(strip.visual[i])
        sim = np.full(obs.x.shape, math.nan)
        reason = ""
        finite = np.all(np.isfinite(sim_d))
        if not finite:
            reason = "simulated density is not finite"
        else:
            sim = PchipInterpolator(log_h, sim_d, extrapolate=False)(obs.x)
            if not np.all(np.isfinite(sim)):
                reason = "reference log H outside the simulated wedge"
        ref = self.curve_of(obs.item_id)
        d_ref, d_sim = d_min_star(ref.x, ref.y, log_h, sim_d)
        extra = {"d_ref_star": d_ref, "d_sim_star": d_sim, "fog": float(strip.base_fog_visual[i])}
        x_m, _ = speed_point(ref.x, ref.y, d_ref)
        toe = []
        for off in TOE_OFFSETS:
            x = x_m + off
            if (
                math.isfinite(x_m)
                and finite
                and log_h[0] <= x <= log_h[-1]
                and ref.x[0] <= x <= ref.x[-1]
            ):
                d_s = float(PchipInterpolator(log_h, sim_d, extrapolate=False)(x))
                d_r = float(PchipInterpolator(ref.x, ref.y, extrapolate=False)(x))
                toe.append(d_s - d_r)
            else:
                toe.append(math.nan)
        extra["toe_err"] = _amax(np.array(toe))
        return _Result(obs, sim, reason, extra)

    def _eval_ci(self, obs: Any, *, absolute: bool) -> _Result:
        sims, reasons = [], []
        for t in obs.x:
            value, reason = self.ci_at(obs, float(t))
            sims.append(value)
            if reason and not math.isfinite(value):
                reasons.append(reason)
        return _Result(obs, np.array(sims), "; ".join(sorted(set(reasons))))

    _eval_table_ci = _eval_ci

    def _eval_speed(self, obs: Any, *, absolute: bool) -> _Result:
        from darkroom_atlas.validate.metrics import d_min_star, iso_speed

        strip, times = self._strip(obs)
        fog = np.full(times.size, math.nan)
        for item_id in obs.item_id.split(_JOIN):
            t = self.time_of.get(item_id)
            if t is None:
                continue
            ref = self.curve_of(item_id)
            i = self._index(times, t)
            fog[i] = d_min_star(ref.x, ref.y, np.asarray(strip.log_h), np.asarray(strip.visual[i]))[
                1
            ]
        keep = np.isfinite(fog)
        if not keep.any():
            return _Result(obs, np.array([math.nan]), "no reference curve gives D_min*")
        sub = dataclasses.replace(
            strip,
            times_s=times[keep],
            visual=np.asarray(strip.visual)[keep],
            type2=np.asarray(strip.type2)[keep],
            base_fog_visual=np.asarray(strip.base_fog_visual)[keep],
            base_fog_type2=np.asarray(strip.base_fog_type2)[keep],
        )
        res = iso_speed(sub, density="visual", base_fog=fog[keep])
        return _Result(obs, np.array([res.log_h_m]), res.reason)

    def _eval_mtf(self, obs: Any, *, absolute: bool) -> _Result:
        periodic, small = _sim_mtf(obs.condition, obs.x, self.ctx)
        keep = obs.x <= 30.0
        if keep.any():
            delta = _amax((periodic - small)[keep])
            flag = "" if delta <= 3.0 else "（警告）"
            self.diagnostics.append(
                f"- `{obs.item_id}` {min(obs.x[keep]):g}–{max(obs.x[keep]):g} c/mm："
                f"参考档周期条带（m = 0.4）与标定档小信号最大差 {_fmt(delta)} 个百分点"
                f"（上限 3）{flag}。"
            )
        return _Result(obs, periodic)

    def _eval_spectral(self, obs: Any, *, absolute: bool) -> _Result:
        k = 1 if "d1.0" in obs.item_id else 0
        a, b = _SPECTRAL_WINDOW_NM
        sim = _sim_spectral(obs.condition, obs.x, self.ctx)[:, k]
        if not absolute:
            sim = sim - float(np.max(sim[(a <= obs.x) & (obs.x <= b)]))
        return _Result(obs, sim)

    def _eval_granularity(self, obs: Any, *, absolute: bool) -> _Result:
        g = _sim_granularity(obs.condition, self.ctx)
        flag = "（警告）" if g.b_ap > 0.05 or g.truncated_fraction > 1e-3 else ""
        self.diagnostics.append(
            f"- `{obs.item_id}` 抽样 G = {_fmt(g.rms)}，标准误差 {_fmt(g.standard_error)}，"
            f"期望 G = {_fmt(g.expected_rms)}，b_ap = {_fmt(g.b_ap)}，"
            f"截断比例 {_fmt(g.truncated_fraction)}{flag}。"
        )
        return _Result(obs, np.array([g.rms]))

    def _eval_reciprocity(self, obs: Any, *, absolute: bool) -> _Result:
        """Mean stops of the two criteria under Kodak's paired development change (spec 6.8,
        scored); a row with a change also gets the stops at the unchanged development
        (``extra["standard_stops"]``, information only)."""
        pct = float(getattr(obs, "development_percent", 0.0))
        stops = _sim_reciprocity(
            obs.condition, obs.x, self.ctx, development_percent=[pct] * obs.x.size
        )
        extra = {"development_percent": pct, "standard_stops": math.nan}
        if pct != 0.0:
            standard = _sim_reciprocity(obs.condition, obs.x, self.ctx, development_change=False)
            extra["standard_stops"] = float(np.mean(standard[0, :2]))
        result = _Result(obs, np.mean(stops[:, :2], axis=1), extra=extra)
        self.reciprocity[obs.item_id] = result
        return result


# --------------------------------------------------------------------------------------
# Pairs
# --------------------------------------------------------------------------------------


@dataclass
class _PairReport:
    material_id: str
    developer_id: str
    tier: str
    rows: list[MetricRow] = field(default_factory=list)
    headline: float | None = None
    baseline: float | None = None
    baseline_note: str = ""
    partial: bool = False
    evaluated: bool = True

    @property
    def name(self) -> str:
        return f"{self.material_id} x {self.developer_id}"

    @property
    def status(self) -> str:
        if self.tier == "predicted":
            return "predicted"
        if any(r.passed is False for r in self.rows):
            return "failed"
        # validated needs at least one scored metric; nothing scored is never a pass
        return "validated" if any(r.passed is True for r in self.rows) else "not_scored"

    def failed_metrics(self) -> list[str]:
        out = []
        for r in self.rows:
            if r.passed is False:
                why = r.reason or f"{r.value:.4g} > {r.threshold:.4g}"
                out.append(f"{r.label}: {why}")
        return out


def _match(obs_list: Sequence[Any], metric_target: str, kinds: tuple[str, ...]) -> list[Any]:
    return [o for o in obs_list if o.kind in kinds and (o.item_id == metric_target)]


def _result(obs: Any, ev: _Evaluator, results: dict[_ResultKey, _Result]) -> _Result:
    key = _result_key(obs)
    if key not in results:
        results[key] = ev.evaluate(obs)
    return results[key]


def _pair_rows(
    pair: _PairReport,
    ids: Sequence[str],
    obs_list: Sequence[Any],
    ev: _Evaluator,
    results: dict[_ResultKey, _Result],
    only: Sequence[str] | None,
) -> None:
    """Score every applicable metric id of the pair (spec 8.3 pair-metric table)."""
    tier = pair.tier
    name = pair.name
    table: list[Any] = [o for o in obs_list if o.kind == "table_ci"]

    def res(obs: Any) -> _Result:
        return _result(obs, ev, results)

    for mid in ids:
        metric, target = mid.split(":", 1)
        if only is not None and not any(s in mid for s in only):
            continue
        if metric in (
            "density_rms",
            "density_max_error",
            "left_end_density",
            "fog_upper_bound",
            "toe_density",
        ):
            found = _match(obs_list, target, ("density",))
            if not found:
                pair.rows.append(
                    MetricRow(
                        name, metric, target, math.nan, None, "", False, "no reference observation"
                    )
                )
                continue
            r = res(found[0])
            reason = r.reason
            ex = r.extra
            if metric == "density_rms":
                pair.rows.append(_row(name, metric, target, _rms(r.err), tier, "D", reason))
            elif metric == "density_max_error":
                pair.rows.append(_row(name, metric, target, _amax(r.err), tier, "D", reason))
            elif metric == "left_end_density":
                v = abs(ex["d_sim_star"] - ex["d_ref_star"]) if ex else math.nan
                pair.rows.append(_row(name, metric, target, v, tier, "D", reason))
            elif metric == "fog_upper_bound":
                v = ex["fog"] - ex["d_ref_star"] if ex else math.nan
                pair.rows.append(_row(name, metric, target, v, tier, "D", reason))
                # the one-sided bound is D_sim(unexposed) <= D_ref(x_left) + 0.02
                row = pair.rows[-1]
                if math.isfinite(v):
                    pair.rows[-1] = dataclasses.replace(
                        row, threshold=FOG_MARGIN, passed=v <= FOG_MARGIN
                    )
            else:
                pair.rows.append(
                    _row(
                        name,
                        metric,
                        target,
                        ex.get("toe_err", math.nan) if ex else math.nan,
                        tier,
                        "D",
                        reason,
                    )
                )
        elif metric == "log_h_m":
            found = [o for o in obs_list if o.kind == "speed" and f"{target}-" in o.item_id]
            if not found:
                pair.rows.append(
                    MetricRow(
                        name,
                        metric,
                        target,
                        math.nan,
                        None,
                        "",
                        False,
                        "reference does not bracket delta D = 0.80",
                    )
                )
                continue
            r = res(found[0])
            pair.rows.append(_row(name, metric, target, _amax(r.err), tier, "log H", r.reason))
        elif metric == "ci_at_time":
            found = _match(obs_list, target, ("ci",))
            if not found:
                pair.rows.append(
                    MetricRow(
                        name, metric, target, math.nan, None, "", False, "no reference observation"
                    )
                )
                continue
            r = res(found[0])
            _ci_rows(pair, target, r.err, tier, r.reason)
        elif metric == "table_ci":
            if not table:
                pair.rows.append(
                    MetricRow(name, metric, target, math.nan, None, "", False, "no table cells")
                )
                continue
            err, reasons = [], []
            for o in table:
                r = res(o)
                err.append(float(r.err[0]))
                if r.reason:
                    reasons.append(r.reason)
            _ci_rows(pair, target, np.array(err), tier, "; ".join(sorted(set(reasons))), table=True)
        elif metric in ("mtf_tail", "spectral_shape", "granularity", "reciprocity_fitted"):
            kinds = {
                "mtf_tail": ("mtf",),
                "spectral_shape": ("spectral",),
                "granularity": ("granularity",),
                "reciprocity_fitted": ("reciprocity",),
            }[metric]
            path = target.split("#", 1)[0]
            found = [
                o
                for o in obs_list
                if o.kind in kinds
                and (
                    o.item_id == target
                    or o.item_id.startswith(target + "/")
                    or (metric == "reciprocity_fitted" and o.item_id.startswith(path))
                )
            ]
            if not found:
                pair.rows.append(
                    MetricRow(
                        name, metric, target, math.nan, None, "", False, "no reference observation"
                    )
                )
                continue
            err = np.concatenate([res(o).err for o in found])
            reason = "; ".join(sorted({res(o).reason for o in found if res(o).reason}))
            if metric == "granularity":
                v, unit = (_amax(err), "G")
            elif metric == "reciprocity_fitted":
                v, unit = (_amax(err), "stops")
            elif metric == "mtf_tail":
                v, unit = (_rms(err), "percentage points")
            else:
                v, unit = (_rms(err), "log S")
            pair.rows.append(_row(name, metric, target, v, tier, unit, reason))
        else:
            pair.rows.append(
                MetricRow(name, metric, target, math.nan, None, "", False, "unknown metric")
            )


def _ci_rows(
    pair: _PairReport, target: str, err: np.ndarray, tier: str, reason: str, table: bool = False
) -> None:
    metric = "table_ci" if table else "ci_at_time"
    for stat, key, fn in (("rms", "ci_rms", _rms), ("max", "ci_max", _amax)):
        threshold = THRESHOLDS[key][tier if tier == "training" else "held_out"]
        v = fn(err)
        if threshold is None:
            continue
        if not math.isfinite(v):
            row = MetricRow(
                pair.name,
                f"{metric}/{stat}",
                target,
                math.nan,
                threshold,
                "CI",
                False,
                reason or "not computable",
            )
        else:
            row = MetricRow(
                pair.name, f"{metric}/{stat}", target, v, threshold, "CI", v <= threshold, reason
            )
        pair.rows.append(row)


# --------------------------------------------------------------------------------------
# Headline and naive baseline (spec 8.1 item 3)
# --------------------------------------------------------------------------------------


def _tank_volume(obs: Any) -> float:
    return float(obs.condition.tank.volume_ml)


def _time_to_ci56(
    train_obs: Sequence[Any], developer: str, dilution: str, tank_ml: float, temp_c: float
) -> float:
    """Training time to CI 0.56 of Tri-X for one developer, dilution, tank and temperature."""
    from darkroom_atlas.validate.metrics import time_to_ci

    tri = [
        o
        for o in train_obs
        if o.condition is not None and o.condition.material_id == "kodak/tri-x-400"
    ]
    for o in tri:
        c = o.condition
        if (
            o.kind == "table_ci"
            and c.developer == developer
            and c.dilution == dilution
            and abs(_tank_volume(o) - tank_ml) < 1e-6
            and abs(c.temperature_c - temp_c) < 0.05
            and abs(float(o.y[0]) - CI_REFERENCE_AIM) < 1e-9
        ):
            return float(o.x[0])
    for o in tri:
        c = o.condition
        if (
            o.kind == "ci"
            and c.developer == developer
            and c.dilution == dilution
            and abs(_tank_volume(o) - tank_ml) < 1e-6
            and abs(c.temperature_c - temp_c) < 0.05
        ):
            return float(time_to_ci(o.x, o.y, CI_REFERENCE_AIM))
    return math.nan


def _time_ratio(train_obs: Sequence[Any], cond: Any, tank_ml: float) -> float:
    """``r = t_TriX x D-76(20 C, same tank, same dilution) / t_TriX x X(T, ...)`` (spec 8.1)."""
    t_x = _time_to_ci56(train_obs, cond.developer, cond.dilution, tank_ml, cond.temperature_c)
    t_d = math.nan
    for dilution in (cond.dilution, "stock"):
        t_d = _time_to_ci56(train_obs, "d-76", dilution, tank_ml, 20.0)
        if math.isfinite(t_d):
            break
    return t_d / t_x if math.isfinite(t_d) and math.isfinite(t_x) and t_x > 0 else math.nan


def _baseline_ci(train_obs: Sequence[Any], cond: Any, t: float) -> float:
    from darkroom_atlas.validate.metrics import ci_at_times

    # Spec 8.1: if Tri-X lacks the requested tank, use the small tank for both
    # sides of the ratio and the T-Max reference, keeping temperature and dilution.
    tank_ml = float(cond.tank.volume_ml)
    r = _time_ratio(train_obs, cond, tank_ml)
    if not math.isfinite(r) and tank_ml != _SMALL_TANK_ML:
        tank_ml = _SMALL_TANK_ML
        r = _time_ratio(train_obs, cond, tank_ml)
    if not math.isfinite(r):
        return math.nan
    for dilution in (cond.dilution, "stock"):
        for o in train_obs:
            c = o.condition
            if (
                o.kind == "ci"
                and c is not None
                and c.material_id == "kodak/t-max-100"
                and c.developer == "d-76"
                and abs(_tank_volume(o) - tank_ml) < 1e-6
                and c.dilution == dilution
            ):
                return float(ci_at_times(o.x, o.y, np.array([t * r]))[0])
    return math.nan


def _headline(
    pair: _PairReport,
    held_obs: Sequence[Any],
    train_obs: Sequence[Any],
    results: dict[_ResultKey, _Result],
    ev: _Evaluator,
) -> None:
    """Held-out headline number and the naive baseline's (spec 8.1 item 3)."""
    mine = [
        o
        for o in held_obs
        if o.condition is not None
        and o.condition.material_id == pair.material_id
        and o.condition.developer == pair.developer_id
    ]
    if pair.developer_id in ("xtol", "hc-110-pre2019"):
        err, base = [], []
        for o in mine:
            if o.kind not in ("ci", "table_ci"):
                continue
            r = _result(o, ev, results)
            err.extend(r.err.tolist())
            for t, y in zip(o.x, o.y, strict=True):
                base.append(_baseline_ci(train_obs, o.condition, float(t)) - float(y))
        pair.headline = _rms(np.array(err)) if err else None
        pair.baseline = _rms(np.array(base)) if base else None
        pair.baseline_note = (
            ""
            if pair.baseline is not None and math.isfinite(pair.baseline)
            else "baseline not computable (no matching training time or reference range)"
        )
    elif pair.developer_id == "t-max-dev":
        err, base = [], []
        for o in mine:
            if o.kind != "density":
                continue
            r = _result(o, ev, results)
            err.extend(r.err.tolist())
            base.extend(_baseline_density(train_obs, o, ev.curve_of).tolist())
        pair.headline = _rms(np.array(err)) if err else None
        pair.baseline = _rms(np.array(base)) if base else None
        pair.baseline_note = (
            ""
            if pair.baseline is not None and math.isfinite(pair.baseline)
            else "baseline not computable"
        )


def _baseline_density(
    train_obs: Sequence[Any], o: Any, curve_of: Callable[[str], Any]
) -> np.ndarray:
    """T-Max x D-76 curves interpolated linearly in time at ``t * r`` (spec 8.1), per log H."""
    c = o.condition
    t = float(c.times_s[0])
    r = _time_ratio_tmax_dev(train_obs, c)
    d76 = sorted(
        (
            x
            for x in train_obs
            if x.kind == "density"
            and x.condition.material_id == "kodak/t-max-100"
            and x.condition.developer == "d-76"
        ),
        key=lambda x: x.condition.times_s[0],
    )
    if not math.isfinite(r) or len(d76) < 2:
        return np.full(o.x.shape, math.nan)
    times = np.array([x.condition.times_s[0] for x in d76])
    # Cropping the training curves at their *own* speed points would remove
    # usable reference coverage at the requested exposures.
    refs = [curve_of(x.item_id) for x in d76]
    curves = np.array([PchipInterpolator(x.x, x.y, extrapolate=False)(o.x) for x in refs])
    target = t * r
    out = np.empty(o.x.size)
    for j in range(o.x.size):
        col = curves[:, j]
        if not np.all(np.isfinite(col)):
            out[j] = math.nan
            continue
        k = int(np.clip(np.searchsorted(times, target) - 1, 0, times.size - 2))
        w = (target - times[k]) / (times[k + 1] - times[k])
        out[j] = col[k] + w * (col[k + 1] - col[k])
    return out - o.y


def _time_ratio_tmax_dev(train_obs: Sequence[Any], cond: Any) -> float:
    """Tri-X time ratio D-76 / T-MAX Dev at 20 C in the small tank (spec 8.1)."""
    t_x = _time_to_ci56(
        train_obs, "t-max-dev", cond.dilution, float(cond.tank.volume_ml), cond.temperature_c
    )
    t_d = _time_to_ci56(train_obs, "d-76", "stock", float(cond.tank.volume_ml), 20.0)
    return t_d / t_x if math.isfinite(t_d) and math.isfinite(t_x) and t_x > 0 else math.nan


# --------------------------------------------------------------------------------------
# Freeze and record
# --------------------------------------------------------------------------------------


def _git(*args: str) -> str | None:
    """Standard output of ``git <args>`` in this checkout; ``None`` if git fails."""
    here = Path(__file__).resolve().parent
    try:
        done = subprocess.run(
            ["git", *args], cwd=here, capture_output=True, text=True, timeout=60, check=False
        )
    except (OSError, subprocess.SubprocessError):
        return None
    return done.stdout if done.returncode == 0 else None


def _repo_path(path: Path | None) -> str | None:
    """``path`` relative to the top of this checkout (POSIX); ``None`` if it lies outside."""
    top = _git("rev-parse", "--show-toplevel")
    if path is None or top is None:
        return None
    try:
        return Path(path).resolve().relative_to(Path(top.strip()).resolve()).as_posix()
    except ValueError:
        return None


def _git_state(ignore: Path | None = None) -> tuple[str | None, bool]:
    """``(HEAD commit, work tree clean)`` of the checkout; ``(None, False)`` if unavailable.

    ``ignore`` is one file that does not count: the calibration record itself, which is
    rewritten by the freeze and by the held-out evaluation and so cannot be part of the
    commit it names.
    """
    head = _git("rev-parse", "HEAD")
    status = _git("status", "--porcelain", "--untracked-files=all")
    if head is None or status is None:
        return None, False
    skip = _repo_path(ignore)
    dirty = [line[3:].strip().strip('"') for line in status.splitlines() if line.strip()]
    return head.strip(), all(name == skip for name in dirty)


def _changed_since(commit: str, ignore: Path | None = None) -> list[str] | None:
    """Tracked files that differ between ``commit`` and HEAD, without ``ignore``.

    ``None`` when git cannot compare the two (an unknown commit, for instance).
    """
    names = _git("diff", "--name-only", commit, "HEAD")
    if names is None:
        return None
    skip = _repo_path(ignore)
    return [n for n in (line.strip() for line in names.splitlines()) if n and n != skip]


def record_path(library: Library, run_id: str) -> Path:
    """Where the calibration record ``run_id`` of ``library`` is stored."""
    return Path(library.root) / "calibration" / f"{run_id}.yaml"


def _latest_record(library: Library, run_id: str | None) -> CalibrationRecord | None:
    base = Path(library.root) / "calibration"
    if run_id is not None:
        return library.calibration_record(run_id)
    if not base.is_dir():
        return None
    names = sorted(p.stem for p in base.glob("*.yaml") if not p.name.startswith("."))
    if not names:
        return None
    records = [library.calibration_record(n) for n in names]
    return max(records, key=lambda r: r.created_utc)


def _check_freeze(
    record: CalibrationRecord | None, *, after_unblinding: bool, path: Path | None = None
) -> CalibrationRecord:
    from darkroom_atlas.validate.splits import registry_sha256

    if record is None or not record.frozen:
        raise FreezeError("held-out evaluation refused: no frozen calibration record (spec 8.4)")
    if record.held_out_evaluated and not after_unblinding:
        raise FreezeError(
            f"held-out evaluation refused: record {record.run_id!r} was already evaluated once; "
            "re-evaluation is a new version and the report is marked after_unblinding (spec 8.4 step 5)"
        )
    problems = []
    if record.thresholds != thresholds_payload():
        problems.append("thresholds differ from the preregistered thresholds in this code")
    if record.split_registry_sha256 != registry_sha256():
        problems.append("split_registry_sha256 differs from the registry")
    if record.metrics_code_sha256 != metrics_code_sha256():
        problems.append(
            "metrics_code_sha256 differs from validate/metrics.py, reference.py, report.py, splits.py"
        )
    # The record names the commit it was frozen at and is itself rewritten after that commit
    # (by the freeze, then by this evaluation), so the record file is left out of both checks.
    commit, clean = _git_state(path)
    if commit is None:
        problems.append("git state unavailable")
    else:
        if not clean:
            problems.append("work tree is not clean")
        if record.git_commit != commit and _changed_since(str(record.git_commit), path) != []:
            problems.append(
                f"commit {commit[:10]} differs from the record's {str(record.git_commit)[:10]}"
            )
    if problems:
        raise FreezeError("held-out evaluation refused (spec 8.4 step 4): " + "; ".join(problems))
    return record


def _unwritten(record: CalibrationRecord, library: Library) -> list[str]:
    """Parameters of ``record`` whose value in the data files is not the record's value."""
    from darkroom_atlas.calibrate.writeback import unwritten_parameters

    return unwritten_parameters(record, library)


def freeze_record(library: Library, run_id: str | None = None) -> CalibrationRecord:
    """Freeze a calibration record (spec D1 8.4 step 3) and write it; return the frozen record.

    The work tree must be clean and committed, the record must have no penalised residual and
    its values must be the ones in the data files (written back, spec D1 7.8). The frozen record
    holds the 8.3 thresholds and pair-metric table, the hashes of the split registry and of the
    metric code, and the commit it was frozen at. The owner's confirmation of the thresholds
    (8.4 step 2) and the cross-mode test (step 1) come before this call and are not checked here.
    """
    from darkroom_atlas.validate.splits import registry_sha256

    record = _latest_record(library, run_id)
    if record is None:
        raise FreezeError("freeze refused: no calibration record")
    if record.frozen:
        raise FreezeError(f"freeze refused: record {record.run_id!r} is already frozen")
    penalised = sum(stage.n_penalised for stage in record.stages)
    if penalised:
        raise FreezeError(
            f"freeze refused: record {record.run_id!r} has {penalised} penalised residual(s) "
            "(spec D1 7.2)"
        )
    unwritten = _unwritten(record, library)
    if unwritten:
        raise FreezeError(
            f"freeze refused: {len(unwritten)} value(s) of record {record.run_id!r} are not in "
            f"the data files (write the record back first), e.g. {unwritten[0]}"
        )
    commit, clean = _git_state()
    if commit is None or not clean:
        raise FreezeError("freeze refused: the work tree must be clean and committed (spec 8.4)")
    frozen = record.model_copy(
        update={
            "git_commit": commit,
            "thresholds": thresholds_payload(),
            "split_registry_sha256": registry_sha256(),
            "metrics_code_sha256": metrics_code_sha256(),
            "frozen": True,
        }
    )
    frozen = CalibrationRecord.model_validate(frozen.model_dump())
    write_record(library, frozen)
    return frozen


def write_record(library: Library, record: CalibrationRecord) -> Path:
    """Write ``calibration/<run_id>.yaml`` and check that it loads back."""
    path = Path(library.root) / "calibration" / f"{record.run_id}.yaml"
    data = record.model_dump(mode="json")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(data, sort_keys=False, allow_unicode=True), encoding="utf-8")
    library.calibration_record(record.run_id)  # must load back
    return path


# --------------------------------------------------------------------------------------
# Output
# --------------------------------------------------------------------------------------


def _slug(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9.]+", "_", text).strip("_")


def _write_csv(path: Path, header: Sequence[str], columns: Sequence[np.ndarray]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for row in zip(*columns, strict=True):
            w.writerow([f"{float(v):.9g}" for v in row])


def _plot(
    path: Path,
    title: str,
    xlabel: str,
    ylabel: str,
    series: Sequence[tuple[str, np.ndarray, np.ndarray, str]],
) -> bool:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return False
    fig, ax = plt.subplots(figsize=(6, 4))
    for label, x, y, style in series:
        ax.plot(x, y, style, label=label, linewidth=1.2, markersize=3)
    ax.set_title(title, fontsize=9)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.legend(fontsize=6)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, format="svg")
    plt.close(fig)
    return True


def _data_hashes(root: Path) -> tuple[str, list[tuple[str, str]]]:
    rows = []
    for p in sorted(Path(root).rglob("*")):
        if p.is_file() and not p.name.startswith("."):
            rows.append(
                (p.relative_to(root).as_posix(), hashlib.sha256(p.read_bytes()).hexdigest())
            )
    digest = hashlib.sha256("\n".join(f"{n} {h}" for n, h in rows).encode()).hexdigest()
    return digest, rows


def _fmt(v: float, nd: int = 4) -> str:
    return "NaN" if not math.isfinite(v) else f"{v:.{nd}g}"


_VERDICT = {True: "通过", False: "未通过", None: "未评分"}


def _parameter_section(record: CalibrationRecord | None) -> list[str]:
    lines = ["## 参数状态", ""]
    if record is None:
        return [
            *lines,
            "没有标定记录：全部参数为未标定（uncalibrated），数据文件里的数值是先验或假设值。",
            "",
        ]
    fitted = [
        p
        for p in record.parameters
        if p.identifiable and not p.prior_dominated and p.method != "prior"
    ]
    assumed = [p for p in record.parameters if p not in fitted]
    lines += [
        (
            f"标定记录 `{record.run_id}`：已拟合（fitted，可辨识且不由先验主导）{len(fitted)} 个；"
            f"假设（assumed，不可辨识或先验主导）{len(assumed)} 个；"
            "记录之外的参数未标定（uncalibrated）。"
        ),
        "",
        "| 参数 | 值 | 单位 | 状态 | σ（变换后） | 方法 | 在界上 |",
        "|------|----|------|------|-------------|------|--------|",
    ]
    for p in record.parameters:
        state = "fitted" if p in fitted else "assumed"
        lines.append(
            f"| `{p.name}` | {p.value:.6g} | {p.unit} | {state} | {p.sigma_transformed:.3g} | {p.method} | {'是' if p.at_bound else '否'} |"
        )
    lines.append("")
    if record.singular_values:
        lines += ["奇异值谱（各块）：", ""]
        lines += [
            f"- `{k}`：{', '.join(f'{v:.3g}' for v in vals[:8])}{' ...' if len(vals) > 8 else ''}"
            for k, vals in record.singular_values.items()
        ]
        lines.append("")
    return lines


def validation_report(
    material_id: str,
    ctx: RunContext,
    out_dir: Path,
    *,
    held_out: bool = False,
    after_unblinding: bool = False,
    run_id: str | None = None,
    start: Path | None = None,
    pairs: Sequence[str] | None = None,
    only: Sequence[str] | None = None,
) -> Path:
    """Write the validation report of ``material_id`` into ``out_dir``; return ``report.md``.

    ``pairs`` (developer ids, or ``"<material>/<developer>"``) and ``only`` (substrings of metric
    ids such as ``char-35mm-d76-08min``) restrict the report to a quick partial one: its statuses
    cover the selected metrics only, are marked ``partial`` and are never written to the record.
    ``held_out=True`` follows spec 8.4: it refuses unless the record is frozen and the freeze
    matches this checkout (thresholds, hashes, commit, clean tree), evaluates the held-out pairs
    and marks the record evaluated. It refuses a partial run and a film without held-out pairs,
    so neither can use up the single evaluation. A start file previews an in-memory
    training model without selecting or updating a calibration record. A repeat after unblinding writes a new
    report and leaves the original scores in the frozen record.
    """
    from darkroom_atlas import ATLAS_VERSION
    from darkroom_atlas.validate.reference import (
        held_out_observations,
        training_observations,
        within_check_observations,
    )
    from darkroom_atlas.validate.splits import (
        PAIR_METRICS,
        PAIR_TIERS,
        LeakageError,
        TrainingLibrary,
    )

    library = ctx.library
    pairs_all = sorted(k for k in PAIR_TIERS if k[0] == material_id)
    if not pairs_all:
        raise ValueError(f"unknown material {material_id!r} for the validation report")
    partial = pairs is not None or only is not None
    if held_out:
        # the one held-out evaluation (spec 8.4) covers every metric of every pair
        if partial:
            raise ValueError("a held-out evaluation cannot be partial (--pair / --only)")
        if not any(PAIR_TIERS[k] == "held_out" for k in pairs_all):
            raise ValueError(f"{material_id!r} has no held-out pairs to evaluate")
    train_view = TrainingLibrary(library)
    preview = None
    if start is not None:
        from darkroom_atlas.calibrate.fit import load_start_values, start_library

        if run_id is not None or held_out or after_unblinding:
            raise ValueError(
                "--start is training only and excludes --run-id, --held-out and --after-unblinding"
            )
        overlay = start_library(train_view, load_start_values(start))
        ctx = dataclasses.replace(ctx, library=overlay)
        encoded = json.dumps(dict(overlay.overrides), sort_keys=True, allow_nan=False).encode()
        preview = (Path(start).name, hashlib.sha256(encoded).hexdigest(), len(overlay.overrides))
        record = None
    else:
        record = _latest_record(library, run_id)
    if held_out:
        path = record_path(library, record.run_id) if record is not None else None
        record = _check_freeze(record, after_unblinding=after_unblinding, path=path)
    if record is not None and (missing := _unwritten(record, library)):
        raise FreezeError(
            f"report refused: active data differ from calibration {record.run_id!r} "
            f"({len(missing)} values, including {missing[0]}). "
            "Use matching data or preview a training checkpoint with --start."
        )
    selected = [k for k in pairs_all if pairs is None or k[1] in pairs or f"{k[0]}/{k[1]}" in pairs]
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    train_obs_all = training_observations(train_view)
    time_of = {
        o.item_id: float(o.condition.times_s[0])
        for o in train_obs_all
        if o.kind == "density" and o.condition is not None
    }
    held_obs_all = held_out_observations(library, record) if held_out and record else []
    for o in held_obs_all:
        if o.kind == "density" and o.condition is not None:
            time_of[o.item_id] = float(o.condition.times_s[0])

    def curve_of(item_id: str) -> Any:
        try:
            return train_view.reference_curve(item_id)
        except LeakageError:
            if not held_out:
                raise
            return library.reference_curve(item_id)

    train_obs_all = [_report_grid(o, curve_of) for o in train_obs_all]
    held_obs_all = [_report_grid(o, curve_of) for o in held_obs_all]
    ev = _Evaluator(ctx, curve_of, time_of)
    results: dict[_ResultKey, _Result] = {}
    reports: list[_PairReport] = []
    scoring: list[tuple[_PairReport, list[str], list[Any]]] = []
    all_obs: list[Any] = []
    for key in selected:
        tier = PAIR_TIERS[key]
        pair = _PairReport(key[0], key[1], tier, partial=partial)
        reports.append(pair)
        if tier == "predicted":
            continue
        if tier == "held_out" and not held_out:
            pair.evaluated = False
            continue
        source = held_obs_all if tier == "held_out" else train_obs_all
        mine = [
            o
            for o in source
            if o.condition is not None
            and o.condition.material_id == key[0]
            and (
                o.condition.developer == key[1]
                or o.kind in ("mtf", "spectral", "granularity", "reciprocity", "density", "speed")
            )
        ]
        ids = [m for m in PAIR_METRICS[key] if only is None or any(s in m for s in only)]
        all_obs.extend(o for o in mine if _needed(o, ids))
        scoring.append((pair, ids, mine))

    # A check can need another snapshot of a strip already used by a scored metric.
    # Share the simulation, keeping those checks outside the scores and the headline.
    checks = []
    if not partial:
        checks = [
            o
            for o in within_check_observations(train_view)
            if o.condition is not None and o.condition.material_id == material_id
        ]
    ev.prepare([*all_obs, *checks])
    for pair, ids, mine in scoring:
        _pair_rows(pair, ids, mine, ev, results, only)
        if pair.tier == "held_out" and not partial:
            _headline(pair, held_obs_all, train_obs_all, results, ev)

    figures = _write_outputs(out_dir, reports, results, all_obs, ctx)
    within = _within_rows(checks, ev)
    reciprocity_rows = _reciprocity_rows(ev, material_id, out_dir)
    md = _render(
        material_id,
        ctx,
        record,
        reports,
        within,
        figures,
        library,
        ATLAS_VERSION,
        held_out,
        after_unblinding,
        partial,
        out_dir,
        reciprocity=reciprocity_rows,
        preview=preview,
        diagnostics=ev.diagnostics,
    )
    path = out_dir / "report.md"
    path.write_text(md, encoding="utf-8")

    evaluated_held = any(p.tier == "held_out" and p.evaluated for p in reports)
    # Re-evaluation after unblinding must never replace the preregistered scores (8.4).
    if held_out and evaluated_held and record is not None and not record.held_out_evaluated:
        sha = thresholds_sha256()
        new = [
            PairStatus(
                material_id=p.material_id,
                developer_id=p.developer_id,
                tier=p.tier,  # type: ignore[arg-type]
                status="failed" if p.status == "not_scored" else p.status,  # type: ignore[arg-type]
                headline=p.headline
                if p.headline is not None and math.isfinite(p.headline)
                else None,
                baseline_headline=p.baseline
                if p.baseline is not None and math.isfinite(p.baseline)
                else None,
                failed_metrics=p.failed_metrics()
                or (["no metric scored"] if p.status == "not_scored" else []),
                thresholds_sha256=sha,
                after_unblinding=after_unblinding,
            )
            for p in reports
            if p.evaluated
        ]
        keep = [
            s
            for s in record.pair_statuses
            if not (s.material_id == material_id and s.thresholds_sha256 == sha)
        ]
        updated = record.model_copy(
            update={"held_out_evaluated": True, "pair_statuses": [*keep, *new]}
        )
        write_record(library, CalibrationRecord.model_validate(updated.model_dump()))
    return path


def _needed(o: Any, ids: Sequence[str]) -> bool:
    """Whether a selected metric id needs this observation's strip."""
    for m in ids:
        metric, target = m.split(":", 1)
        if (
            o.kind == "density"
            and metric.startswith(("density", "left_end", "fog", "toe"))
            and o.item_id == target
        ):
            return True
        if o.kind == "speed" and metric == "log_h_m" and f"{target}-" in o.item_id:
            return True
        if o.kind == "ci" and metric == "ci_at_time" and o.item_id == target:
            return True
        if o.kind == "table_ci" and metric == "table_ci":
            return True
        if o.kind in ("mtf", "spectral", "granularity", "reciprocity"):
            return True
    return False


def _within_rows(obs: Sequence[Any], ev: _Evaluator) -> list[tuple[str, str, float, str]]:
    rows = []
    for o in obs:
        absolute = o.kind == "spectral"
        r = ev.evaluate(o, absolute=absolute)
        err = r.err
        if o.kind == "spectral":
            v = float(np.mean(err)) if np.all(np.isfinite(err)) else math.nan
            flag = WITHIN_FLAGS["spectral_absolute"]
            bad = not math.isfinite(v) or abs(v) > flag
            note = f"|mean| > {flag}" if bad else ""
        elif o.kind == "mtf":
            v = _rms(err)
            flag = WITHIN_FLAGS["mtf_peak"]
            bad = not math.isfinite(v) or v > flag
            note = f"RMS > {flag}" if bad else ""
        elif o.kind == "granularity":
            v = _amax(err)
            bad = not math.isfinite(v) or v > WITHIN_FLAGS["granularity"]
            note = f"|G - 17| > {WITHIN_FLAGS['granularity']}" if bad else ""
        elif o.kind == "reciprocity":
            v = _amax(err)
            bad = not math.isfinite(v) or v > WITHIN_FLAGS["reciprocity"]
            note = f"> {WITHIN_FLAGS['reciprocity']} stop" if bad else ""
        else:
            v = _rms(err)
            bad, note = (not math.isfinite(v)), ""
        if r.reason:
            note = (note + "; " + r.reason).strip("; ")
        rows.append(
            (
                o.item_id.removeprefix("kodak/"),
                o.kind,
                v,
                ("标出：" + note) if (bad or note) else "",
            )
        )
    return rows


def _reciprocity_rows(
    ev: _Evaluator, material_id: str, out_dir: Path
) -> list[tuple[float, str, float, float, float, float, bool]]:
    """Every reciprocity row the report evaluated, by exposure time, and ``csv/reciprocity.csv``.

    A row is ``(t, item, Kodak stops, development change %, stops under that change (spec
    6.8, the value checked), stops at the unchanged development (information only; NaN for a
    row without a change), scored as a training row)``.
    """
    rows = []
    for item_id, r in ev.reciprocity.items():
        o = r.obs
        if o.condition is None or o.condition.material_id != material_id:
            continue
        rows.append(
            (
                float(o.x[0]),
                item_id.removeprefix("kodak/"),
                float(o.y[0]),
                float(r.extra.get("development_percent", 0.0)),
                float(r.sim[0]),
                float(r.extra.get("standard_stops", math.nan)),
                bool(o.in_objective),
            )
        )
    rows.sort()
    if rows:
        _write_csv(
            out_dir / "csv" / "reciprocity.csv",
            [
                "indicated_time_s",
                "kodak_stops",
                "development_change_percent",
                "simulated_stops",
                "simulated_stops_standard_development",
                "training",
            ],
            [np.array([row[k] for row in rows], dtype=np.float64) for k in (0, 2, 3, 4, 5, 6)],
        )
    return rows


def _write_outputs(
    out_dir: Path,
    reports: list[_PairReport],
    results: dict[_ResultKey, _Result],
    observations: Sequence[Any],
    ctx: RunContext,
) -> list[Path]:
    """One CSV per curve and one SVG per figure; returns the figure paths."""
    figures: list[Path] = []
    seen = set()
    by_pair: dict[str, list[Any]] = {}
    groups: dict[str, list[Any]] = {}
    for o in observations:
        result_key = _result_key(o)
        if result_key in seen or result_key not in results:
            continue
        seen.add(result_key)
        r = results[result_key]
        base = _slug(o.item_id)
        if o.kind == "density":
            _write_csv(
                out_dir / "csv" / f"{base}.csv",
                ["log_h", "reference", "simulated"],
                [o.x, o.y, r.sim],
            )
            by_pair.setdefault(
                f"{o.condition.material_id}|{o.condition.developer}|char", []
            ).append((o, r))
        elif o.kind == "ci":
            _write_csv(
                out_dir / "csv" / f"{base}.csv",
                ["time_s", "reference_ci", "simulated_ci"],
                [o.x, o.y, r.sim],
            )
            by_pair.setdefault(f"{o.condition.material_id}|{o.condition.developer}|ci", []).append(
                (o, r)
            )
        elif o.kind in ("mtf", "spectral"):
            _write_csv(
                out_dir / "csv" / f"{base}.csv", ["x", "reference", "simulated"], [o.x, o.y, r.sim]
            )
            by_pair.setdefault(f"{o.condition.material_id}|{o.item_id}|{o.kind}", []).append((o, r))
        elif o.kind == "table_ci":
            key = f"{o.condition.material_id}|{o.condition.developer}"
            groups.setdefault(key, []).append((o, r))
    for key, items in groups.items():
        name = _slug(key)
        _write_csv(
            out_dir / "csv" / f"table_ci_{name}.csv",
            ["t_cell_s", "ci_aim", "ci_simulated", "temperature_c"],
            [
                np.array([o.x[0] for o, _ in items]),
                np.array([o.y[0] for o, _ in items]),
                np.array([r.sim[0] for _, r in items]),
                np.array([o.condition.temperature_c for o, _ in items]),
            ],
        )
        fig = out_dir / f"table_ci_{name}.svg"
        t = np.array([o.x[0] for o, _ in items])
        order = np.argsort(t)
        if _plot(
            fig,
            f"table cells {key}",
            "t (s)",
            "CI",
            [
                ("aim", t[order], np.array([o.y[0] for o, _ in items])[order], "ko"),
                ("simulated", t[order], np.array([r.sim[0] for _, r in items])[order], "r+"),
            ],
        ):
            figures.append(fig)
    for key, items in by_pair.items():
        kind = key.rsplit("|", 1)[1]
        fig = out_dir / f"{kind}_{_slug(key.rsplit('|', 1)[0])}.svg"
        series = []
        for o, r in items:
            label = o.item_id.rsplit("/", 1)[-1]
            series.append((f"{label} ref", o.x, o.y, "k-"))
            series.append((f"{label} sim", o.x, r.sim, "r--"))
        xlabel = {"char": "log H", "ci": "t (s)", "mtf": "c/mm", "spectral": "nm"}[kind]
        if _plot(fig, key.rsplit("|", 1)[0], xlabel, "D" if kind == "char" else kind, series):
            figures.append(fig)
    return figures


def _render(
    material_id,
    ctx,
    record,
    reports,
    within,
    figures,
    library,
    version,
    held_out,
    after_unblinding,
    partial,
    out_dir,
    *,
    reciprocity=(),
    preview=None,
    diagnostics=(),
) -> str:
    commit, clean = _git_state()
    tree_sha, files = _data_hashes(Path(library.root))
    _write_csv_text(out_dir / "data_hashes.csv", files)
    L: list[str] = [f"# 验证报告：{material_id}", ""]
    if preview is not None:
        filename, digest, count = preview
        L += [
            f"**训练预览**：内存中应用 `{filename}` 的 {count} 个参数。未写回数据或标定记录。",
            f"参数值 SHA-256：`{digest}`（按参数名排序的 JSON）。",
            "",
        ]
    if after_unblinding:
        L += [
            "**解盲后**：本次评估在唯一一次留出评估之后进行，标题数字不再是预注册的预测误差（spec 8.4）。",
            "",
        ]
    if partial:
        L += [
            "**部分报告**：只评估了所选组合或条件的指标，状态只覆盖所选指标，不写入标定记录。",
            "",
        ]
    L += [
        "## 抬头",
        "",
        f"- 模型版本：{version}",
        f"- 代码提交：{commit or '未知'}（工作树{'干净' if clean else '有未提交改动'}）",
        f"- 数据文件哈希：{tree_sha}（逐文件见 `data_hashes.csv`，共 {len(files)} 个文件）",
        f"- 标定记录 run_id：{record.run_id if record else '无'}；frozen：{record.frozen if record else '否'}；held_out_evaluated：{record.held_out_evaluated if record else '否'}",
        f"- 离散化档位：profile `{ctx.profile}`，film_format `{ctx.film_format or '默认'}`",
        f"- 阈值集哈希：{thresholds_sha256()}（暂定阈值，所有者在训练报告后确认，spec 8.3）",
        "",
        "## 组合状态",
        "",
        "| 组合 | 层级 | 状态 | 失败指标 |",
        "|------|------|------|----------|",
    ]
    for p in reports:
        if p.tier == "predicted":
            L.append(f"| {p.name} | predicted | predicted | 无参考数据，只有预测 |")
        elif not p.evaluated:
            L.append(f"| {p.name} | held_out | 未评估 | 冻结前不读留出参考（spec 8.4） |")
        else:
            label = (
                "validated（训练拟合）"
                if p.status == "validated" and p.tier == "training"
                else ("validated（预测）" if p.status == "validated" else p.status)
            )
            if p.status == "not_scored":
                label = "未评分（没有一项指标算出结果）"
            if partial:
                label += "（部分）"
            L.append(f"| {p.name} | {p.tier} | {label} | {'; '.join(p.failed_metrics()) or '无'} |")
    L.append("")
    held = [p for p in reports if p.tier == "held_out" and p.evaluated]
    if held:
        L += [
            "## 主指标：留出预测误差",
            "",
            "| 组合 | 标题数字（模型） | 朴素基线 | 说明 |",
            "|------|------------------|----------|------|",
        ]
        for p in held:
            h = "NaN" if p.headline is None else _fmt(p.headline)
            b = "NaN" if p.baseline is None else _fmt(p.baseline)
            note = p.baseline_note
            if (
                p.headline is not None
                and p.baseline is not None
                and math.isfinite(p.headline)
                and math.isfinite(p.baseline)
                and p.headline >= p.baseline
            ):
                note = (note + " 机理化学没有显示出超过时间比换算的预测能力。").strip()
            L.append(f"| {p.name} | {h} | {b} | {note} |")
        L += [
            "",
            "标题数字：T-Max x XTOL 与 T-Max x HC-110 为全部评估 CI 观测的 RMS(CI_sim - CI_ref)；T-Max x T-MAX Dev 为四条曲线合并的密度 RMS。",
            "",
        ]
    L += ["## 指标", ""]
    for p in reports:
        if not p.rows:
            continue
        L += [
            f"### {p.name}（{p.tier}）",
            "",
            "| 指标 | 对象 | 值 | 阈值 | 判定 | 备注 |",
            "|------|------|----|------|------|------|",
        ]
        for r in p.rows:
            thr = "—" if r.threshold is None else _fmt(r.threshold)
            L.append(
                f"| {r.metric} | `{r.target.rsplit('/', 1)[-1]}` | {_fmt(r.value)} {r.unit} | {thr} | {_VERDICT[r.passed]} | {r.reason} |"
            )
        L.append("")
    if within:
        L += [
            "## 训练组合内部的检查",
            "",
            "不计入任何状态（spec 7.6）。",
            "",
            "| 项 | 类型 | 误差 | 标出 |",
            "|----|------|------|------|",
        ]
        L += [f"| `{i}` | {k} | {_fmt(v)} | {n} |" for i, k, v, n in within]
        L.append("")
    if reciprocity:
        L += [
            "## 倒易律与 Kodak 表",
            "",
            (
                "Kodak 把曝光修正与显影修正作为一个处方给出，所以模拟档数在该行的显影修正下求"
                "（参考 1/100 s 用原显影时间，spec 6.8）；训练行按此计分，内部检查行按此标出。"
                "“标准显影”列是不改显影时间时的档数，只供参考，不计分。档数为净密度 0.10 与 "
                "0.80 两个判据的平均。"
            ),
            "",
            "| 曝光时间 (s) | 项 | 用途 | Kodak 档数 | 显影修正 | 模拟（配对显影） | 模拟（标准显影，参考） |",
            "|--------------|----|------|------------|----------|------------------|------------------------|",
        ]
        for t, item, kodak, pct, sim, standard, training in reciprocity:
            use = "训练" if training else "内部检查"
            change = f"{pct:+g} %" if pct != 0.0 else "无"
            info = _fmt(standard, 3) if pct != 0.0 else "—"
            L.append(
                f"| {t:g} | `{item.rsplit('/', 1)[-1]}` | {use} | {_fmt(kodak, 3)} | {change} | "
                f"{_fmt(sim, 3)} | {info} |"
            )
        L += ["", "数值见 `csv/reciprocity.csv`。", ""]
    if diagnostics:
        L += ["## MTF 与颗粒度", "", *diagnostics, ""]
    if preview is None:
        L += _parameter_section(record)
    L += ["## 图与数据", ""]
    L += [f"- ![{f.stem}]({f.name})" for f in figures] or [
        "- 没有生成图（未安装 `report` 依赖组：`uv sync --group report`，或没有可画的曲线）。"
    ]
    L += [
        "",
        "每条曲线的数值见 `csv/` 目录。",
        "",
        "## 已知的不物理之处",
        "",
        "见规格 §9（D1 黑白链路模型），本报告不重复。",
        "",
    ]
    return "\n".join(L)


def _write_csv_text(path: Path, files: Sequence[tuple[str, str]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["path", "sha256"])
        w.writerows(files)
