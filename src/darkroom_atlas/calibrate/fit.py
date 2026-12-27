"""Staged calibration fit (spec D1 7.3, 7.4, 7.5, 7.8).

:func:`run_stage` fits one stage of spec D1 7.3 with ``scipy.optimize.least_squares`` (TRF,
``x_scale="jac"``, the objective's own sparse Jacobian) and returns its
:class:`~darkroom_atlas.data.models.StageRecord`; :func:`fit_stage` returns the same fit with
its values and Jacobian. Multi-start (7.4): ``starts`` scrambled Sobol points (seed ``seed``)
in the prior box, each explored for ``explore_iterations`` evaluations with ``soft_l1``
(``f_scale = 1``); the best ``keep`` continue for ``refine_iterations`` with the linear loss,
so chi2 keeps its meaning. With ``starts = 1`` the fit starts from the library's current
values. Starts are sampled in each parameter's own unit inside a finite box (kept a fraction
1e-6 off bounds where the transform diverges), or uniformly in ``prior_mu +- k tau`` where a
bound is infinite (``k`` = :data:`START_PRIOR_HALF_WIDTH`), then transformed. A spread of the
refined chi2 above 3.84 is only flagged (``global_search_needed``): differential evolution is
outside the budget (7.4) and is never started here.

:func:`calibrate` runs A, B and C alternated (``bc_rounds``), C per film, D, then E (block
coordinates: C per film and D in turn until every change is below 0.1 sigma and the chi2
change below 1e-3, at most ``max_rounds``), then F (7.5): per block the data-only weighted
SVD, covariance ``s2 (J^T W J)^-1`` with ``s2 = chi2 / (N_eff - p)`` (7.8), prior dominance
and profile likelihoods for the weakest parameters; loose, practically flat or prior-dominated
parameters are fixed at their stage E values and E is re-run without them. ``StageRecord.chi2``
is the data chi2 (no prior or penalty rows), the one s2 uses.

Keyword options (``starts``, ``explore_iterations``, ``refine_iterations``, ``max_rounds``,
``stages``, ``films``, ``workers``, ``profile_limits``) cut the run down for a laptop.

``workers > 1`` opens one worker pool for the whole call
(:func:`~darkroom_atlas.calibrate.objective.worker_pool`): every stage, block and profile
uses the same processes, and the pool is closed when the call returns or raises. The results
equal those of ``workers = 1`` bit for bit.

A warm start (``calibrate(..., start=...)``, :func:`start_library`) lays given values over the
training library as the point every fit starts from; no multi-start is then run. The priors
stay centred on the data-file values (:func:`parameter_specs` reads them from the root files).

``progress`` receives one line per stage, per optimiser iteration (the stage, the start, the
iteration, chi2 with and without the prior rows, the simulations so far) and per finished
optimiser run, each with the seconds since the call began.
"""

import hashlib
import json
import math
import os
import subprocess
import time
from collections.abc import Callable, Collection, Mapping, Sequence
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import qmc

from darkroom_atlas.calibrate.identifiability import (
    ProfileResult,
    loose_parameters,
    prior_dominated,
    profile_likelihood,
    weighted_svd,
)
from darkroom_atlas.calibrate.objective import (
    Objective,
    Simulator,
    stage_observations,
    training_root,
    worker_pool,
)
from darkroom_atlas.calibrate.parameters import (
    CALIBRATION_FILMS,
    CALIBRATION_PREFIX,
    LibraryOverlay,
    ParameterError,
    ParameterSpec,
    current_values,
    from_theta,
    parameter_specs,
    parameter_value,
    theta_bounds,
    to_theta,
)
from darkroom_atlas.data.library import Library
from darkroom_atlas.data.models import CalibrationRecord, ParameterResult, StageRecord
from darkroom_atlas.emulsion.classes import GRAIN_RULE
from darkroom_atlas.manifest import FileRef
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.validate.reference import PH_PREFIX, Observation, training_observations
from darkroom_atlas.validate.splits import TrainingLibrary, registry_sha256

__all__ = [
    "MODEL_VERSION",
    "START_PRIOR_HALF_WIDTH",
    "StageFit",
    "calibrate",
    "fit_stage",
    "load_start_values",
    "run_stage",
    "sample_starts",
    "start_library",
]

MODEL_VERSION = f"D1e-{GRAIN_RULE}"
"""Model version written into the calibration and fit records (spec D1 5.1)."""
START_PRIOR_HALF_WIDTH = 2.0
"""Half-width in prior taus of the start box of a parameter without finite bounds (a choice;
spec D1 7.4 only names the prior box)."""
EXPLORE_ITERATIONS = 10  # spec D1 7.4: 10 soft_l1 iterations per start
REFINE_ITERATIONS = 20  # spec D1 7.4: at most 20 more for the best two
KEEP = 2  # spec D1 7.4: the best two starts continue
GLOBAL_CHI2_SPREAD = 3.84  # spec D1 7.4: start chi2 spread that calls for a global search
E_MAX_ROUNDS = 5  # spec D1 7.3 stage E
E_PARAMETER_TOLERANCE = 0.1  # spec D1 7.3: changes below 0.1 sigma
E_CHI2_TOLERANCE = 1e-3  # spec D1 7.3: relative chi2 change below 1e-3
BC_ROUNDS = 2  # spec D1 7.3 stage B: B and C alternate twice
PROFILE_LIMITS = (4, 6)  # spec D1 7.5: at most 4 chemistry and 6 per film block
COVERAGE_95 = 1.959963984540054  # two-sided 95 % normal quantile (spec D1 7.8 intervals)
_INTERIOR = 1e-6  # fraction of the box kept off a bound where the transform diverges
_NULL_SINGULAR_RATIO = 1e-12  # numerical choice: s_k / s_max at or below this is a null direction
_NULL_COMPONENT = 1e-6  # numerical choice: |V_jk| above this ties parameter j to that direction
_AMINE = "chemistry/kinetics:activity.delta_eps.amine"

_RECORD_NAMES = {
    "A": "A_activity",
    "B": "B_spectral",
    "C": "C_film",
    "D": "D_chemistry",
    "E": "E_polish",
}
_ALIASES = {v: k for k, v in _RECORD_NAMES.items()}


def _key(stage: str) -> str:
    key = _ALIASES.get(stage, stage)
    if key not in _RECORD_NAMES:
        raise ValueError(f"unknown stage {stage!r}; expected one of A-E or {list(_ALIASES)}")
    return key


def _positive_int(name: str, value: Any) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < 1:
        raise ValueError(f"{name} must be an integer >= 1, got {value!r}")
    return value


class _Progress:
    """Progress lines with the seconds since the outermost call began."""

    def __init__(self, emit: Callable[[str], None] | None) -> None:
        self._emit = emit
        self._started = time.monotonic()

    @classmethod
    def of(cls, progress: "Callable[[str], None] | _Progress | None") -> "_Progress":
        return progress if isinstance(progress, cls) else cls(progress)

    def __bool__(self) -> bool:
        return self._emit is not None

    def __call__(self, message: str) -> None:
        if self._emit is not None:
            self._emit(f"[{time.monotonic() - self._started:8.1f} s] {message}")


# --------------------------------------------------------------------------------------
# Warm start
# --------------------------------------------------------------------------------------


def load_start_values(path: str | Path) -> dict[str, float]:
    """The ``values`` object (parameter name to value) of a start-values JSON file.

    The file is a JSON object with a ``values`` object, as
    ``docs/research/d1/d1-start-values.json``; other keys (a note) are ignored. The names
    and values are checked by :func:`start_library`.
    """
    path = Path(path)
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except OSError as exc:
        raise ValueError(f"start values {path}: {exc.strerror or exc}") from None
    except ValueError as exc:
        raise ValueError(f"start values {path}: not valid JSON ({exc})") from None
    values = payload.get("values") if isinstance(payload, dict) else None
    if isinstance(values, dict):
        return values
    raise ValueError(
        f"start values {path}: expected a JSON object with a 'values' object that maps "
        "parameter names to values"
    )


def write_start_values(path: str | Path, values: Mapping[str, float], *, note: str = "") -> None:
    """Write ``values`` as a start-values JSON file that :func:`load_start_values` reads.

    The file is replaced in one step (a temporary file beside it, then a rename), so a reader
    never sees half a file.
    """
    path = Path(path)
    payload = {"note": note, "values": {name: float(values[name]) for name in sorted(values)}}
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(payload, indent=1) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def checkpoint_values(
    library: Library, *, films: Sequence[str] = CALIBRATION_FILMS
) -> dict[str, float]:
    """The current value of every parameter of stages A to D, read through ``library``.

    This is the form of a warm start (:func:`start_library`): fitted values where a stage has
    run, the start or file values elsewhere.
    """
    out: dict[str, float] = {}
    for stage in ("A", "B", "C", "D"):
        out.update(current_values(library, parameter_specs(library, stage, films=films)))
    return out


def start_library(
    library: Library, start: Mapping[str, float], *, films: Sequence[str] = CALIBRATION_FILMS
) -> LibraryOverlay:
    """``library`` with the start values ``start`` laid over it (a warm start).

    ``start`` maps registered calibration parameters (a name that :func:`parameter_specs`
    lists for stage A, B, C or D of the calibration films and ``films``) to values in their
    own units. :class:`ParameterError` names every key that is not registered (a derived
    quantity such as the ``mean_diameter`` of a tabular film is not: give its
    ``aspect_ratio``) and every value that is not a finite number inside the parameter's
    box. The priors are not moved: :func:`parameter_specs` reads them from the root files.
    """
    training_root(library)
    if not isinstance(start, Mapping):
        raise ParameterError(f"start must map parameter names to values, got {start!r}")
    known: dict[str, ParameterSpec] = {}
    for stage in ("A", "B", "C", "D"):
        for spec in parameter_specs(library, stage, films=_all_films(films)):
            known[spec.name] = spec
    unknown = sorted(str(n) for n in start if n not in known)
    if unknown:
        raise ParameterError(
            f"start values for names that are not calibration parameters (spec D1 7.1): {unknown}"
        )
    bad = []
    for name, value in start.items():
        spec = known[name]
        ok = not isinstance(value, bool) and isinstance(value, (int, float))
        if not (ok and math.isfinite(value) and spec.lower <= value <= spec.upper):
            bad.append(f"{name} = {value!r} (box [{spec.lower}, {spec.upper}])")
    if bad:
        raise ParameterError(f"start values outside their bounds or not finite: {sorted(bad)}")
    return LibraryOverlay(library, {name: float(value) for name, value in start.items()})


def _all_films(films: Sequence[str]) -> tuple[str, ...]:
    return tuple(dict.fromkeys([*CALIBRATION_FILMS, *films]))


def _check_start_point(library: Library, stages: Sequence[str], films: Sequence[str]) -> None:
    """Raise now if a stage of ``stages`` cannot start from ``library`` (a value where the
    transform diverges, or a derived aspect ratio outside its box)."""
    for _, stage, specs, _ in _blocks(library, stages, films):
        try:
            to_theta(specs, current_values(library, specs))
        except ParameterError as exc:
            raise ParameterError(
                f"stage {stage} cannot start from the start values: {exc}"
            ) from None


# --------------------------------------------------------------------------------------
# Starts
# --------------------------------------------------------------------------------------


def sample_starts(specs: Sequence[ParameterSpec], n: int, seed: int = 0) -> np.ndarray:
    """``n`` start vectors (transform space), Sobol in the prior box (spec D1 7.4)."""
    _positive_int("n", n)
    u = qmc.Sobol(d=len(specs), scramble=True, seed=seed).random(n)
    u = np.clip(u, _INTERIOR, 1.0 - _INTERIOR)
    starts = np.empty((n, len(specs)))
    for j, s in enumerate(specs):
        lo, hi = s.lower, s.upper
        if not (math.isfinite(lo) and math.isfinite(hi)):
            if s.transform != "linear" or not math.isfinite(s.prior_tau):
                raise ValueError(f"{s.name}: no finite box to sample starts in")
            half = START_PRIOR_HALF_WIDTH * s.prior_tau
            lo, hi = max(lo, s.prior_mu - half), min(hi, s.prior_mu + half)
        values = lo + u[:, j] * (hi - lo)
        starts[:, j] = [to_theta([s], {s.name: float(v)})[0] for v in values]
    return starts


# --------------------------------------------------------------------------------------
# One stage
# --------------------------------------------------------------------------------------


ObservationKey = tuple[str, str, str]
"""``(kind, item_id, repr(condition))`` of one observation."""


def _observation_chi2(
    objective: Objective, detail: Any
) -> dict[ObservationKey, tuple[float, float, int]]:
    """``(chi2, N_eff, rows)`` per observation of one evaluation (data rows only)."""
    data = detail.row_kind == "data"
    index = detail.row_observation[data]
    r = detail.values[data]
    out = {}
    for k, o in enumerate(objective.observations):
        rk = r[index == k]
        out[(o.kind, o.item_id, repr(o.condition))] = (
            float(rk @ rk),
            float(o.n_effective),
            int(rk.size),
        )
    return out


def _union_chi2(
    parts: Sequence[dict[ObservationKey, tuple[float, float, int]]],
) -> tuple[float, float, int]:
    """``(chi2, N_eff, rows)`` with each observation counted once; a later part wins (it was
    evaluated with the newer values of a block-coordinate round)."""
    merged: dict[ObservationKey, tuple[float, float, int]] = {}
    for part in parts:
        merged.update(part)
    chi2 = sum(v[0] for v in merged.values())
    n_eff = sum(v[1] for v in merged.values())
    rows = sum(v[2] for v in merged.values())
    return float(chi2), float(n_eff), int(rows)


@dataclass(frozen=True, eq=False)
class StageFit:
    """A fitted stage: its record, values, data Jacobian and covariance (spec D1 7.8)."""

    record: StageRecord
    specs: tuple[ParameterSpec, ...]
    theta: np.ndarray
    values: dict[str, float]
    library: Library
    jacobian: np.ndarray  # weighted data rows (include_prior=False), transform space
    active_mask: np.ndarray
    chi2: float
    n_effective: float
    observation_chi2: dict[ObservationKey, tuple[float, float, int]] = field(default_factory=dict)

    @property
    def s2(self) -> float:
        """``chi2 / (N_eff - p)``; 1 when N_eff <= p (spec D1 7.8)."""
        dof = self.n_effective - len(self.specs)
        return self.chi2 / dof if dof > 0.0 and self.chi2 > 0.0 else 1.0

    def sigma(self) -> np.ndarray:
        """One standard deviation per parameter in transform space (inf when unconstrained)."""
        return _sigma(self.jacobian, self.s2)


def _data_sigma(s: np.ndarray, v: np.ndarray) -> np.ndarray:
    """``sqrt(diag((J^T J)^-1))`` from the SVD of the weighted Jacobian ``J`` (spec D1 7.8).

    ``sigma_j^2 = sum_k V_jk^2 / s_k^2``. A parameter with a component on a numerically null
    direction gets ``inf`` (a pseudo-inverse would drop that direction and report a finite,
    too small sigma for a parameter that moves freely along it at constant chi2).
    """
    top = float(np.max(s)) if s.size else 0.0
    null = s <= _NULL_SINGULAR_RATIO * top if top > 0.0 else np.ones(s.size, dtype=bool)
    inv = np.where(null, 0.0, 1.0 / np.where(null, 1.0, s) ** 2)
    out = np.sqrt(np.sum(v * v * inv[None, :], axis=1))
    tied = np.any(np.abs(v[:, null]) > _NULL_COMPONENT, axis=1)
    out[tied] = math.inf
    return out


def _sigma(jac: np.ndarray, s2: float) -> np.ndarray:
    p = jac.shape[1]
    if jac.shape[0] == 0:
        return np.full(p, math.inf)
    s, v = weighted_svd(jac, np.ones(jac.shape[0]))
    loose = loose_parameters(s, v)
    out = math.sqrt(s2) * _data_sigma(s, v)
    out[loose] = math.inf
    return out


def _file_ref(path: Path, root: Path) -> FileRef:
    return FileRef(
        path=path.relative_to(root).as_posix(), sha256=hashlib.sha256(path.read_bytes()).hexdigest()
    )


def _data_files(observations: Sequence[Observation], library: Library) -> list[FileRef]:
    root = library.root
    paths: set[Path] = set()
    for o in observations:
        if o.item_id.startswith(PH_PREFIX):
            bath = o.item_id[len(PH_PREFIX) :].partition("#")[0]
            paths.add(library.path_of("bath", bath))
            continue
        for item in o.item_id.split(" + "):
            paths.add(root / "reference" / item.partition("#")[0])
    return [_file_ref(p, root) for p in sorted(paths) if p.is_file()]


def _table_rows(observations: Sequence[Observation]) -> list[str]:
    rows = {
        item
        for o in observations
        if not o.item_id.startswith(PH_PREFIX)
        for item in o.item_id.split(" + ")
        if "#" in item
    }
    return sorted(rows)


def _has_free(stage: str, library: Library, films: Sequence[str], exclude: Sequence[str]) -> bool:
    """Whether the stage has a parameter that ``exclude`` does not fix."""
    drop = set(exclude)
    return any(s.name not in drop for s in parameter_specs(library, stage, films=films))


def _specs_for(
    stage: str,
    library: Library,
    films: Sequence[str],
    parameters: Sequence[str] | None,
    exclude: Sequence[str],
) -> list[ParameterSpec]:
    specs = parameter_specs(library, stage, films=films)
    # D1 7.5: jointly fitting amine activity and the two amine-bath nuisances has
    # a null direction. Keep the full registry for old starts and explicit subfits.
    if stage == "A" and parameters is None:
        specs = [s for s in specs if s.name != _AMINE]
    if parameters is not None:
        wanted = set(parameters)
        unknown = wanted - {s.name for s in specs}
        if unknown:
            raise ValueError(f"parameters not in stage {stage}: {sorted(unknown)}")
        specs = [s for s in specs if s.name in wanted]
    drop = set(exclude)
    specs = [s for s in specs if s.name not in drop]
    if not specs:
        raise ValueError(f"stage {stage}: no parameter left to fit")
    return specs


def _least_squares(
    objective: Objective,
    x0: np.ndarray,
    loss: str,
    nfev: int,
    say: _Progress | None = None,
    label: str = "",
):
    iteration = 0

    def jacobian(theta: np.ndarray) -> np.ndarray:
        nonlocal iteration
        if say:
            detail = objective.evaluate(theta)  # the point the optimiser has just evaluated
            say(
                f"{label} iteration {iteration}: chi2 {float(detail.values @ detail.values):.6g} "
                f"(data {detail.chi2_data:.6g}, {detail.n_penalised} penalised), "
                f"{objective.n_evaluations} evaluations and {objective.n_jacobians} Jacobians "
                "simulated"
            )
        iteration += 1
        return objective.jacobian(theta)

    return least_squares(
        objective,
        x0,
        jac=jacobian,
        bounds=(objective.lower, objective.upper),
        method="trf",
        x_scale="jac",
        loss=loss,
        f_scale=1.0,
        max_nfev=nfev,
    )


def _chi2(objective: Objective, theta: np.ndarray) -> float:
    r = objective(theta)
    return float(np.sum(r * r))


def fit_stage(
    stage: str,
    library: Library,
    ctx: RunContext,
    *,
    starts: int = 8,
    seed: int = 0,
    films: Sequence[str] = CALIBRATION_FILMS,
    observations: Sequence[Observation] | None = None,
    simulator: Simulator | None = None,
    parameters: Sequence[str] | None = None,
    exclude: Sequence[str] = (),
    explore_iterations: int = EXPLORE_ITERATIONS,
    refine_iterations: int = REFINE_ITERATIONS,
    keep: int = KEEP,
    workers: int = 1,
    progress: Callable[[str], None] | None = None,
    start_given: Collection[str] = (),
) -> StageFit:
    """Fit stage A, B, C or D (spec D1 7.3, 7.4); see the module docstring.

    ``library`` holds the values of every other block (an overlay chain on a
    :class:`TrainingLibrary`). Stage A fixes amine activity at zero (D1 7.5), including
    for an older warm start. An explicit ``parameters`` list instead fits that subset at
    the library's current values. ``exclude`` removes parameters of the stage.
    ``observations`` default to the training observations; the stage's subset of
    spec D1 7.3 is taken from them. ``workers > 1`` uses one worker pool for the whole fit
    (the enclosing one, if a pool is open). ``progress`` receives the progress lines.

    ``start_given`` names parameters whose current value in ``library`` is a supplied start
    value rather than a file value or an earlier fit (a warm start; it needs ``starts = 1``).
    Those of this stage are recorded: ``start_sampler`` is ``"given"`` and ``start_given``
    holds their values. The other names are ignored: they belong to other stages, where
    they are fixed known values for this fit.
    """
    with worker_pool(workers):
        return _fit_stage(
            stage,
            library,
            ctx,
            starts=starts,
            seed=seed,
            films=films,
            observations=observations,
            simulator=simulator,
            parameters=parameters,
            exclude=exclude,
            explore_iterations=explore_iterations,
            refine_iterations=refine_iterations,
            keep=keep,
            workers=workers,
            progress=progress,
            start_given=start_given,
        )


def _fit_stage(
    stage: str,
    library: Library,
    ctx: RunContext,
    *,
    starts: int,
    seed: int,
    films: Sequence[str],
    observations: Sequence[Observation] | None,
    simulator: Simulator | None,
    parameters: Sequence[str] | None,
    exclude: Sequence[str],
    explore_iterations: int,
    refine_iterations: int,
    keep: int,
    workers: int,
    progress: Callable[[str], None] | None,
    start_given: Collection[str],
) -> StageFit:
    key = _key(stage)
    if key == "E":
        raise ValueError("stage E is the block-coordinate iteration: use run_stage or calibrate")
    starts = _positive_int("starts", starts)
    explore = _positive_int("explore_iterations", explore_iterations)
    refine = _positive_int("refine_iterations", refine_iterations)
    keep = _positive_int("keep", keep)
    root = training_root(library)
    if observations is None:
        observations = training_observations(root)
    films = tuple(films)
    obs = stage_observations(observations, key, films=films)
    if not obs:
        raise ValueError(f"stage {key}: no training observation for films {films}")
    specs = _specs_for(key, library, films, parameters, exclude)
    fixed = {_AMINE: 0.0} if key == "A" and parameters is None else {}
    if fixed:
        library = LibraryOverlay(library, fixed)
    given_names = {s.name for s in specs} & set(start_given)
    if given_names and starts != 1:
        raise ValueError("start_given needs starts = 1: a multi-start does not use the values")
    say = _Progress.of(progress)
    name = f"stage {key}" + (f" {', '.join(films)}" if key in ("B", "C") else "")
    objective = Objective(specs, obs, library, ctx, simulator=simulator, workers=workers)
    if starts == 1:
        start_values = current_values(library, specs)
        x_starts = to_theta(specs, start_values)[None, :]
    else:
        start_values = {}
        x_starts = sample_starts(specs, starts, seed)
    say(
        f"{name}: {len(specs)} parameters, {len(obs)} observations, {starts} start(s), "
        f"{workers} worker(s)"
    )
    explored = []
    for k, x0 in enumerate(x_starts):
        label = f"{name} explore {k + 1}/{len(x_starts)}"
        res = _least_squares(objective, x0, "soft_l1", explore, say, label)
        explored.append((_chi2(objective, res.x), res.x))
        say(f"{label} done: chi2 {explored[-1][0]:.6g}, {res.nfev} evaluations")
    explored.sort(key=lambda item: item[0])
    refined = []
    for k, (_, x) in enumerate(explored[:keep]):
        label = f"{name} refine {k + 1}/{min(keep, len(explored))}"
        res = _least_squares(objective, x, "linear", refine, say, label)
        refined.append((_chi2(objective, res.x), res))
        say(f"{label} done: chi2 {refined[-1][0]:.6g}, status {res.status}")
    refined.sort(key=lambda item: item[0])
    best = refined[0][1]
    detail = objective.evaluate(best.x)
    chi2_spread = refined[-1][0] - refined[0][0]
    # The twin shares the simulations: the Jacobian at the solution is already there.
    jac = objective.data_only().jacobian(best.x)
    values = from_theta(specs, best.x)
    optimizer = {
        "method": "trf",
        "x_scale": "jac",
        "diff_step": 1e-3,
        "explore_loss": "soft_l1",
        "f_scale": 1.0,
        "final_loss": "linear",
        "starts": starts,
        "start_sampler": "sobol" if starts > 1 else "given" if given_names else "current",
        "seed": seed,
        "explore_iterations": explore,
        "refine_iterations": refine,
        "keep": keep,
        "films": list(films) if key in ("B", "C") else [],
        "explored_chi2": [float(c) for c, _ in explored],
        "refined_chi2": [float(c) for c, _ in refined],
        "global_search_needed": bool(chi2_spread > GLOBAL_CHI2_SPREAD),
        "status": int(best.status),
        "nfev": int(best.nfev),
    }
    if given_names:
        optimizer["start_given"] = {n: float(start_values[n]) for n in sorted(given_names)}
    if fixed:
        optimizer["fixed"] = fixed
    record = StageRecord(
        name=_RECORD_NAMES[key],
        parameters=[s.name for s in specs],
        data_files=_data_files(obs, root),
        table_rows=_table_rows(obs),
        optimizer=optimizer,
        chi2=detail.chi2_data,
        n_observations=int(np.sum(detail.row_kind == "data")),
        n_effective=objective.n_effective,
        n_parameters=len(specs),
        n_penalised=detail.n_penalised,
        converged=bool(best.status > 0),
    )
    return StageFit(
        record=record,
        specs=tuple(specs),
        theta=np.array(best.x),
        values=values,
        library=LibraryOverlay(library, values),
        jacobian=jac,
        active_mask=np.array(best.active_mask),
        chi2=detail.chi2_data,
        n_effective=objective.n_effective,
        observation_chi2=_observation_chi2(objective, detail),
    )


# --------------------------------------------------------------------------------------
# Stage E: block coordinates
# --------------------------------------------------------------------------------------


@dataclass(frozen=True, eq=False)
class _Polish:
    record: StageRecord
    library: Library
    fits: dict[str, StageFit]
    first_round: dict[str, float]
    rounds: int


def _polish(
    library: Library,
    ctx: RunContext,
    *,
    films: Sequence[str],
    observations: Sequence[Observation],
    simulator: Simulator | None,
    exclude: Sequence[str],
    max_rounds: int,
    options: dict[str, Any],
    given: Collection[str] = (),
) -> _Polish:
    with worker_pool(options.get("workers", 1)):
        return _polish_rounds(
            library,
            ctx,
            films=films,
            observations=observations,
            simulator=simulator,
            exclude=exclude,
            max_rounds=max_rounds,
            options=options,
            given=given,
        )


def _polish_rounds(
    library: Library,
    ctx: RunContext,
    *,
    films: Sequence[str],
    observations: Sequence[Observation],
    simulator: Simulator | None,
    exclude: Sequence[str],
    max_rounds: int,
    options: dict[str, Any],
    given: Collection[str],
) -> _Polish:
    lib = library
    pending = set(given)  # start values that no fit has replaced yet
    say = _Progress.of(options.get("progress"))
    options = {**options, "progress": say}
    previous: dict[str, StageFit] = {}
    first: dict[str, float] = {}
    converged = False
    rounds = 0
    chi2_old = math.nan
    for rounds in range(1, max_rounds + 1):
        say(f"stage E round {rounds}/{max_rounds}")
        fits: dict[str, StageFit] = {}
        # A block whose parameters are all fixed (stage F) has nothing to fit and is left out.
        for film in films:
            if not _has_free("C", lib, [film], exclude):
                continue
            fits[f"F:{film}"] = fit_stage(
                "C",
                lib,
                ctx,
                starts=1,
                films=[film],
                observations=observations,
                simulator=simulator,
                exclude=exclude,
                start_given=tuple(pending),
                **options,
            )
            lib = fits[f"F:{film}"].library
            pending -= set(fits[f"F:{film}"].record.parameters)
        if _has_free("D", lib, CALIBRATION_FILMS, exclude):
            fits["C"] = fit_stage(
                "D",
                lib,
                ctx,
                starts=1,
                observations=observations,
                simulator=simulator,
                exclude=exclude,
                start_given=tuple(pending),
                **options,
            )
            lib = fits["C"].library
            pending -= set(fits["C"].record.parameters)
        if not fits:
            raise ValueError("stage E: every parameter is fixed, nothing is left to fit")
        if rounds == 1:
            first = {n: v for f in fits.values() for n, v in f.values.items()}
        # Each observation counted once: the D-76 curves are in both film and chemistry blocks.
        chi2 = _union_chi2([f.observation_chi2 for f in fits.values()])[0]
        small = True
        if previous:
            for key, fit in fits.items():
                old = previous[key]
                sigma = fit.sigma()
                change = np.abs(fit.theta - old.theta)
                ok = ~np.isfinite(sigma) | (change < E_PARAMETER_TOLERANCE * sigma)
                small = small and bool(np.all(ok))
            rel = abs(chi2 - chi2_old) / chi2 if chi2 > 0.0 else 0.0
            converged = small and rel < E_CHI2_TOLERANCE
        previous, chi2_old = fits, chi2
        if converged:
            break
    all_fits = list(previous.values())
    chi2_total, n_eff_total, n_rows = _union_chi2([f.observation_chi2 for f in all_fits])
    files = {(r.path, r.sha256) for f in all_fits for r in f.record.data_files}
    record = StageRecord(
        name="E_polish",
        parameters=[n for f in all_fits for n in f.record.parameters],
        data_files=[FileRef(path=p, sha256=h) for p, h in sorted(files)],
        table_rows=sorted({r for f in all_fits for r in f.record.table_rows}),
        optimizer={
            "method": "block_coordinate",
            "blocks": list(previous),
            "rounds": rounds,
            "max_rounds": max_rounds,
            "parameter_tolerance_sigma": E_PARAMETER_TOLERANCE,
            "chi2_tolerance": E_CHI2_TOLERANCE,
            "block_chi2": {k: float(f.chi2) for k, f in previous.items()},
            "block_n_effective": {k: float(f.n_effective) for k, f in previous.items()},
        },
        chi2=chi2_total,
        n_observations=n_rows,
        n_effective=n_eff_total,
        n_parameters=sum(f.record.n_parameters for f in all_fits),
        n_penalised=sum(f.record.n_penalised for f in all_fits),
        converged=converged,
    )
    return _Polish(record, lib, previous, first, rounds)


def run_stage(
    stage: str,
    library: TrainingLibrary,
    ctx: RunContext,
    *,
    starts: int = 8,
    seed: int = 0,
    **options: Any,
) -> StageRecord:
    """Fit one stage of spec D1 7.3 and return its record.

    ``options`` are the keyword options of :func:`fit_stage` (``films``, ``observations``,
    ``simulator``, ``parameters``, ``exclude``, ``explore_iterations``,
    ``refine_iterations``, ``keep``, ``workers``, ``progress``, ``start_given``); stage E
    also takes ``max_rounds``. For a warm start pass :func:`start_library` as ``library``,
    ``starts=1`` and the names as ``start_given``.
    """
    if _key(stage) == "E":
        max_rounds = _positive_int("max_rounds", options.pop("max_rounds", E_MAX_ROUNDS))
        films = tuple(options.pop("films", CALIBRATION_FILMS))
        observations = options.pop("observations", None)
        if observations is None:
            observations = training_observations(training_root(library))
        simulator = options.pop("simulator", None)
        exclude = tuple(options.pop("exclude", ()))
        given = tuple(options.pop("start_given", ()))
        return _polish(
            library,
            ctx,
            films=films,
            observations=observations,
            simulator=simulator,
            exclude=exclude,
            max_rounds=max_rounds,
            options=options,
            given=given,
        ).record
    return fit_stage(stage, library, ctx, starts=starts, seed=seed, **options).record


# --------------------------------------------------------------------------------------
# Stage F and the whole calibration
# --------------------------------------------------------------------------------------


@dataclass
class _BlockResult:
    key: str
    specs: list[ParameterSpec]
    theta: np.ndarray
    singular_values: np.ndarray
    loose: np.ndarray
    sigma: np.ndarray
    sigma_data: np.ndarray
    s2: float
    chi2: float
    n_effective: float
    n_observations: int
    n_penalised: int
    weakest: np.ndarray  # |component| of each parameter on the weakest direction
    observation_chi2: dict[ObservationKey, tuple[float, float, int]] = field(default_factory=dict)


def _film_of(spec: ParameterSpec) -> str:
    if spec.name.startswith(CALIBRATION_PREFIX):
        return spec.name[len(CALIBRATION_PREFIX) :].rpartition("/")[0]
    return "/".join(spec.name.partition(":")[0].split("/")[1:])


def _blocks(
    library: Library, stages: Sequence[str], films: Sequence[str]
) -> list[tuple[str, str, list[ParameterSpec], tuple[str, ...]]]:
    """``(block key, stage, specs, films)`` of every fitted block."""
    out = []
    if "A" in stages:
        out.append(("A", "A", _specs_for("A", library, films, None, ()), ()))
    for film in films:
        if "B" in stages:
            out.append((f"B:{film}", "B", parameter_specs(library, "B", films=[film]), (film,)))
        if "C" in stages or "E" in stages:
            out.append((f"F:{film}", "C", parameter_specs(library, "C", films=[film]), (film,)))
    if "D" in stages or "E" in stages:
        out.append(("C", "D", parameter_specs(library, "D"), ()))
    return out


def _analyse(
    key: str,
    stage: str,
    specs: list[ParameterSpec],
    films: tuple[str, ...],
    library: Library,
    ctx: RunContext,
    observations: Sequence[Observation],
    simulator: Simulator | None,
    workers: int,
) -> _BlockResult:
    obs = stage_observations(observations, stage, films=films or CALIBRATION_FILMS)
    objective = Objective(
        specs, obs, library, ctx, include_prior=False, simulator=simulator, workers=workers
    )
    theta = to_theta(specs, current_values(library, specs))
    detail = objective.evaluate(theta)
    jac = objective.jacobian(theta)
    s, v = weighted_svd(jac, np.ones(jac.shape[0]))  # rows are already sqrt(w)/sigma weighted
    loose = loose_parameters(s, v)
    dof = objective.n_effective - len(specs)
    chi2 = detail.chi2_data
    s2 = chi2 / dof if dof > 0.0 and chi2 > 0.0 else 1.0
    sigma_data = _data_sigma(s, v)
    # No finite data sigma means the data do not determine the parameter, whatever basis the
    # decomposition chose inside a null space: loose as well.
    loose = loose | ~np.isfinite(sigma_data)
    sigma_data[loose] = math.inf
    return _BlockResult(
        key=key,
        specs=specs,
        theta=theta,
        singular_values=s,
        loose=loose,
        sigma=np.sqrt(s2) * sigma_data,
        sigma_data=sigma_data,
        s2=s2,
        chi2=chi2,
        n_effective=objective.n_effective,
        n_observations=int(np.sum(detail.row_kind == "data")),
        n_penalised=detail.n_penalised,
        weakest=np.abs(v[:, int(np.argmin(s))]),
        observation_chi2=_observation_chi2(objective, detail),
    )


def _box_sigma(spec: ParameterSpec) -> float:
    lo, hi = (float(b[0]) for b in theta_bounds([spec]))
    return (hi - lo) / math.sqrt(12.0) if math.isfinite(hi - lo) else 0.0


def _interval(spec: ParameterSpec, theta: float, sigma: float) -> tuple[float, float] | None:
    if not math.isfinite(sigma):
        return None
    lo_t, hi_t = (float(b[0]) for b in theta_bounds([spec]))
    a = min(max(theta - COVERAGE_95 * sigma, lo_t), hi_t)
    b = min(max(theta + COVERAGE_95 * sigma, lo_t), hi_t)
    if not (math.isfinite(a) and math.isfinite(b)):
        return None
    va = from_theta([spec], np.array([a]))[spec.name]
    vb = from_theta([spec], np.array([b]))[spec.name]
    return (min(va, vb), max(va, vb))


def _at_bound(spec: ParameterSpec, value: float) -> bool:
    tol = 1e-9
    return any(
        math.isfinite(b) and abs(value - b) <= tol * max(1.0, abs(b))
        for b in (spec.lower, spec.upper)
    )


def _results(
    blocks: Sequence[_BlockResult],
    profiles: dict[str, ProfileResult],
    library: Library,
) -> list[ParameterResult]:
    out = []
    for block in blocks:
        for j, spec in enumerate(block.specs):
            value = float(current_values(library, [spec])[spec.name])
            sigma = float(block.sigma[j])
            dominated = prior_dominated(spec, float(block.sigma_data[j]))
            profile = profiles.get(spec.name)
            identifiable = not bool(block.loose[j]) and (profile is None or profile.identifiable)
            if profile is not None and profile.interval is not None and identifiable:
                method, interval = "profile", profile.interval
            elif math.isfinite(sigma):
                method, interval = "covariance", _interval(spec, float(block.theta[j]), sigma)
            else:
                method, interval = "prior", None
                sigma = spec.prior_tau if math.isfinite(spec.prior_tau) else _box_sigma(spec)
            out.append(
                ParameterResult(
                    name=spec.name,
                    value=value,
                    unit=spec.unit,
                    transform=spec.transform,
                    sigma_transformed=sigma,
                    interval=interval,
                    method=method,
                    conditional_on_other_block=True,
                    at_bound=_at_bound(spec, value),
                    identifiable=identifiable,
                    prior_dominated=dominated,
                )
            )
    return out


def _git_commit() -> str | None:
    try:
        out = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=Path(__file__).resolve().parent,
            capture_output=True,
            text=True,
            check=True,
            timeout=10,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    commit = out.stdout.strip()
    return commit or None


def training_set_sha256(observations: Sequence[Observation], library: Library) -> str:
    """Joint SHA-256 of the training data files (``path sha256`` lines, sorted; 5.1)."""
    refs = _data_files(observations, library)
    text = "".join(f"{r.path} {r.sha256}\n" for r in refs)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def calibrate(
    library: TrainingLibrary,
    ctx: RunContext,
    *,
    run_id: str,
    stages: Sequence[str] = ("A", "B", "C", "D", "E", "F"),
    starts: int = 8,
    seed: int = 0,
    films: Sequence[str] = CALIBRATION_FILMS,
    explore_iterations: int = EXPLORE_ITERATIONS,
    refine_iterations: int = REFINE_ITERATIONS,
    max_rounds: int = E_MAX_ROUNDS,
    bc_rounds: int = BC_ROUNDS,
    workers: int = 1,
    profile_limits: tuple[int, int] = PROFILE_LIMITS,
    profile_points: int = 8,
    observations: Sequence[Observation] | None = None,
    simulator: Simulator | None = None,
    thresholds: dict[str, Any] | None = None,
    progress: Callable[[str], None] | None = None,
    start: Mapping[str, float] | None = None,
    checkpoint: Callable[[str, Mapping[str, float]], None] | None = None,
) -> CalibrationRecord:
    """Run the staged calibration of spec D1 7.3 and return its record (spec D1 5.7).

    ``ctx.profile`` must be ``"calibration"``. ``stages`` selects stages (in 7.3 order);
    multi-start (``starts``) applies to the first fit of C and D, every other fit starts
    from the current values. ``thresholds`` (the 8.3 tables) are written at freezing and
    default to empty; ``split_registry_sha256`` is recorded now. Nothing is written to disk.
    ``workers > 1`` runs the whole calibration on one worker pool. ``progress`` receives the
    progress lines of the module docstring.

    ``start`` is a warm start: parameter names to values (:func:`start_library` checks them
    and raises :class:`ParameterError` for a name that is not registered or a value outside
    its box). The values lie over ``library`` for the whole run, ``starts`` is ignored and no
    multi-start is run. What a start value means depends on the stage that owns it:

    * until that stage runs, it is a fixed known value for every other fit (a stage D value
      while stage C runs);
    * when that stage runs, it is the point the fit starts from, and the fitted value
      replaces it for everything after (stage A's values are known values of B, C and D only
      once A has been fitted, as without a warm start);
    * if that stage is not in ``stages`` (or its film not in ``films``), it stays a fixed
      known value to the end. It is then not a result of this run and is not in
      ``parameters``: a note in the record names every such value, because writing the
      record back does not write them.

    The record says where each fit started: ``optimizer["start_sampler"]`` is ``"given"``
    and ``optimizer["start_given"]`` holds the supplied values the fit started from; a note
    carries the number of start values and their SHA-256.

    ``checkpoint`` is called after every fit of stages A to E with the label of the fit (its
    progress line, such as ``"stage C kodak/tri-x-400 round 1"``) and
    :func:`checkpoint_values` of the library at that point. The record exists only when the
    whole run has ended; the last checkpoint is what a run that stopped can be started again
    from (as ``start``).
    """
    if not isinstance(library, Library):
        raise TypeError(f"library must be a Library, got {type(library).__name__}")
    root = training_root(library)
    if ctx.profile != "calibration":
        raise ValueError(f"calibrate needs ctx.profile 'calibration', got {ctx.profile!r}")
    if not isinstance(run_id, str) or not run_id:
        raise ValueError("run_id must be a non-empty string")
    stages = tuple(stages)
    unknown = set(stages) - {"A", "B", "C", "D", "E", "F"}
    if unknown or not stages:
        raise ValueError(f"stages must be a non-empty subset of A-F, got {stages}")
    films = tuple(films)
    lib: Library = library
    notes: list[str] = []
    pending: set[str] = set()  # start values that no fit has replaced yet
    if start is not None:
        lib = start_library(library, start, films=films)
        _check_start_point(lib, stages, films)
        pending = set(lib.overrides)
        starts = 1
        lines = "".join(f"{n} {lib.overrides[n]!r}\n" for n in sorted(pending))
        notes.append(
            f"warm start: {len(pending)} start values given (SHA-256 "
            f"{hashlib.sha256(lines.encode('utf-8')).hexdigest()} of the sorted 'name value' "
            "lines); every fit started from the current values and no multi-start was run "
            "(spec D1 7.4)"
        )
    budget = {
        "explore_iterations": (explore_iterations, EXPLORE_ITERATIONS),
        "refine_iterations": (refine_iterations, REFINE_ITERATIONS),
        "max_rounds": (max_rounds, E_MAX_ROUNDS),
        "bc_rounds": (bc_rounds, BC_ROUNDS),
        "profile_limits": (tuple(profile_limits), PROFILE_LIMITS),
    }
    changed = [f"{k} {v!r} (spec {d!r})" for k, (v, d) in budget.items() if v != d]
    if changed:
        notes.append("budget other than that of spec D1 7.3 to 7.5: " + ", ".join(changed))
    with worker_pool(workers):
        return _calibrate(
            lib,
            ctx,
            root=root,
            run_id=run_id,
            stages=stages,
            starts=starts,
            seed=seed,
            films=films,
            explore_iterations=explore_iterations,
            refine_iterations=refine_iterations,
            max_rounds=max_rounds,
            bc_rounds=bc_rounds,
            workers=workers,
            profile_limits=profile_limits,
            profile_points=profile_points,
            observations=observations,
            simulator=simulator,
            thresholds=thresholds,
            say=_Progress(progress),
            pending=pending,
            notes=notes,
            checkpoint=checkpoint,
        )


def _calibrate(
    lib: Library,
    ctx: RunContext,
    *,
    root: TrainingLibrary,
    run_id: str,
    stages: tuple[str, ...],
    starts: int,
    seed: int,
    films: tuple[str, ...],
    explore_iterations: int,
    refine_iterations: int,
    max_rounds: int,
    bc_rounds: int,
    workers: int,
    profile_limits: tuple[int, int],
    profile_points: int,
    observations: Sequence[Observation] | None,
    simulator: Simulator | None,
    thresholds: dict[str, Any] | None,
    say: _Progress,
    pending: set[str],
    notes: list[str],
    checkpoint: Callable[[str, Mapping[str, float]], None] | None,
) -> CalibrationRecord:
    lo_profile, hi_profile = profile_limits
    if observations is None:
        observations = training_observations(root)
    options = {
        "explore_iterations": explore_iterations,
        "refine_iterations": refine_iterations,
        "workers": workers,
        "progress": say,
    }
    common = {"observations": observations, "simulator": simulator, **options}
    records: list[StageRecord] = []

    def mark(label: str, library: Library) -> None:
        if checkpoint is not None:
            checkpoint(label, checkpoint_values(library, films=films))

    def fitted(label: str, fit: StageFit) -> Library:
        records.append(fit.record)
        pending.difference_update(fit.record.parameters)
        mark(label, fit.library)
        return fit.library

    if "A" in stages:
        say(label := "stage A")
        lib = fitted(
            label, fit_stage("A", lib, ctx, starts=1, seed=seed, start_given=pending, **common)
        )
        pending.discard(_AMINE)
        notes.append(f"{_AMINE}: fixed at 0 in stage A (spec D1 7.5)")
    first_c = True
    rounds = bc_rounds if "B" in stages else 1
    for r in range(rounds):
        if "B" in stages:
            say(label := f"stage B round {r + 1}")
            lib = fitted(
                label,
                fit_stage(
                    "B", lib, ctx, starts=1, seed=seed, films=films, start_given=pending, **common
                ),
            )
        if "C" in stages:
            for film in films:
                say(label := f"stage C {film} round {r + 1}")
                n = starts if first_c else 1
                lib = fitted(
                    label,
                    fit_stage(
                        "C",
                        lib,
                        ctx,
                        starts=n,
                        seed=seed,
                        films=[film],
                        start_given=pending,
                        **common,
                    ),
                )
            first_c = False
    if "D" in stages:
        say(label := "stage D")
        lib = fitted(
            label,
            fit_stage("D", lib, ctx, starts=starts, seed=seed, start_given=pending, **common),
        )
    if "E" in stages:
        say("stage E")
        polish = _polish(
            lib,
            ctx,
            films=films,
            observations=observations,
            simulator=simulator,
            exclude=(),
            max_rounds=max_rounds,
            options=options,
            given=tuple(pending),
        )
        records.append(polish.record)
        pending.difference_update(polish.record.parameters)
        lib = polish.library
        mark("stage E", lib)
        for fit_key, fit in polish.fits.items():
            if not fit_key.startswith("F:"):
                continue
            sigma = fit.sigma()
            for j, spec in enumerate(fit.specs):
                shift = fit.theta[j] - to_theta([spec], {spec.name: polish.first_round[spec.name]})
                if math.isfinite(sigma[j]) and sigma[j] > 0.0:
                    notes.append(
                        f"stage E film drift {spec.name}: {float(shift[0]) / sigma[j]:+.3f} "
                        "sigma from round 1 to the final round (spec D1 7.3)"
                    )

    parameters: list[ParameterResult] = []
    singular: dict[str, list[float]] = {}
    if "F" in stages:
        say("stage F")
        blocks_def = _blocks(lib, stages, films)
        blocks = [
            _analyse(k, st, sp, fl, lib, ctx, observations, simulator, workers)
            for k, st, sp, fl in blocks_def
        ]
        profiles: dict[str, ProfileResult] = {}
        for block in blocks:
            limit = lo_profile if block.key == "C" else hi_profile if block.key[:2] == "F:" else 0
            order = np.argsort(-block.weakest, kind="stable")
            for j in order[:limit]:
                spec = block.specs[int(j)]
                say(f"profile {spec.name}")
                stage = "D" if block.key == "C" else "C"
                fl = () if block.key == "C" else (block.key[2:],)
                profiles[spec.name] = profile_likelihood(
                    spec,
                    block.specs,
                    lib,
                    ctx,
                    points=profile_points,
                    observations=stage_observations(
                        observations, stage, films=fl or CALIBRATION_FILMS
                    ),
                    simulator=simulator,
                    s2=block.s2,
                    max_nfev=refine_iterations,
                    workers=workers,
                )
        fixed: set[str] = set()
        for block in blocks:
            for j, spec in enumerate(block.specs):
                p = profiles.get(spec.name)
                if (
                    block.loose[j]
                    or (p is not None and not p.identifiable)
                    or prior_dominated(spec, float(block.sigma_data[j]))
                ):
                    fixed.add(spec.name)
        redo = bool(fixed) and "E" in stages
        if redo:
            say("stage E again without the fixed parameters")
            polish = _polish(
                lib,
                ctx,
                films=films,
                observations=observations,
                simulator=simulator,
                exclude=tuple(sorted(fixed)),
                max_rounds=max_rounds,
                options=options,
            )
            records.append(polish.record)
            lib = polish.library
            mark("stage E again without the fixed parameters", lib)
            refreshed = {
                k: _analyse(k, st, sp, fl, lib, ctx, observations, simulator, workers)
                for k, st, sp, fl in blocks_def
                if st in ("C", "D")  # stage E fits these blocks only; A and B have not moved
            }
            for block in blocks:
                new = refreshed.get(block.key)
                if new is None:
                    continue
                # The record describes the point after the second stage E. A fixed parameter
                # keeps the sigma and the flags that fixed it.
                keep = np.array([s.name not in fixed for s in block.specs])
                block.sigma = np.where(keep, new.sigma, block.sigma)
                block.sigma_data = np.where(keep, new.sigma_data, block.sigma_data)
                block.theta = np.where(keep, new.theta, block.theta)
                block.loose = block.loose | new.loose
                block.singular_values = new.singular_values
                block.s2, block.chi2 = new.s2, new.chi2
                block.n_effective, block.n_observations = new.n_effective, new.n_observations
                block.n_penalised = new.n_penalised
                block.observation_chi2 = new.observation_chi2
        parameters = _results(blocks, profiles, lib)
        for block in blocks:
            values = [float(v) for v in block.singular_values]
            singular[block.key] = values
        union = _union_chi2([b.observation_chi2 for b in blocks])  # each observation once
        records.append(
            StageRecord(
                name="F_identifiability",
                parameters=sorted(fixed),
                data_files=[],
                table_rows=[],
                optimizer={
                    "loose": sorted(
                        s.name for b in blocks for s, lo in zip(b.specs, b.loose, strict=True) if lo
                    ),
                    "profiled": sorted(profiles),
                    "prior_dominated": sorted(
                        s.name
                        for b in blocks
                        for s, sd in zip(b.specs, b.sigma_data, strict=True)
                        if prior_dominated(s, float(sd))
                    ),
                    "s2": {b.key: float(b.s2) for b in blocks},
                    "redo_E": redo,
                },
                chi2=union[0],
                n_observations=union[2],
                n_effective=union[1],
                n_parameters=sum(len(b.specs) for b in blocks),
                n_penalised=sum(b.n_penalised for b in blocks),
                converged=True,
            )
        )
        for name in sorted(fixed):
            value = current_values(lib, [s for b in blocks for s in b.specs if s.name == name])
            notes.append(
                f"{name}: not identifiable or prior dominated in calibration {run_id}; fixed at "
                f"the stage E value {value[name]!r} (spec D1 7.3 stage F)"
            )
    else:
        parameters = _plain_results(records, lib, stages, films)
    if "A" in stages:
        # Keep the assumption in the record, even for an older library with another value.
        spec = next(s for s in parameter_specs(lib, "A") if s.name == _AMINE)
        parameters.append(_prior_result(spec, lib))
    if pending:
        held = "; ".join(f"{n} = {parameter_value(lib, n)!r}" for n in sorted(pending))
        notes.append(
            "warm start values that no stage of this run fitted, used as fixed known values "
            f"and not written back with this record: {held}"
        )

    return CalibrationRecord(
        schema_version=1,
        run_id=run_id,
        created_utc=datetime.now(UTC),
        model_version=MODEL_VERSION,
        git_commit=_git_commit(),
        profile="calibration",
        stages=records,
        parameters=parameters,
        singular_values=singular,
        training_set_sha256=training_set_sha256(observations, root),
        thresholds=dict(thresholds or {}),
        split_registry_sha256=registry_sha256(),
        notes=notes,
    )


def _plain_results(
    records: Sequence[StageRecord], library: Library, stages: Sequence[str], films: Sequence[str]
) -> list[ParameterResult]:
    """Prior-method results for every fitted parameter when stage F did not run."""
    fitted = {n for r in records for n in r.parameters}
    out = []
    for _, _, specs, _ in _blocks(library, stages, films):
        for spec in specs:
            if spec.name not in fitted:
                continue
            out.append(_prior_result(spec, library))
    return out


def _prior_result(spec: ParameterSpec, library: Library) -> ParameterResult:
    value = parameter_value(library, spec.name)
    return ParameterResult(
        name=spec.name,
        value=value,
        unit=spec.unit,
        transform=spec.transform,
        sigma_transformed=spec.prior_tau if math.isfinite(spec.prior_tau) else _box_sigma(spec),
        interval=None,
        method="prior",
        at_bound=_at_bound(spec, value),
        identifiable=False,
    )
