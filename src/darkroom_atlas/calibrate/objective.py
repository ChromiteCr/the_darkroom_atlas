"""Calibration objective: weighted residuals and their sparse Jacobian (spec D1 7.2, 7.4, 7.5).

:func:`residuals` maps a transformed parameter vector to the residual vector of spec D1 7.2:

* one row per reference value of every observation with ``in_objective``:
  ``sqrt(weight) * (sim - ref) / sigma``. A non-finite simulated value takes the bounded
  penalty ``0.5 / sigma`` (times ``sqrt(weight)``) and is counted (``n_penalised``);
* with ``include_prior``: one prior row ``(theta - prior_mu) / prior_tau`` per parameter with a
  finite ``prior_tau``, then the one-sided penalty rows of spec D1 7.1 (layer absorptance
  A_550 of every film with parameters in ``specs``, and d_50 = AR * t_g of a tabular film).

Simulated values come from a :data:`Simulator`, ``simulator(observations, ctx) -> [array]``,
with ``ctx.library`` the parameter overlay. The default :class:`SensitometerSimulator` runs one
sensitometric strip per condition (development times merged, one wedge spanning every
reference curve of the condition, spec 6.1), one reciprocity call per film and condition, one
spectral call per condition, and reads the values each observation needs:

* density: the visual density of the strip at the reference log H (PCHIP), ``D_sim - D_ref``.
  D_min* (6.3 step 2) only sets the sampled range and the low weights (7.2), so the fog level
  stays in the residual;
* ci, table_ci: CI by the 0.2/2.2 construction with the zero patch as D_min (6.5);
* spectral: log S minus its maximum over 450-600 nm inside the reference span (6.9 step 4);
* mtf: small-signal MTF (6.7); granularity: the expectation G_exp (6.6); reciprocity: the
  mean of the stops at net densities 0.10 and 0.80 (6.8); ph: the working-solution pH, plus
  delta_CC for a Carlton & Crabtree anchor (7.2).

The Jacobian (:meth:`Objective.jacobian`) is the two-point difference with step 1e-3 in
transform units (7.4). Each column re-simulates only the observations that read the parameter
(film files: that film; a bath: its conditions and pH anchors; the kinetics file: all;
``delta_cc``: the colorimetric anchors) and reuses the base point for the rest, which gives the
dense result bit for bit when the simulator is a pure function of its inputs. Near the upper
bound the step is taken downwards.

With ``workers > 1`` every simulation runs in a pool of spawned processes (single-threaded
BLAS, spec D1 3.6). :func:`worker_pool` opens one :class:`WorkerPool` for a whole fit: the
workers keep their caches between calls. A call is split into the simulator's ``groups``
(observations that share one strip stay together) and the tasks are handed out longest first,
by the time each group took last time. The values are put back by observation index, so the
result does not depend on which worker ran what, and equals the serial result bit for bit
when a group's values do not depend on the other groups of the call.

The objective reads reference data only through a
:class:`~darkroom_atlas.validate.splits.TrainingLibrary` (7.7): any other library under the
overlay chain, or an observation with a non-training source, raises ``LeakageError``.
"""

import dataclasses
import itertools
import math
import multiprocessing
import os
import pickle
import re
import time
from collections import OrderedDict
from collections.abc import Callable, Iterator, Sequence
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from contextlib import contextmanager
from dataclasses import dataclass
from types import MappingProxyType
from typing import Any, Self

import numpy as np
from scipy.interpolate import PchipInterpolator

from darkroom_atlas.calibrate.parameters import (
    CALIBRATION_FILMS,
    CALIBRATION_PREFIX,
    KINETICS_FILE_ID,
    LibraryOverlay,
    ParameterSpec,
    from_theta,
    parameter_value,
    theta_bounds,
)
from darkroom_atlas.data.library import DataError, Library
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.validate.conditions import Condition
from darkroom_atlas.validate.reference import (
    PH_PREFIX,
    SPECTRAL_SHAPE_WINDOW_NM,
    Observation,
    observation_sources,
    takes_delta_cc,
)
from darkroom_atlas.validate.splits import LeakageError, TrainingLibrary, assert_trainable

__all__ = [
    "A550_BOUNDS",
    "D50_BOUNDS_UM",
    "DIFF_STEP",
    "PENALTY_DEVIATION",
    "Objective",
    "ResidualDetail",
    "SensitometerSimulator",
    "Simulator",
    "WorkerPool",
    "active_pool",
    "layer_absorptance_550",
    "residuals",
    "residuals_detail",
    "stage_observations",
    "training_root",
    "worker_pool",
]

Simulator = Callable[[Sequence[Observation], RunContext], list[np.ndarray]]
"""``simulator(observations, ctx) -> simulated values`` (one array per observation, shaped
like ``observation.y``), with the parameters read through ``ctx.library``. A simulator may
also have ``groups(observations) -> [[index, ...], ...]``: a partition of the observations
into sets whose values do not depend on the rest of the call. A pool then runs one call per
group; without ``groups`` a call is never split."""

DIFF_STEP = 1e-3
"""Finite-difference step in transform units (spec D1 7.4)."""
PENALTY_DEVIATION = 0.5
"""Bounded deviation for a non-finite residual: 0.5 CI or 0.5 D, ``assumed`` (spec D1 7.2)."""
A550_BOUNDS = (0.2, 0.6)
"""Layer absorptance box at 550 nm (spec D1 2.1.8, 7.1)."""
A550_SCALE = 0.02
"""Scale of the one-sided A_550 penalty (spec D1 7.1, 7.2)."""
D50_BOUNDS_UM = (0.6, 1.5)
"""Box of the tabular d_50 = AR * t_g, um (spec D1 7.1)."""
D50_SCALE_UM = 0.02
"""Scale of the one-sided d_50 penalty, um (spec D1 7.1)."""
A550_WAVELENGTH_NM = 550.0
A550_FORMAT = "135"  # the film format of the A_550 note in the film files (spec D1 2.1.8)

_RECIPROCITY_CRITERIA = (0.10, 0.80)  # net visual densities of spec D1 6.8
_SPECTRAL_STEP_NM = 5.0  # spec D1 6.9 step 4: the shape maximum is taken every 5 nm
_SPECTRAL_CRITERION = re.compile(r"-d(\d+(?:\.\d+)?)\.csv$")
_STRIP_KINDS = frozenset({"density", "ci", "table_ci"})
_POINT_CACHE = 8  # recent points whose simulated values are kept
_COLUMN_CACHE = 4  # recent points whose Jacobian column simulations are kept
_WORKER_STATES = 4  # objectives a worker process keeps


# --------------------------------------------------------------------------------------
# Library checks and stage selection
# --------------------------------------------------------------------------------------


def training_root(library: Library) -> TrainingLibrary:
    """The :class:`TrainingLibrary` under the overlay chain of ``library`` (spec D1 7.7).

    Raises ``LeakageError`` when the chain does not end in one.
    """
    root = library
    while isinstance(root, LibraryOverlay):
        root = root.base
    if not isinstance(root, TrainingLibrary):
        raise LeakageError(
            "the calibration reads reference data only through a TrainingLibrary (spec D1 7.7), "
            f"got {type(root).__name__}"
        )
    return root


def _stage_key(stage: str) -> str:
    aliases = {"A_activity": "A", "B_spectral": "B", "C_film": "C", "D_chemistry": "D"}
    aliases["E_polish"] = "E"
    key = aliases.get(stage, stage)
    if key not in ("A", "B", "C", "D", "E"):
        raise ValueError(f"unknown stage {stage!r}; expected A, B, C, D or E")
    return key


def stage_observations(
    observations: Sequence[Observation], stage: str, *, films: Sequence[str] = CALIBRATION_FILMS
) -> list[Observation]:
    """The objective observations a stage fits (spec D1 7.3).

    A: pH anchors. B: spectral shapes of ``films``. C: each of ``films``' D-76 characteristic
    curves, MTF tail, reciprocity rows and RMS granularity. D: every density, CI and table
    cell, the D-76 MTF tails of ``films`` and every pH anchor. E: C and D together.
    """
    key = _stage_key(stage)
    films = tuple(films)
    out = []
    for obs in observations:
        if not obs.in_objective:
            continue
        material = obs.condition.material_id if obs.condition is not None else None
        film = material in films
        if key == "A":
            keep = obs.kind == "ph"
        elif key == "B":
            keep = obs.kind == "spectral" and film
        else:
            in_c = film and (
                (obs.kind == "density" and obs.condition.developer == "d-76")
                or obs.kind in ("mtf", "reciprocity", "granularity")
            )
            # The MTF tail is the only data on the adjacency amplitude, which the chemistry
            # sets (spec 6.7 step 8): the chemistry block fits it as well as the film block.
            in_d = obs.kind in ("density", "ci", "table_ci", "ph") or (obs.kind == "mtf" and film)
            keep = in_c if key == "C" else in_d if key == "D" else in_c or in_d
        if keep:
            out.append(obs)
    return out


# --------------------------------------------------------------------------------------
# Dependencies of an observation (sparse Jacobian, spec D1 7.4)
# --------------------------------------------------------------------------------------


def _ph_bath(obs: Observation) -> str:
    rest = obs.item_id[len(PH_PREFIX) :]
    return rest.partition("#")[0]


def _ph_dilution(obs: Observation) -> str:
    rest = obs.item_id[len(PH_PREFIX) :]
    return rest.split("#")[1].partition("/")[2]


_AGENT_FIELD = "agents."


def _parameter_scope(name: str) -> tuple[str, str | None]:
    """``("all" | "film" | "bath" | "agent" | "delta_cc", id)`` of the observations ``name``
    reaches. ``"agent"`` is a constant of one kinetic class of developing agents
    (``chemistry/kinetics:agents.<class>.<field>``): it reaches the baths that contain an
    agent of that class and no other bath."""
    if name.startswith(CALIBRATION_PREFIX):
        rest = name[len(CALIBRATION_PREFIX) :]
        film, _, _ = rest.rpartition("/")
        return ("film", film) if film else ("delta_cc", None)
    file_id, _, field = name.partition(":")
    if file_id == KINETICS_FILE_ID:
        if field.startswith(_AGENT_FIELD):
            return "agent", field[len(_AGENT_FIELD) :].partition(".")[0]
        return "all", None
    head, _, rest = file_id.partition("/")
    if head in ("films", "papers"):
        return "film", rest
    if head in ("developers", "baths"):
        return "bath", rest
    return "all", None


def _agent_classes(library: Library) -> Callable[[str], frozenset[str] | None]:
    """``bath id -> kinetic classes of its developing agents`` (``None`` if it cannot be told).

    The classes are those of the components the bath dissolves to, whatever their amounts, so
    a nuisance amount at zero does not hide its agent.
    """
    known: dict[str, frozenset[str] | None] = {}

    def classes(bath_id: str) -> frozenset[str] | None:
        if bath_id not in known:
            try:
                bath = library.bath(bath_id)
                species = library.species()
                solution = _lazy("darkroom_atlas.chemistry.solution", "working_solution")(
                    bath,
                    species,
                    library.kinetics(),
                    dilution=bath.standard_dilutions[0],
                    temperature_c=20.0,
                )
                agents = (species[c].developing_agent for c in solution.component_ids)
                known[bath_id] = frozenset(a.kinetic_class for a in agents if a is not None)
            except (DataError, LookupError, ValueError, OSError):
                known[bath_id] = None
        return known[bath_id]

    return classes


def _reads(
    obs: Observation,
    scope: tuple[str, str | None],
    classes: Callable[[str], frozenset[str] | None] | None = None,
) -> bool:
    kind, ident = scope
    if kind == "all":
        return True
    if kind == "agent":
        if obs.kind == "ph":
            bath = _ph_bath(obs)
        else:
            bath = obs.condition.developer if obs.condition is not None else None
        found = classes(bath) if classes is not None and bath is not None else None
        return True if found is None else ident in found
    if obs.kind == "ph":
        if kind == "bath":
            return _ph_bath(obs) == ident
        return kind == "delta_cc" and takes_delta_cc(obs)
    cond = obs.condition
    if cond is None or kind == "delta_cc":
        return False
    if kind == "film":
        return cond.material_id == ident
    return cond.developer == ident


# --------------------------------------------------------------------------------------
# Default simulator
# --------------------------------------------------------------------------------------


def _strip_key(cond: Condition) -> Condition:
    return dataclasses.replace(cond, times_s=(1.0,), source="")


def _reciprocity_key(cond: Condition) -> Condition:
    return dataclasses.replace(cond, times_s=(1.0,), source="", exposure_time_s=1.0)


def _sort_key(cond: Condition) -> str:
    return repr(cond)


def _spectral_criterion(item_id: str) -> float:
    m = _SPECTRAL_CRITERION.search(item_id)
    if m is None:
        raise ValueError(f"{item_id}: no criterion density (-d<D>.csv) in the item id")
    return float(m.group(1))


def _lazy(module: str, name: str) -> Callable[..., Any]:
    import importlib

    mod = importlib.import_module(module)
    fn = getattr(mod, name, None)
    if fn is None:
        raise NotImplementedError(f"{module}.{name} is not available yet (spec D1 10, D1e)")
    return fn


@dataclass(frozen=True)
class SensitometerSimulator:
    """The default :data:`Simulator` (spec D1 6.1-6.9, 7.2).

    Each callable defaults (``None``) to the matching function of
    :mod:`darkroom_atlas.validate.sensitometer` or :mod:`darkroom_atlas.validate.metrics`,
    imported when first used. Pass replacements with the same signatures to test the
    objective without the full chain.
    """

    strip: Callable[..., Any] | None = None
    spectral_sensitivity: Callable[..., Any] | None = None
    mtf: Callable[..., Any] | None = None
    granularity: Callable[..., Any] | None = None
    reciprocity: Callable[..., Any] | None = None
    ph: Callable[[Library, str, str, float], float] | None = None

    def _fn(self, attr: str, module: str, name: str) -> Callable[..., Any]:
        fn = getattr(self, attr)
        return fn if fn is not None else _lazy(module, name)

    def __call__(self, observations: Sequence[Observation], ctx: RunContext) -> list[np.ndarray]:
        out: list[np.ndarray | None] = [None] * len(observations)
        strips: dict[Condition, list[int]] = {}
        spectral: dict[Condition, list[int]] = {}
        recip: dict[Condition, list[int]] = {}
        for i, obs in enumerate(observations):
            if obs.kind in _STRIP_KINDS:
                strips.setdefault(_strip_key(obs.condition), []).append(i)
            elif obs.kind == "spectral":
                spectral.setdefault(_strip_key(obs.condition), []).append(i)
            elif obs.kind == "reciprocity":
                recip.setdefault(_reciprocity_key(obs.condition), []).append(i)
            elif obs.kind == "mtf":
                fn = self._fn("mtf", "darkroom_atlas.validate.metrics", "mtf_effective_exposure")
                with _diverged_as_nan(observations, [i], out):
                    values = fn(obs.condition, obs.x, ctx, method="small_signal")
                    out[i] = np.asarray(values, dtype=np.float64).reshape(obs.y.shape)
            elif obs.kind == "granularity":
                fn = self._fn("granularity", "darkroom_atlas.validate.metrics", "rms_granularity")
                with _diverged_as_nan(observations, [i], out):
                    result = fn(obs.condition, ctx, net_density=float(obs.x[0]), sample=False)
                    out[i] = np.full(obs.y.shape, float(result.expected_rms))
            elif obs.kind == "ph":
                out[i] = np.full(obs.y.shape, self._ph(obs, ctx))
            else:
                raise ValueError(f"{obs.item_id}: kind {obs.kind!r} is not simulated")
        for key in sorted(strips, key=_sort_key):
            members = strips[key]
            with _diverged_as_nan(observations, members, out):
                self._strip_group(observations, members, key, ctx, out)
        for key in sorted(spectral, key=_sort_key):
            members = spectral[key]
            with _diverged_as_nan(observations, members, out):
                self._spectral_group(observations, members, ctx, out)
        for key in sorted(recip, key=_sort_key):
            members = recip[key]
            with _diverged_as_nan(observations, members, out):
                self._reciprocity_group(observations, members, ctx, out)
        return [np.asarray(v, dtype=np.float64) for v in out]

    def groups(self, observations: Sequence[Observation]) -> list[list[int]]:
        """Indices of ``observations`` that one call must simulate together.

        The sets :meth:`__call__` itself forms: one strip per condition, one spectral call
        per condition, one reciprocity call per film and condition, and every other
        observation alone. In the order each set first appears.
        """
        keyed: dict[tuple[str, Any], list[int]] = {}
        for i, obs in enumerate(observations):
            if obs.kind in _STRIP_KINDS:
                key: tuple[str, Any] = ("strip", _strip_key(obs.condition))
            elif obs.kind == "spectral":
                key = ("spectral", _strip_key(obs.condition))
            elif obs.kind == "reciprocity":
                key = ("reciprocity", _reciprocity_key(obs.condition))
            else:
                key = ("single", i)
            keyed.setdefault(key, []).append(i)
        return list(keyed.values())

    def _ph(self, obs: Observation, ctx: RunContext) -> float:
        bath_id, dilution, temperature = _ph_bath(obs), _ph_dilution(obs), float(obs.x[0])
        lib = ctx.library
        if self.ph is not None:
            # Preserve the four-argument simulator contract for alternate pH models.
            if obs.ph_overrides:
                lib = LibraryOverlay(
                    lib,
                    {
                        f"developers/{bath_id}:components.{key}.amount": value
                        for key, value in obs.ph_overrides
                    },
                )
            ph = float(self.ph(lib, bath_id, dilution, temperature))
        else:
            from darkroom_atlas.chemistry.solution import working_solution

            ws = working_solution(
                lib.bath(bath_id),
                lib.species(),
                lib.kinetics(),
                dilution=dilution,
                temperature_c=temperature,
                overrides=dict(obs.ph_overrides),
            )
            ph = float(ws.ph)
        if takes_delta_cc(obs):
            ph += parameter_value(ctx.library, CALIBRATION_PREFIX + "delta_cc")
        return ph

    def _strip_group(self, observations, members, key, ctx, out) -> None:
        times = sorted({t for i in members for t in observations[i].condition.times_s})
        cond = dataclasses.replace(observations[members[0]].condition, times_s=tuple(times))
        x_ref = [observations[i].x for i in members if observations[i].kind == "density"]
        strip_fn = self._fn("strip", "darkroom_atlas.validate.sensitometer", "sensitometric_strip")
        if x_ref:
            wedge = _lazy("darkroom_atlas.validate.sensitometer", "wedge_log_h")
            strip = strip_fn(cond, ctx, log_h=wedge(np.concatenate(x_ref)))
        else:
            strip = strip_fn(cond, ctx)
        row = {float(t): k for k, t in enumerate(strip.times_s)}
        contrast_index = _lazy("darkroom_atlas.validate.metrics", "contrast_index")
        for i in members:
            obs = observations[i]
            if obs.kind == "density":
                d = strip.visual[row[float(obs.condition.times_s[0])]]
                out[i] = _pchip_at(strip.log_h, d, obs.x)
            else:
                at = obs.x if obs.kind == "ci" else obs.condition.times_s
                out[i] = np.array(
                    [
                        contrast_index(
                            strip.log_h,
                            strip.visual[row[float(t)]],
                            float(strip.base_fog_visual[row[float(t)]]),
                        )
                        for t in at
                    ]
                )

    def _spectral_group(self, observations, members, ctx, out) -> None:
        cond = observations[members[0]].condition
        lo_w, hi_w = SPECTRAL_SHAPE_WINDOW_NM
        criteria = sorted({_spectral_criterion(observations[i].item_id) for i in members})
        windows = {}
        bands: set[float] = set()
        for i in members:
            obs = observations[i]
            curve = ctx.library.reference_curve(obs.item_id)
            lo, hi = float(curve.x[0]), float(curve.x[-1])
            window = np.arange(max(lo_w, lo), min(hi_w, hi) + 1e-9, _SPECTRAL_STEP_NM)
            windows[i] = window
            bands.update(float(b) for b in obs.x)
            bands.update(float(b) for b in window)
        grid = np.array(sorted(bands))
        fn = self._fn(
            "spectral_sensitivity", "darkroom_atlas.validate.metrics", "spectral_sensitivity"
        )
        log_s = np.asarray(
            fn(
                cond,
                ctx,
                exposure_time_s=cond.exposure_time_s,
                criteria=tuple(criteria),
                bands_nm=tuple(grid),
            ),
            dtype=np.float64,
        )
        index = {float(b): k for k, b in enumerate(grid)}
        for i in members:
            obs = observations[i]
            col = log_s[:, criteria.index(_spectral_criterion(obs.item_id))]
            at = col[[index[float(b)] for b in obs.x]]
            top = col[[index[float(b)] for b in windows[i]]]
            out[i] = at - (np.max(top) if top.size else math.nan)

    def _reciprocity_group(self, observations, members, ctx, out) -> None:
        cond = dataclasses.replace(observations[members[0]].condition, source="")
        times = sorted({float(observations[i].x[0]) for i in members})
        # Spec 6.8: each row is simulated under Kodak's paired development change.
        percent: dict[float, float] = {}
        for i in members:
            t, p = float(observations[i].x[0]), float(observations[i].development_percent)
            if percent.setdefault(t, p) != p:
                raise ValueError(f"reciprocity rows at {t} s disagree on the development change")
        fn = self._fn("reciprocity", "darkroom_atlas.validate.metrics", "reciprocity")
        result = fn(
            cond,
            times,
            ctx,
            criteria=_RECIPROCITY_CRITERIA,
            development_change=False,
            development_percent=[percent[t] for t in times],
        )
        stops = np.asarray(result.stops, dtype=np.float64)
        mean = np.mean(stops, axis=1)  # spec 6.8: the mean of the two criteria
        for i in members:
            out[i] = np.array([mean[times.index(float(observations[i].x[0]))]])


def _pchip_at(x: np.ndarray, y: np.ndarray, at: np.ndarray) -> np.ndarray:
    if not (np.all(np.isfinite(y))):
        return np.full(np.shape(at), math.nan)
    return PchipInterpolator(x, y, extrapolate=False)(at)


# --------------------------------------------------------------------------------------
# Derived-constraint penalties (spec D1 7.1)
# --------------------------------------------------------------------------------------


def layer_absorptance_550(library: Library, material_id: str, ctx: RunContext) -> float:
    """Two-stream absorptance of the emulsion layer at 550 nm, 135 format (spec D1 2.1.8)."""
    from darkroom_atlas.emulsion.classes import size_classes
    from darkroom_atlas.models.bw import PROFILE_CLASSES
    from darkroom_atlas.optics.kubelka import depth_response
    from darkroom_atlas.optics.stack import optical_stack

    material = library.material(material_id)
    (layer,) = material.emulsion_layers
    classes = size_classes(layer, PROFILE_CLASSES[ctx.profile])
    stack = optical_stack(material, A550_FORMAT, classes, ctx.grid)
    absorbed = depth_response(stack, 1).absorbed
    return float(np.interp(A550_WAVELENGTH_NM, ctx.grid.wavelengths, absorbed))


def _one_sided(value: float, bounds: tuple[float, float], scale: float) -> float:
    lo, hi = bounds
    return max(0.0, value - hi, lo - value) / scale


def _penalty_films(specs: Sequence[ParameterSpec]) -> list[str]:
    films = set()
    for spec in specs:
        if spec.block not in ("B", "F"):
            continue
        kind, ident = _parameter_scope(spec.name)
        if kind == "film" and ident is not None:
            films.add(ident)
    return sorted(films)


@contextmanager
def _diverged_as_nan(
    observations: Sequence[Observation], members: Sequence[int], out: list
) -> Iterator[None]:
    """A development that diverged at this parameter point gives NaN for its observations, so
    the objective penalises the point (``PENALTY_DEVIATION``) and the optimiser steps back."""
    try:
        yield
    except _lazy("darkroom_atlas.develop.ensemble", "DevelopmentDiverged"):
        for i in members:
            out[i] = np.full(observations[i].y.shape, math.nan)


# --------------------------------------------------------------------------------------
# Worker pool
# --------------------------------------------------------------------------------------


@contextmanager
def _single_threaded_blas() -> Iterator[None]:
    from darkroom_atlas.blocks import worker_environment

    values = worker_environment()  # spec D1 3.6: workers start with single-threaded BLAS
    saved = {k: os.environ.get(k) for k in values}
    os.environ.update(values)
    try:
        yield
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


_WORKER: "OrderedDict[int, Objective]" = OrderedDict()  # in a worker: token -> objective


def _pool_task(
    token: int, state: bytes | None, theta: np.ndarray, which: tuple[int, ...]
) -> tuple[list[np.ndarray], float] | None:
    """Simulate observations ``which`` at ``theta`` in a worker: ``(values, seconds)``.

    ``state`` is the pickled objective; a worker keeps the last few it has seen. ``None``
    comes back when the worker does not hold the objective and ``state`` was not sent.
    """
    objective = _WORKER.get(token)
    if objective is None:
        if state is None:
            return None
        objective = pickle.loads(state)
        _WORKER[token] = objective
        while len(_WORKER) > _WORKER_STATES:
            _WORKER.popitem(last=False)
    started = time.perf_counter()
    values = objective._simulate(theta, which)
    return values, time.perf_counter() - started


class WorkerPool:
    """A pool of spawned worker processes that lives across objectives (spec D1 3.6, 7.4).

    The processes start on first use, with single-threaded BLAS, and keep their caches (the
    data models, the latent-image tables) until :meth:`close`. Use :func:`worker_pool` to
    open one for a whole fit; as a context manager the pool closes on exit, error or not.
    """

    def __init__(self, workers: int) -> None:
        if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
            raise ValueError(f"workers must be an integer >= 1, got {workers!r}")
        self.workers = workers
        self.closed = False
        self._executor: ProcessPoolExecutor | None = None
        self._sent: set[int] = set()  # objectives whose state went out with the first tasks

    def __enter__(self) -> Self:
        return self

    def __exit__(self, *exc: object) -> None:
        self.close()

    def close(self) -> None:
        """Stop the workers; queued tasks are dropped, running ones finish first."""
        self.closed = True
        executor, self._executor = self._executor, None
        if executor is not None:
            executor.shutdown(wait=True, cancel_futures=True)

    def run(
        self,
        token: int,
        payload: Callable[[], bytes],
        tasks: Sequence[tuple[np.ndarray, tuple[int, ...]]],
    ) -> list[tuple[list[np.ndarray], float]]:
        """Run ``(theta, observation indices)`` tasks of the objective ``token``.

        Tasks are queued in the order given and taken by whichever worker is free; the
        results come back in the order of ``tasks``. ``payload()`` is the pickled objective:
        it goes out with the first ``workers`` tasks of a new objective, and again with any
        task that reached a worker without it. An exception in a task is raised here after
        the tasks still queued are cancelled.
        """
        if self.closed:
            raise RuntimeError("the worker pool is closed")
        if self._executor is None:
            self._executor = ProcessPoolExecutor(
                max_workers=self.workers, mp_context=multiprocessing.get_context("spawn")
            )
        executor = self._executor
        attach = 0 if token in self._sent else self.workers
        self._sent.add(token)
        results: list[Any] = [None] * len(tasks)
        pending: dict[Any, int] = {}
        try:
            # Workers start inside submit(), so the environment covers every submit.
            with _single_threaded_blas():
                for i, (theta, which) in enumerate(tasks):
                    state = payload() if i < attach else None
                    pending[executor.submit(_pool_task, token, state, theta, which)] = i
                while pending:
                    done, _ = wait(pending, return_when=FIRST_COMPLETED)
                    for future in done:
                        i = pending.pop(future)
                        result = future.result()
                        if result is None:
                            theta, which = tasks[i]
                            again = executor.submit(_pool_task, token, payload(), theta, which)
                            pending[again] = i
                        else:
                            results[i] = result
        except BaseException:
            for future in pending:
                future.cancel()
            raise
        return results


_ACTIVE: list[WorkerPool] = []


def active_pool() -> WorkerPool | None:
    """The pool opened by the enclosing :func:`worker_pool`, if any."""
    return _ACTIVE[-1] if _ACTIVE else None


@contextmanager
def worker_pool(workers: int) -> Iterator[WorkerPool | None]:
    """One :class:`WorkerPool` for every objective evaluated inside the ``with`` block.

    ``workers <= 1`` opens nothing. Inside another ``worker_pool`` block the pool already
    open is used and left open (its own size stands). Otherwise a pool of ``workers``
    processes is opened and closed on exit, error or not. An objective with ``workers > 1``
    uses the open pool; one with ``workers == 1`` stays in this process.
    """
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
        raise ValueError(f"workers must be an integer >= 1, got {workers!r}")
    current = active_pool()
    if workers <= 1 or current is not None:
        yield current
        return
    pool = WorkerPool(workers)
    _ACTIVE.append(pool)
    try:
        yield pool
    finally:
        _ACTIVE.remove(pool)
        pool.close()


def _longest_first(costs: Sequence[float]) -> list[int]:
    """Task indices by falling cost; equal costs keep their order."""
    return sorted(range(len(costs)), key=lambda i: (-costs[i], i))


_TOKENS = itertools.count(1)


class _Simulations:
    """What an objective and its data-only twin share: the simulated values of recent points
    and Jacobian columns, the time each group took, and the pool state."""

    def __init__(self) -> None:
        self.token = next(_TOKENS)
        self.payload: bytes | None = None
        self.points: OrderedDict[bytes, tuple[np.ndarray, ...]] = OrderedDict()
        self.columns: OrderedDict[tuple[bytes, bool], list[list[np.ndarray]]] = OrderedDict()
        self.groups: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
        self.seconds: dict[tuple[int, ...], float] = {}
        self.pool: WorkerPool | None = None
        self.n_evaluations = 0
        self.n_jacobians = 0


def _recall(cache: OrderedDict, key: Any) -> Any:
    value = cache.get(key)
    if value is not None:
        cache.move_to_end(key)
    return value


def _remember(cache: OrderedDict, key: Any, value: Any, limit: int) -> None:
    cache[key] = value
    cache.move_to_end(key)
    while len(cache) > limit:
        cache.popitem(last=False)


# --------------------------------------------------------------------------------------
# Objective
# --------------------------------------------------------------------------------------


class _MemoLibrary(LibraryOverlay):
    """``library`` with no overrides and every model read once (frozen models are shared).

    The data library parses its YAML on every read; one evaluation reads the same files many
    times. The chain still ends in the caller's :class:`TrainingLibrary` (spec D1 7.7).
    """

    def __init__(self, base: Library) -> None:
        super().__init__(base, {})
        self._models: dict[tuple[str, str | None], Any] = {}
        self._species: Any = None
        self._curves: dict[str, Any] = {}

    def __getstate__(self) -> dict[str, Any]:
        state = dict(self.__dict__)
        state["_models"], state["_species"], state["_curves"] = {}, None, {}
        for key, value in state.items():  # mapping proxies do not pickle
            if isinstance(value, MappingProxyType):
                state[key] = dict(value)
        return state

    def __setstate__(self, state: dict[str, Any]) -> None:
        for key in ("_calibration", "_overrides"):
            state[key] = MappingProxyType(state[key])
        self.__dict__.update(state)

    def _raw_model(self, kind: str, id_: str | None) -> Any:
        key = (kind, id_)
        if key not in self._models:
            self._models[key] = super()._raw_model(kind, id_)
        return self._models[key]

    def species(self) -> Any:
        if self._species is None:
            self._species = self.base.species()
        return self._species

    def reference_curve(self, relpath: Any) -> Any:
        key = str(relpath)
        if key not in self._curves:
            self._curves[key] = self.base.reference_curve(relpath)
        return self._curves[key]


@dataclass(frozen=True, eq=False)
class ResidualDetail:
    """One evaluation of the objective.

    ``values``: the residual vector. ``row_kind``: ``"data"``, ``"prior"`` or ``"penalty"``
    per row. ``row_observation``: the observation index of a data row (-1 otherwise).
    ``labels``: a name per row. ``simulated``: per objective observation.
    """

    values: np.ndarray
    row_kind: np.ndarray
    row_observation: np.ndarray
    labels: tuple[str, ...]
    n_penalised: int
    simulated: tuple[np.ndarray, ...]

    @property
    def data(self) -> np.ndarray:
        """The data rows."""
        return self.values[self.row_kind == "data"]

    @property
    def chi2_data(self) -> float:
        """Sum of squared data rows."""
        return float(np.sum(self.data * self.data))


class Objective:
    """Residuals of ``observations`` over ``specs`` (spec D1 7.2, 7.4).

    ``library`` is the fixed point the overlay of each evaluation sits on (its chain must end
    in a :class:`TrainingLibrary`). ``workers > 1`` runs every simulation, base points and
    Jacobian columns, in worker processes (the simulator must then be picklable): in the pool
    of the enclosing :func:`worker_pool`, or else in a pool of ``workers`` processes that the
    objective opens on first use and keeps until :meth:`close` or until it is collected.

    The simulated values of the last few points and Jacobians are kept, so a point that the
    optimiser returns to, and the Jacobian of :meth:`data_only` at a point this objective has
    differentiated, cost no simulation. This assumes what the sparse Jacobian already does:
    the simulator is a pure function of its inputs.
    """

    def __init__(
        self,
        specs: Sequence[ParameterSpec],
        observations: Sequence[Observation],
        library: Library,
        ctx: RunContext,
        *,
        include_prior: bool = True,
        simulator: Simulator | None = None,
        workers: int = 1,
    ) -> None:
        if not isinstance(ctx, RunContext):
            raise TypeError(f"ctx must be a RunContext, got {type(ctx).__name__}")
        if not isinstance(library, Library):
            raise TypeError(f"library must be a Library, got {type(library).__name__}")
        training_root(library)
        self.specs = tuple(specs)
        if not self.specs:
            raise ValueError("specs must not be empty")
        names = [s.name for s in self.specs]
        if len(set(names)) != len(names):
            raise ValueError("specs contain duplicate names")
        obs = []
        for o in observations:
            if not isinstance(o, Observation):
                raise TypeError(f"observations must be Observation, got {type(o).__name__}")
            for source in observation_sources(o):
                assert_trainable(source)
            if o.in_objective:
                obs.append(o)
        self.observations = tuple(obs)
        self.library = library
        self._memo = _MemoLibrary(library)
        self.ctx = ctx
        self.include_prior = bool(include_prior)
        self.simulator: Simulator = simulator if simulator is not None else SensitometerSimulator()
        if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
            raise ValueError(f"workers must be an integer >= 1, got {workers!r}")
        self.workers = workers
        self.lower, self.upper = theta_bounds(self.specs)
        self._prior = [
            i for i, s in enumerate(self.specs) if include_prior and math.isfinite(s.prior_tau)
        ]
        self._films = _penalty_films(self.specs) if include_prior else []
        self._tabular = [f for f in self._films if self._is_tabular(f)]
        scopes = [_parameter_scope(s.name) for s in self.specs]
        classes = _agent_classes(self.library)
        self._depends = [
            np.array([_reads(o, scope, classes) for o in self.observations], dtype=bool)
            for scope in scopes
        ]
        self._details: OrderedDict[bytes, ResidualDetail] = OrderedDict()
        self._sims = _Simulations()
        self._layout()

    # ---- layout ---------------------------------------------------------------------------

    def _is_tabular(self, film: str) -> bool:
        (layer,) = self.library.material(film).emulsion_layers
        return layer.grain.morphology == "tabular"

    def _layout(self) -> None:
        kinds, rows, labels = [], [], []
        sigma, sqrt_w = [], []
        for k, o in enumerate(self.observations):
            n = o.y.size
            kinds += ["data"] * n
            rows += [k] * n
            labels += [f"{o.kind}:{o.item_id}[{j}]" for j in range(n)]
            sigma.append(o.sigma)
            sqrt_w.append(np.sqrt(o.weight))
        for i in self._prior:
            kinds.append("prior")
            rows.append(-1)
            labels.append(f"prior:{self.specs[i].name}")
        for film in self._films:
            kinds.append("penalty")
            rows.append(-1)
            labels.append(f"penalty:A_550:{film}")
        for film in self._tabular:
            kinds.append("penalty")
            rows.append(-1)
            labels.append(f"penalty:d_50:{film}")
        self.row_kind = np.array(kinds, dtype=object).astype(str)
        self.row_observation = np.array(rows, dtype=np.int64)
        self.labels = tuple(labels)
        self.sigma = np.concatenate(sigma) if sigma else np.zeros(0)
        self.sqrt_weight = np.concatenate(sqrt_w) if sqrt_w else np.zeros(0)
        self.n_data = int(self.sigma.size)

    @property
    def n_effective(self) -> float:
        """Independent observations of spec D1 7.2 (sum over the objective observations)."""
        return float(sum(o.n_effective for o in self.observations))

    # ---- evaluation -----------------------------------------------------------------------

    def overlay(self, theta: np.ndarray) -> LibraryOverlay:
        """The library with the parameter values of ``theta``."""
        return LibraryOverlay(self._memo, from_theta(self.specs, np.asarray(theta, float)))

    def _simulate(self, theta: np.ndarray, which: Sequence[int]) -> list[np.ndarray]:
        if not which:
            return []
        lib = self.overlay(theta)
        ctx = dataclasses.replace(self.ctx, library=lib)
        subset = [self.observations[k] for k in which]
        sims = self.simulator(subset, ctx)
        if len(sims) != len(subset):
            raise ValueError(f"the simulator returned {len(sims)} arrays for {len(subset)}")
        out = []
        for o, s in zip(subset, sims, strict=True):
            arr = np.asarray(s, dtype=np.float64)
            if arr.shape != o.y.shape:
                raise ValueError(f"{o.item_id}: simulated shape {arr.shape} != {o.y.shape}")
            out.append(arr)
        return out

    def _assemble(self, theta: np.ndarray, sims: Sequence[np.ndarray]) -> ResidualDetail:
        theta = np.asarray(theta, dtype=np.float64)
        parts = []
        n_penalised = 0
        for o, s in zip(self.observations, sims, strict=True):
            r = np.sqrt(o.weight) * (s - o.y) / o.sigma
            bad = ~np.isfinite(r)
            if np.any(bad):
                n_penalised += int(np.sum(bad))
                r = np.where(bad, np.sqrt(o.weight) * PENALTY_DEVIATION / o.sigma, r)
            parts.append(r)
        for i in self._prior:
            s = self.specs[i]
            parts.append(np.array([(theta[i] - s.prior_mu) / s.prior_tau]))
        if self._films:
            lib = self.overlay(theta)
            for film in self._films:
                a550 = layer_absorptance_550(lib, film, self.ctx)
                parts.append(np.array([_one_sided(a550, A550_BOUNDS, A550_SCALE)]))
            for film in self._tabular:
                (layer,) = lib.material(film).emulsion_layers
                d50 = float(layer.grain.mean_diameter.value)
                parts.append(np.array([_one_sided(d50, D50_BOUNDS_UM, D50_SCALE_UM)]))
        values = np.concatenate(parts) if parts else np.zeros(0)
        if not np.all(np.isfinite(values)):
            bad = [self.labels[j] for j in np.flatnonzero(~np.isfinite(values))[:5]]
            raise FloatingPointError(f"non-finite prior or penalty rows: {bad}")
        return ResidualDetail(
            values=values,
            row_kind=self.row_kind,
            row_observation=self.row_observation,
            labels=self.labels,
            n_penalised=n_penalised,
            simulated=tuple(sims),
        )

    def evaluate(self, theta: np.ndarray) -> ResidualDetail:
        """Residuals at ``theta`` with their bookkeeping (kept for the last few points).

        Do not write into the arrays of the result: they are the cached ones.
        """
        theta = np.ascontiguousarray(theta, dtype=np.float64)
        if theta.shape != (len(self.specs),):
            raise ValueError(f"theta must have shape ({len(self.specs)},), got {theta.shape}")
        key = theta.tobytes()
        detail = _recall(self._details, key)
        if detail is None:
            sims = _recall(self._sims.points, key)
            if sims is None:
                everything = tuple(range(len(self.observations)))
                sims = tuple(self._simulate_requests([(theta, everything)])[0])
                self._sims.n_evaluations += 1
                _remember(self._sims.points, key, sims, _POINT_CACHE)
            detail = self._assemble(theta, sims)
            _remember(self._details, key, detail, _POINT_CACHE)
        return detail

    def __call__(self, theta: np.ndarray) -> np.ndarray:
        # A copy: scipy scales the residuals of a robust loss in place.
        return self.evaluate(theta).values.copy()

    def data_only(self) -> "Objective":
        """This objective without prior and penalty rows (spec D1 7.5).

        The twin shares the simulated values and the pool of this objective, so its residuals
        and Jacobian at a point this objective has already simulated cost nothing.
        """
        twin = Objective(
            self.specs,
            self.observations,
            self.library,
            self.ctx,
            include_prior=False,
            simulator=self.simulator,
            workers=self.workers,
        )
        twin._memo = self._memo
        twin._sims = self._sims
        return twin

    @property
    def n_evaluations(self) -> int:
        """Points simulated so far (cache hits not counted; shared with the twin)."""
        return self._sims.n_evaluations

    @property
    def n_jacobians(self) -> int:
        """Jacobians simulated so far (cache hits not counted; shared with the twin)."""
        return self._sims.n_jacobians

    def close(self) -> None:
        """Close the pool this objective opened for itself, if any."""
        pool, self._sims.pool = self._sims.pool, None
        if pool is not None:
            pool.close()

    # ---- pooled simulation ----------------------------------------------------------------

    def _groups(self, which: tuple[int, ...]) -> list[tuple[int, ...]]:
        """``which`` split into the simulator's groups (one group without ``groups``)."""
        found = self._sims.groups.get(which)
        if found is None:
            grouper = getattr(self.simulator, "groups", None)
            if grouper is None or not which:
                found = [which] if which else []
            else:
                parts = [list(part) for part in grouper([self.observations[k] for k in which])]
                if sorted(i for part in parts for i in part) != list(range(len(which))):
                    raise ValueError("the simulator's groups are not a partition of the call")
                found = [tuple(which[i] for i in part) for part in parts]
            self._sims.groups[which] = found
        return found

    def _static_cost(self, group: tuple[int, ...]) -> float:
        """Relative cost of a group before it has been timed (orders the first tasks only)."""
        kinds = {self.observations[k].kind for k in group}
        if kinds <= {"ph"}:
            return 1e-3 * len(group)
        if kinds <= _STRIP_KINDS:
            return 1.0
        if kinds == {"reciprocity"}:
            return 2.0 * len(group)  # one strip and one latent table per exposure time
        return float(len(group))

    def _payload(self) -> bytes:
        if self._sims.payload is None:
            state = Objective.__new__(Objective)
            state.__dict__.update(self.__dict__)
            state.workers = 1
            state._details = OrderedDict()
            state._sims = _Simulations()
            self._sims.payload = pickle.dumps(state, protocol=pickle.HIGHEST_PROTOCOL)
        return self._sims.payload

    def _own_pool(self) -> WorkerPool:
        pool = active_pool()
        if pool is None:
            if self._sims.pool is None or self._sims.pool.closed:
                self._sims.pool = WorkerPool(self.workers)
            pool = self._sims.pool
        return pool

    def _simulate_requests(
        self, requests: Sequence[tuple[np.ndarray, tuple[int, ...]]]
    ) -> list[list[np.ndarray]]:
        """Simulated values of each ``(theta, observation indices)`` request, in order.

        One worker: one simulator call per request, in this process. Otherwise one task per
        group of each request, queued longest first by the time the group took last time.
        """
        if self.workers <= 1:
            return [self._simulate(theta, which) for theta, which in requests]
        tasks = [(r, g) for r, (_, which) in enumerate(requests) for g in self._groups(which)]
        if not tasks:
            return [[] for _ in requests]
        seconds = self._sims.seconds
        order = _longest_first([seconds.get(g, self._static_cost(g)) for _, g in tasks])
        queued = [(requests[tasks[t][0]][0], tasks[t][1]) for t in order]
        results = self._own_pool().run(self._sims.token, self._payload, queued)
        found: list[dict[int, np.ndarray]] = [{} for _ in requests]
        for t, (values, took) in zip(order, results, strict=True):
            r, group = tasks[t]
            seconds[group] = took
            found[r].update(zip(group, values, strict=True))
        return [[found[r][k] for k in which] for r, (_, which) in enumerate(requests)]

    # ---- Jacobian -------------------------------------------------------------------------

    def _step(self, theta: np.ndarray, j: int) -> np.ndarray:
        h = DIFF_STEP if theta[j] + DIFF_STEP <= self.upper[j] else -DIFF_STEP
        moved = theta.copy()
        moved[j] = theta[j] + h
        return moved

    def jacobian(self, theta: np.ndarray, *, sparse: bool = True) -> np.ndarray:
        """Two-point Jacobian of :meth:`__call__` (spec D1 7.4), shape (rows, parameters)."""
        theta = np.ascontiguousarray(theta, dtype=np.float64)
        base = self.evaluate(theta)
        n = len(self.specs)
        moved = [self._step(theta, j) for j in range(n)]
        key = (theta.tobytes(), bool(sparse))
        sims = _recall(self._sims.columns, key)
        if sims is None:
            everything = tuple(range(len(self.observations)))
            which = [
                tuple(int(k) for k in np.flatnonzero(self._depends[j])) if sparse else everything
                for j in range(n)
            ]
            fresh = self._simulate_requests(list(zip(moved, which, strict=True)))
            sims = []
            for j in range(n):
                column = list(base.simulated)
                for k, values in zip(which[j], fresh[j], strict=True):
                    column[k] = values
                sims.append(column)
            self._sims.n_jacobians += 1
            _remember(self._sims.columns, key, sims, _COLUMN_CACHE)
        jac = np.empty((base.values.size, n))
        for j in range(n):
            r = self._assemble(moved[j], sims[j]).values
            jac[:, j] = (r - base.values) / (moved[j][j] - theta[j])
        return jac


# --------------------------------------------------------------------------------------
# Spec D1 10 interface
# --------------------------------------------------------------------------------------


def residuals_detail(
    theta: np.ndarray,
    specs: Sequence[ParameterSpec],
    observations: Sequence[Observation],
    library: Library,
    ctx: RunContext,
    *,
    include_prior: bool = True,
    simulator: Simulator | None = None,
) -> ResidualDetail:
    """:func:`residuals` with row kinds, labels, the penalty count and the simulated values."""
    objective = Objective(
        specs, observations, library, ctx, include_prior=include_prior, simulator=simulator
    )
    return objective.evaluate(theta)


def residuals(
    theta: np.ndarray,
    specs: Sequence[ParameterSpec],
    observations: Sequence[Observation],
    library: Library,
    ctx: RunContext,
    *,
    include_prior: bool = True,
    simulator: Simulator | None = None,
) -> np.ndarray:
    """Residual vector of spec D1 7.2 at the transformed parameters ``theta``.

    ``include_prior=True``: data rows, prior rows and the A_550 / d_50 penalty rows (fitting);
    ``False``: data rows only (spec D1 7.5). Always finite: a non-finite simulated value
    becomes the bounded penalty ``0.5 / sigma``. ``library`` must sit on a
    :class:`TrainingLibrary` (``LeakageError`` otherwise).
    """
    return residuals_detail(
        theta,
        specs,
        observations,
        library,
        ctx,
        include_prior=include_prior,
        simulator=simulator,
    ).values
