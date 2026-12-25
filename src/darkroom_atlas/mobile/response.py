"""D1.5e. Build physical strip responses on the host for a small offline viewer.

The grid fixes film, exposure spectrum, tank, agitation, temperature, four exact
development times and calibration profile. Only metol and hydroquinone vary on
its two continuous axes. Each different composition outside those axes needs a
new simulation. No measured or held-out densities enter these calculations.
"""

import hashlib
import json
from collections import OrderedDict
from dataclasses import replace
from importlib.metadata import version
from pathlib import Path

import numpy as np

from darkroom_atlas.calibrate.parameters import LibraryOverlay
from darkroom_atlas.chemistry.editor import DeveloperEditor, IngredientEdit
from darkroom_atlas.data.library import Library
from darkroom_atlas.data.models import Agitation, Tank
from darkroom_atlas.develop.step import PROFILE_SCHEDULES
from darkroom_atlas.mobile.integrity import envelope, solver_hash
from darkroom_atlas.pipeline import RunContext
from darkroom_atlas.readout.densitometer import density_frame
from darkroom_atlas.readout.products import scan_product
from darkroom_atlas.validate import sensitometer as sen
from darkroom_atlas.validate.conditions import Condition
from darkroom_atlas.validate.splits import TrainingLibrary

METOL = "metol-sulfate"
HQ = "hydroquinone"
TIMES = (360, 480, 600, 720)
TABLE = Path(__file__).with_name("trix.json")
INTERPOLATION = "logH-pchip-linear-fog-v1"


def exposure_hash(ev, es) -> str:
    """Hash the actual consumed arrays, including dimensions and every binary64 bit."""
    optical = hashlib.sha256()
    for array in (ev, es):
        optical.update(str(array.shape).encode())
        optical.update(np.asarray(array, dtype="<f8").tobytes())
    return optical.hexdigest()


def read_optics(table, config, shape):
    """Reuse a frozen *input* only under its complete generating configuration."""
    if any(table.get(k) != v for k, v in config.items()):
        return None
    pair = table.get("optics")
    if not isinstance(pair, list) or len(pair) != 2:
        raise ValueError("missing frozen exposure inputs")
    arrays = tuple(np.asarray(values, dtype=np.float64) for values in pair)
    for a in arrays:
        if a.shape != shape or not np.isfinite(a).all() or (a < 0).any() or a[-1].any():
            raise ValueError("invalid frozen exposure inputs")
        a.flags.writeable = False
    if exposure_hash(*arrays) != table.get("exposureHash"):
        raise ValueError("frozen exposure checksum mismatch")
    return arrays


CONDITION = Condition(
    material_id="kodak/tri-x-400",
    film_format="135",
    developer="d-76",
    dilution="stock",
    temperature_c=20.0,
    agitation=Agitation(method="lift", initial_s=22.5, interval_s=60, duration_s=7.5),
    times_s=TIMES,
    tank=Tank(
        volume_ml=3785,
        film_area_cm2=36,
        image_area_fraction={"value": 1, "unit": "1", "source": "assumed"},
    ),
    source="kodak/tri-x-400/char-35mm-d76-08min.csv",
)


class _Edited(LibraryOverlay):
    def __init__(self, base, bath):
        super().__init__(base, {})
        self._edited = bath

    def bath(self, id):
        return self._edited if id == self._edited.id else super().bath(id)


class StripSolver:
    """Keep optical exposures and the last eight exact strip solves per model.

    Use a new instance for a different library, parameter set or exposure geometry.
    This cache is deliberately local to one solver. It has no shared disk entries.
    """

    def __init__(
        self, library: Library, start: Path | None = None, *, native_exposure: bool = False
    ):
        raw = start.read_bytes() if start else b""
        self.start_hash = hashlib.sha256(raw).hexdigest() if start else None
        self.library = LibraryOverlay(
            TrainingLibrary(library), json.loads(raw)["values"] if start else {}
        )
        self.editor = DeveloperEditor(self.library, CONDITION.developer)
        ctx = RunContext(self.library, profile="calibration", workers=1)
        self.film = sen._film(CONDITION, ctx)
        self.log_h = sen.wedge_log_h()
        self.base = self.film.material.base_density(CONDITION.film_format)
        # The build ships its actual, recipe-independent optical inputs. No local
        # result is rounded to them, and the desktop D1 calculation is unchanged.
        inputs = None
        if not native_exposure and TABLE.is_file():
            inputs = read_optics(
                json.loads(TABLE.read_bytes()),
                self._configuration(),
                (len(self.log_h) + 1, self.film.response.n_z),
            )
        self.exposure_source = "frozen" if inputs is not None else "native"
        if inputs is None:
            unit = sen.photons_per_lux_s(CONDITION.illuminant, ctx.grid)
            inputs = sen._column_exposures(self.film, unit, self.log_h, zero=True)
        self.ev, self.es = inputs
        self._responses: OrderedDict[str, str] = OrderedDict()

    def clear_responses(self):
        """Discard cached strips without reconstructing the optical model."""
        self._responses.clear()

    def metadata(self):
        return {**self._configuration(), "exposureHash": exposure_hash(self.ev, self.es)}

    def _configuration(self):
        # Only the consumed stock, chemistry and film inputs. No reference library.
        inputs = [
            self.film.material,
            self.editor.parent,
            self.editor.kfile,
            *(sp for _, sp in sorted(self.editor.species.items())),
            *(self.library.bath(name) for _, name, _ in sen.POST_STEPS),
        ]
        digest = hashlib.sha256()
        for model in inputs:
            digest.update(model.model_dump_json().encode())
        return {
            "version": 2,
            "interpolation": INTERPOLATION,
            "precision": "binary64",
            "numerics": {name: version(name) for name in ("numpy", "scipy", "colour-science")},
            "solverHash": solver_hash(),
            "schedule": list(PROFILE_SCHEDULES["calibration"]),
            "tank": CONDITION.tank.model_dump(mode="json"),
            "readout": "D50 scan density",
            "units": "g/L",
            "status": "experimental",
            "film": CONDITION.material_id,
            "format": CONDITION.film_format,
            "times": list(TIMES),
            "logH": self.log_h.tolist(),
            "base": self.base,
            "startHash": self.start_hash,
            "inputHash": digest.hexdigest(),
            "temperature": CONDITION.temperature_c,
            "profile": "calibration",
            "dilution": CONDITION.dilution,
            "agitation": CONDITION.agitation.model_dump(mode="json"),
            "volumeML": CONDITION.tank.volume_ml,
            "exposureSeconds": CONDITION.exposure_time_s,
            "illuminant": CONDITION.illuminant,
        }

    def response(self, edits: list[IngredientEdit]) -> dict:
        """Bind a direct solve to its own recipe, process and model."""
        curve = self.solve(edits)
        return envelope(
            {
                **self.metadata(),
                **compact(curve),
                "pH": curve["pH"],
                "warning": "Experimental strip response. Mixture solubility is unverified.",
            }
        )

    def solve(self, edits: list[IngredientEdit]) -> dict:
        prepared = self.editor.prepare(edits, volume_l=CONDITION.tank.volume_ml / 1000)
        # Use the complete resolved recipe, never a parent ID or an output
        # manifest. Include actual spectral exposure arrays and solver settings.
        digest = hashlib.sha256()
        digest.update(json.dumps(self.metadata(), sort_keys=True, allow_nan=False).encode())
        digest.update(prepared.recipe.model_dump_json().encode())
        key = digest.hexdigest()
        if key in self._responses:
            self._responses.move_to_end(key)
            return json.loads(self._responses[key])

        lib = _Edited(self.library, prepared.bath)
        condition = replace(CONDITION, developer=prepared.bath.id)
        ctx = RunContext(lib, profile="calibration", workers=1)
        states = sen._developed(self.film, condition, ctx, self.ev, self.es, TIMES)
        visual = np.stack([sen._read(state)[0] for state in states])
        scan = np.stack([density_frame(s, scan_product(s.grid))[0][0] for s in states])
        for d in (visual, scan):
            if not np.isfinite(d).all() or (d < 0).any():
                raise ValueError("nonphysical or nonfinite density in the strip")
        result = {
            "amounts": prepared.amounts,
            "pH": prepared.solution.ph,
            "density": visual[:, :-1].tolist(),
            "fog": visual[:, -1].tolist(),
            "scan": scan[:, :-1].tolist(),
            "scan_fog": scan[:, -1].tolist(),
        }
        # Keep a private value copy. Mutating an exported record must never
        # change a later edit, including the first cache hit after a fresh solve.
        self._responses[key] = json.dumps(result, allow_nan=False)
        if len(self._responses) > 8:
            self._responses.popitem(last=False)
        return result


def grid_points():
    """25 knots first, then 16 independent midpoints for testing only."""
    for parity in (0, 1):
        for i in range(parity, 9, 2):
            for j in range(parity, 9, 2):
                yield (
                    i,
                    j,
                    [
                        IngredientEdit(species=METOL, amount=1.5 + i / 8),
                        IngredientEdit(species=HQ, amount=4 + j / 4),
                    ],
                )


def variants():
    """Direct simulations outside the continuous two-dimensional grid."""
    return {
        "off": [IngredientEdit(species=HQ, amount=0)],
        "off-m": [IngredientEdit(species=METOL, amount=0)],
        "kbr": [IngredientEdit(species="potassium-bromide", amount=0.2)],
    }


def cubic_weights(position: float) -> np.ndarray:
    """Local Lagrange weights for the enclosing four of five equidistant knots."""
    if not 0 <= position <= 4:
        raise ValueError("outside the grid, solve the edited recipe directly")
    start = 0 if position < 2 else 1
    result = np.zeros(5)
    nodes = range(start, start + 4)
    for j in nodes:
        result[j] = np.prod([(position - k) / (j - k) for k in nodes if j != k])
    return result


def _speed(density: np.ndarray, log_h: np.ndarray) -> np.ndarray:
    # Log exposure at 0.10 D above fog. Never extrapolate a missing threshold.
    if np.any(np.diff(density, axis=-1) < 0):
        raise ValueError("curve reverses within the tested wedge")
    values = np.array(
        [
            np.interp(0.1, row[1:] - row[0], log_h, left=np.nan, right=np.nan)
            for row in density.reshape(-1, density.shape[-1])
        ]
    )
    if not np.isfinite(values).all():
        raise ValueError("wedge did not bracket the speed point")
    return values


def evaluate_grid(rows: dict, log_h: np.ndarray, *, scan: bool = False) -> dict:
    """Score the 16 midpoints as a separate set. Never fit them as knots."""
    if set(rows) != {(i, j) for i, j, _ in grid_points()}:
        raise ValueError("expected 25 knots and 16 independent midpoints")
    key, fog = ("scan", "scan_fog") if scan else ("density", "fog")

    def group(start):
        axis = range(start, 9, 2)
        cube = np.array(
            [[np.column_stack((rows[i, j][fog], rows[i, j][key])) for j in axis] for i in axis]
        )
        if cube.shape != (len(axis), len(axis), 4, 36) or not np.isfinite(cube).all():
            raise ValueError("invalid wedge")
        return cube

    knots, direct = group(0), group(1)
    weights = np.array([cubic_weights(i + 0.5) for i in range(4)])
    interp = np.einsum("ijtk,pi,qj->pqtk", knots, weights, weights)
    error = interp - direct
    return {
        "max_density_error": float(np.max(abs(error[..., 1:]))),
        "max_fog_error": float(np.max(abs(error[..., 0]))),
        "max_speed_error_log_h": float(np.max(abs(_speed(interp, log_h) - _speed(direct, log_h)))),
        "max_slope_error": float(np.max(abs(np.diff(error[..., 1:]) / np.diff(log_h)))),
        "min_density_step": float(np.diff(interp, axis=-1).min()),
        "max_unclipped_scan_error_pct": float(100 * np.max(abs(10 ** (error / 0.56) - 1)))
        if scan
        else None,
    }


def compact(row):
    """Only the D50 scan product is used for positive images. Keep fog separate."""
    return {
        "amounts": row["amounts"],
        "curves": [[fog, *curve] for fog, curve in zip(row["scan_fog"], row["scan"], strict=True)],
    }


def bundle(solver: StripSolver, rows: dict, extra: dict) -> dict:
    """Create a portable response table. Exclude midpoint curves from the viewer."""
    diagnostics = {
        "visual": evaluate_grid(rows, solver.log_h),
        "scan": evaluate_grid(rows, solver.log_h, scan=True),
    }
    if diagnostics["scan"]["max_unclipped_scan_error_pct"] >= 1:
        raise ValueError("interpolation alone exceeds the proposed reduction allowance")
    even = range(0, 9, 2)
    return {
        **solver.metadata(),
        "optics": [solver.ev.tolist(), solver.es.tolist()],
        "validation": diagnostics,
        "grid": [[compact(rows[i, j])["curves"] for j in even] for i in even],
        "stock": rows[4, 4]["amounts"],
        "variants": {key: compact(extra[key]) for key in variants()},
    }
