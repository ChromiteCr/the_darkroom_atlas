"""Native bridge for the same C11 sources that ship in the offline worker."""

import ctypes as ct
from pathlib import Path

import numpy as np

from tools.check_phone_chemistry import D, vector
from tools.phone_film import MAX_STEP, PORTABLE, TOLERANCE, film_header
from tools.phone_model import native_build

SOURCES = ("chemistry.c", "strip.c")
STATISTICS = (
    "ph",
    "min_concentration",
    "max_proton_residual",
    "min_fraction",
    "max_fraction",
    "max_balance",
    "max_silver_error",
    "max_depletion",
    "max_curvature",
    "steps",
    "refinements",
    "discontinuities",
    "iterations",
    "ionic",
    "charge",
    "ionic_residual",
)
COLUMNS = ("density", "silver", "halide", "dissolved", "physical")
ERRORS = (
    "OK",
    "invalid input",
    "no developing agent",
    "unsupported process",
    "outside range",
    "equilibrium failed",
    "finite supply exhausted",
    "balance failed",
    "unresolved",
)


class Result(ct.Structure):
    _fields_ = [
        *((name, D * 36) for name in COLUMNS),
        ("bulk", D * 8),
        ("residual", D * 8),
        *((name, D) for name in STATISTICS),
    ]

    def validate(self):
        values = np.frombuffer(self, dtype=np.float64)
        if len(values) != 212 or not np.isfinite(values).all():
            raise ValueError("invalid output")
        if (
            min(self.min_concentration, self.min_fraction, *self.bulk[:7]) < 0
            or self.max_fraction > 1
        ):
            raise ValueError("invalid concentration or grain")
        if (
            self.max_proton_residual > 4e-13
            or abs(self.charge) >= 1e-9
            or abs(self.ionic_residual) >= 1e-6
            or self.max_balance > 1e-7
            or self.max_silver_error > 1e-12
        ):
            raise ValueError("invalid conservation residual")
        if np.any(np.diff(np.roll(self.density, 1)) < 0):
            raise ValueError("reversing strip")


class Native:
    def __init__(self, directory: Path, solver, mesh=PORTABLE, *, frozen=None):
        directory.mkdir(parents=True, exist_ok=True)
        header, self.metadata = film_header(solver, mesh, frozen=frozen)
        (directory / "film.h").write_text(header)
        lib = ct.CDLL(str(native_build(directory, solver, sources=SOURCES).resolve()))
        self.lib = lib
        lib.strip_size.restype = ct.c_size_t
        lib.strip_solve.argtypes = [
            ct.c_void_p,
            ct.c_size_t,
            ct.POINTER(D),
            ct.c_int,
            D,
            ct.c_int,
            D,
            D,
            ct.POINTER(Result),
        ]
        lib.strip_solve.restype = ct.c_int
        self.size = lib.strip_size()
        self.memory = ct.create_string_buffer(self.size)

    def solve(self, amounts, seconds=480, max_step=MAX_STEP, tolerance=TOLERANCE):
        out = Result()
        g = vector(amounts)
        code = self.lib.strip_solve(
            self.memory, self.size, g, len(g), 20, seconds, max_step, tolerance, out
        )
        if code:
            raise ValueError(ERRORS[code])
        out.validate()
        return out
