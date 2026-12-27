"""Write a calibration's results back into the data files (spec D1 7.8, 7.3 stage F, 5.7).

:func:`write_back` rewrites, in place, the inline quantity of every parameter of a
:class:`~darkroom_atlas.data.models.CalibrationRecord` and saves the record as
``calibration/<run_id>.yaml``. Only the quantity's own text span is replaced (located with
``yaml.compose``), so comments and layout of the data files survive.

* identifiable and not prior dominated: ``source: fitted``, the value, a ``fit`` record
  (spec D1 5.1) and, for a linear transform only, ``uncertainty`` = one standard deviation in
  the own unit (a log or logit parameter keeps its sigma in ``fit.sigma_transformed``);
* otherwise ``source: assumed``, the stage E value and a note naming the run (7.3 stage F).

Calibration-only parameters are not written (7.1): ``delta_cc`` is dropped; ``s_abs`` is
folded into ``alpha0`` and every dye ``amplitude`` of its film (value, uncertainty and
interval times ``10**s_abs``); a tabular film's aspect ratio is written as
``grain.mean_diameter = AR * grain.thickness`` (the written thickness), with the AR's fit
record (interval times ``t_g``; a log sigma is unchanged by the constant factor, a linear one is
scaled with it, as for ``s_abs``). A derived value may leave its file box (the T-Max d_50 box [0.6, 1.5] um is a one-sided
penalty, not a hard bound; amplitudes scaled by ``s_abs`` may exceed 0.1): the bounds are then
widened to include it and the note says so. Every rewritten file is reloaded and checked
before the function returns; on failure all files are restored.
"""

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml

from darkroom_atlas.calibrate.parameters import CALIBRATION_PREFIX, KINETICS_FILE_ID
from darkroom_atlas.data.library import DataError, Library
from darkroom_atlas.data.models import CalibrationRecord, ParameterResult

__all__ = ["unwritten_parameters", "write_back"]

_CALIBRATION_DIR = "calibration"
_S_ABS = "s_abs"
_ASPECT_RATIO = "aspect_ratio"


@dataclass(frozen=True)
class _Edit:
    name: str
    tokens: tuple[str | int, ...]
    result: ParameterResult
    value: float
    scale: float = 1.0  # factor on value, uncertainty, interval (and a linear sigma)
    derived: str = ""  # note for a derived value


# --------------------------------------------------------------------------------------
# Locating a quantity in a data file
# --------------------------------------------------------------------------------------


def _file_of(library: Library, name: str) -> tuple[str, str | None, Path, str]:
    """``(kind, id, path, field path)`` of data parameter ``name``."""
    file_id, _, field = name.partition(":")
    if not field:
        raise ValueError(f"unknown parameter {name!r}")
    if file_id == KINETICS_FILE_ID:
        return "kinetics", None, library.root / "chemistry" / "kinetics.yaml", field
    head, _, rest = file_id.partition("/")
    kind = {"films": "material", "papers": "material", "developers": "bath", "baths": "bath"}
    if head not in kind:
        raise ValueError(f"unknown parameter {name!r}: unknown file id {file_id!r}")
    return kind[head], rest, library.path_of(kind[head], rest), field


def _tokens(kind: str, field: str) -> tuple[str | int, ...]:
    out: list[str | int] = ["layers"] if kind == "material" else []
    for part in field.split("."):
        head, *indices = part.replace("]", "").split("[")
        out.append(head)
        out.extend(int(i) for i in indices)
    return tuple(out)


def _scalar(node: yaml.Node) -> Any:
    return node.value if isinstance(node, yaml.ScalarNode) else None


def _item_id(node: yaml.Node) -> str | None:
    if not isinstance(node, yaml.MappingNode):
        return None
    for key, value in node.value:
        if _scalar(key) in ("id", "species"):
            return _scalar(value)
    return None


def _find(node: yaml.Node, tokens: Sequence[str | int], where: str) -> yaml.Node:
    i = 0
    while i < len(tokens):
        token = tokens[i]
        if isinstance(node, yaml.MappingNode):
            keys = {_scalar(k): v for k, v in node.value}
            for stop in range(len(tokens), i, -1):
                if all(isinstance(t, str) for t in tokens[i:stop]):
                    joined = ".".join(str(t) for t in tokens[i:stop])
                    if joined in keys:
                        node, i = keys[joined], stop
                        break
            else:
                raise DataError(f"{where}: no field {token!r}")
        elif isinstance(node, yaml.SequenceNode):
            if isinstance(token, int):
                node, i = node.value[token], i + 1
            else:
                match = [n for n in node.value if _item_id(n) == token]
                if len(match) != 1:
                    raise DataError(f"{where}: no single list item {token!r}")
                node, i = match[0], i + 1
        else:
            raise DataError(f"{where}: the path goes past a value at {token!r}")
    if not isinstance(node, yaml.MappingNode):
        raise DataError(f"{where}: not a quantity mapping")
    return node


# --------------------------------------------------------------------------------------
# New quantity text
# --------------------------------------------------------------------------------------


def _quantity(old: Mapping[str, Any], edit: _Edit, record: CalibrationRecord) -> dict[str, Any]:
    r = edit.result
    fitted = r.identifiable and not r.prior_dominated
    q = {k: v for k, v in old.items() if k not in ("fit",)}
    value = edit.value
    if old.get("prior") == "normal" and "prior_mean" not in old and "uncertainty" in old:
        # Keep the prior: value and uncertainty become the fitted ones below.
        q["prior_mean"] = float(old["value"])
        q["prior_sd"] = float(old["uncertainty"])
    q["value"] = float(value)
    notes = []
    if fitted:
        q["source"] = "fitted"
        # A constant factor scales a linear sigma; a log sigma is unchanged by it.
        sigma_t = (
            r.sigma_transformed * edit.scale if r.transform == "linear" else r.sigma_transformed
        )
        if r.transform == "linear":
            q["uncertainty"] = float(abs(sigma_t))
        else:
            q.pop("uncertainty", None)
        interval = None
        if r.interval is not None:
            interval = [float(r.interval[0] * edit.scale), float(r.interval[1] * edit.scale)]
        fit = {
            "run_id": record.run_id,
            "model_version": record.model_version,
            "training_set_sha256": record.training_set_sha256,
            "method": r.method,
            "transform": r.transform,
            "sigma_transformed": float(sigma_t),
            "interval": interval,
            "at_bound": r.at_bound,
            "identifiable": r.identifiable,
        }
        if interval is None:
            del fit["interval"]
        q["fit"] = fit
        notes.append(f"fitted in calibration {record.run_id} (spec D1 7.8)")
    else:
        q["source"] = "assumed"
        reasons = [("not identifiable", not r.identifiable), ("prior dominated", r.prior_dominated)]
        why = " and ".join(text for text, applies in reasons if applies)
        notes.append(
            f"{why} in calibration {record.run_id}; fixed at the stage E value {value!r} "
            "(spec D1 7.3 stage F)"
        )
    if edit.derived:
        notes.append(edit.derived)
    bounds = old.get("bounds")
    if bounds is not None and edit.derived:  # only a derived value may leave its box
        lo, hi = float(bounds[0]), float(bounds[1])
        if not lo <= value <= hi:
            lo, hi = min(lo, value), max(hi, value)
            q["bounds"] = [float(lo), float(hi)]
            notes.append(
                f"bounds widened from [{bounds[0]}, {bounds[1]}] to include the derived value "
                "(spec D1 7.1: a one-sided penalty, not a hard bound)"
            )
    q["note"] = "; ".join(notes)
    order = (
        "value",
        "unit",
        "source",
        "ref",
        "uncertainty",
        "bounds",
        "prior",
        "prior_mean",
        "prior_sd",
        "fit",
        "note",
    )
    out = {k: q[k] for k in order if k in q}
    out.update({k: v for k, v in q.items() if k not in out})
    return out


def _flow(mapping: Mapping[str, Any]) -> str:
    text = yaml.safe_dump(
        dict(mapping), default_flow_style=True, sort_keys=False, width=1_000_000
    ).strip()
    if text.endswith("..."):  # pragma: no cover - only for a bare scalar
        text = text[:-3].strip()
    return text


# --------------------------------------------------------------------------------------
# Edits per file
# --------------------------------------------------------------------------------------


def _split(record: CalibrationRecord) -> tuple[list[ParameterResult], dict[str, ParameterResult]]:
    data, calibration = [], {}
    for r in record.parameters:
        if r.name.startswith(CALIBRATION_PREFIX):
            calibration[r.name[len(CALIBRATION_PREFIX) :]] = r
        else:
            data.append(r)
    return data, calibration


def _emulsion_prefix(library: Library, film: str) -> str:
    material = library.material(film)
    layers = [layer for layer in material.emulsion_layers if layer.grain is not None]
    if len(layers) != 1:
        raise DataError(f"{library.path_of('material', film)}: expected one emulsion layer")
    return f"films/{film}:{layers[0].id}"


def _plan(record: CalibrationRecord, library: Library) -> dict[Path, list[_Edit]]:
    data, calibration = _split(record)
    by_name = {r.name: r for r in data}
    edits: dict[Path, list[_Edit]] = {}

    def add(name: str, result: ParameterResult, value: float, **extra: Any) -> None:
        kind, _, path, field = _file_of(library, name)
        edits.setdefault(path, []).append(
            _Edit(name, _tokens(kind, field), result, float(value), **extra)
        )

    scales: dict[str, tuple[float, float, str]] = {}  # emulsion prefix -> (factor, s_abs, film)
    for key, r in calibration.items():
        film, _, param = key.rpartition("/")
        if param == _S_ABS and film:
            scales[_emulsion_prefix(library, film)] = (10.0**r.value, r.value, film)
    for r in data:
        prefix = r.name.rpartition(".optics.")[0]
        scaled = prefix in scales and (
            r.name.endswith(".optics.intrinsic_absorption.alpha0") or r.name.endswith(".amplitude")
        )
        if scaled:
            factor, s_abs, _ = scales[prefix]
            add(
                r.name,
                r,
                r.value * factor,
                scale=factor,
                derived=f"s_abs = {s_abs!r} folded in (spec D1 7.1)",
            )
        else:
            add(r.name, r, r.value)
    # s_abs also scales the absorption values that this record did not fit (stage B not run).
    for prefix, (factor, s_abs, film) in scales.items():
        s_abs_result = calibration[f"{film}/{_S_ABS}"]
        (emulsion,) = [la for la in library.material(film).emulsion_layers if la.grain is not None]
        names = [f"{prefix}.optics.intrinsic_absorption.alpha0"]
        names += [
            f"{prefix}.optics.dye_bands[{j}].amplitude"
            for j in range(len(emulsion.optics.dye_bands))
        ]
        for name in names:
            if name in by_name:
                continue
            kind, _, path, field = _file_of(library, name)
            edits.setdefault(path, []).append(
                _Edit(
                    name,
                    _tokens(kind, field),
                    s_abs_result,
                    math.nan,  # filled from the file value in _apply
                    scale=factor,
                    derived=f"s_abs = {s_abs!r} folded in (spec D1 7.1)",
                )
            )
    for key, r in calibration.items():
        film, _, param = key.rpartition("/")
        if param != _ASPECT_RATIO or not film:
            continue
        prefix = _emulsion_prefix(library, film)
        thickness_name = f"{prefix}.grain.thickness"
        if thickness_name in by_name:
            thickness = by_name[thickness_name].value
        else:
            (emulsion,) = [
                la for la in library.material(film).emulsion_layers if la.grain is not None
            ]
            thickness = float(emulsion.grain.thickness.value)
        add(
            f"{prefix}.grain.mean_diameter",
            r,
            r.value * thickness,
            scale=thickness,  # the AR interval (and a linear sigma) in um
            derived=(
                f"derived: AR * t_g = {r.value!r} * {thickness!r} um, AR from calibration "
                f"{record.run_id} (spec D1 7.1)"
            ),
        )
    return edits


def unwritten_parameters(record: CalibrationRecord, library: Library) -> list[str]:
    """Compare the effective quantities produced by the same plan as write-back."""
    from darkroom_atlas.calibrate.parameters import _quantity as read_quantity

    missing = []
    for edits in _plan(record, library).values():
        for edit in edits:
            value, _, _ = read_quantity(library, edit.name)
            expected = edit.value
            if math.isnan(expected):
                # When B was skipped the record lacks the original absorption.
                # Preserve that scalar on write-back to verify the fold later.
                if edit.scale == 1.0:
                    continue
                prefix = _fold_prefix(edit, record)
                note = value.note or ""
                try:
                    if not note.startswith(prefix):
                        raise ValueError
                    original = float(note[len(prefix) :].split(";", 1)[0])
                    expected = original * edit.scale
                except ValueError:
                    missing.append(edit.name)
                    continue
            if not math.isclose(float(value.value), expected, rel_tol=1e-9, abs_tol=1e-12):
                missing.append(edit.name)
    return missing


def _fold_prefix(edit: _Edit, record: CalibrationRecord) -> str:
    return f"{edit.derived} by calibration {record.run_id} from "


def _apply(text: str, edits: Sequence[_Edit], record: CalibrationRecord, where: Path) -> str:
    tree = yaml.compose(text, Loader=yaml.SafeLoader)
    spans = []
    for edit in edits:
        node = _find(tree, edit.tokens, str(where))
        old = yaml.safe_load(text[node.start_mark.index : node.end_mark.index])
        if not isinstance(old, dict) or "value" not in old:
            raise DataError(f"{where}: {edit.tokens}: not an inline quantity")
        if math.isnan(edit.value):  # an s_abs fold of a value the record did not fit
            # A legacy fold without a saved original cannot be verified. Refuse
            # to multiply it again even if another parameter has since drifted.
            marker = f"{edit.derived} by calibration {record.run_id}"
            note = (old.get("note") or "").split(";", 1)[0]
            if note == marker or note.startswith(marker + " from "):
                raise DataError(f"{where}: {edit.name} already scaled by {record.run_id}")
            new = dict(old)
            new["value"] = float(old["value"]) * edit.scale
            if new.get("uncertainty") is not None:
                new["uncertainty"] = float(old["uncertainty"]) * edit.scale
            new["note"] = "; ".join(
                n
                for n in (_fold_prefix(edit, record) + repr(float(old["value"])), old.get("note"))
                if n
            )
            value = new["value"]
            bounds = old.get("bounds")
            if bounds is not None and not float(bounds[0]) <= value <= float(bounds[1]):
                new["bounds"] = [min(float(bounds[0]), value), max(float(bounds[1]), value)]
                new["note"] += "; bounds widened to include the folded value (spec D1 7.1)"
        else:
            new = _quantity(old, edit, record)
        spans.append((node.start_mark.index, node.end_mark.index, _flow(new)))
    spans.sort(reverse=True)
    for (start, end, _), (next_start, next_end, _) in zip(spans[1:], spans, strict=False):
        if end > next_start:  # pragma: no cover - two names for one quantity
            raise DataError(f"{where}: two parameters write the same quantity")
    for start, end, new_text in spans:
        text = text[:start] + new_text + text[end:]
    return text


def write_back(record: CalibrationRecord, library_root: Path) -> list[Path]:
    """Write ``record``'s parameters into the data files under ``library_root`` and save the
    record as ``calibration/<run_id>.yaml`` (spec D1 7.8). Returns the written paths.

    If a written file does not load back, every file is restored to its text from before the
    call (a record file that did not exist is removed) and the error is raised."""
    if not isinstance(record, CalibrationRecord):
        raise TypeError(f"record must be a CalibrationRecord, got {type(record).__name__}")
    root = Path(library_root)
    library = Library(root)
    target = root / _CALIBRATION_DIR / f"{record.run_id}.yaml"
    plan = _plan(record, library)
    originals = {path: path.read_text(encoding="utf-8") for path in plan}
    new_texts = {path: _apply(originals[path], plan[path], record, path) for path in sorted(plan)}
    if target.is_file():
        # Written by ``atlas calibrate`` and the only copy of the run: a failure below puts
        # it back, it is never deleted.
        originals[target] = target.read_text(encoding="utf-8")
    record_text = yaml.safe_dump(
        record.model_dump(mode="json"), sort_keys=False, allow_unicode=False, width=100
    )
    written: list[Path] = []
    try:
        for path, text in new_texts.items():
            path.write_text(text, encoding="utf-8")
            written.append(path)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(record_text, encoding="utf-8")
        written.append(target)
        check = Library(root)
        for path in new_texts:
            _reload(check, root, path)
        check.calibration_record(record.run_id)
    except Exception:
        for path in written:
            if path in originals:
                path.write_text(originals[path], encoding="utf-8")
            else:
                path.unlink(missing_ok=True)
        raise
    return written


def _reload(library: Library, root: Path, path: Path) -> None:
    rel = path.relative_to(root)
    if rel.as_posix() == "chemistry/kinetics.yaml":
        library.kinetics()
        return
    head = rel.parts[0]
    ident = rel.with_suffix("").relative_to(head).as_posix()
    if head in ("films", "papers"):
        library.material(ident)
    else:
        library.bath(ident)
