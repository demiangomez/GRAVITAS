"""Leave-one-out cross-validation (LOOCV) of the network adjustment (MATLAB gravitas_loocv).

For each absolute gravity (AG) station the network is adjusted without it. The adjusted gravity there is compared with
the measured one: residual = measured - estimated, uncertainty = sqrt(sigma_AG^2 + sigma_estimated^2), both in mGal.
"""

from __future__ import annotations

import csv
import math
from dataclasses import dataclass, field
from pathlib import Path

from .adjustment import Adjustment, check_values
from .errors import GravitasError


@dataclass
class FoldChange:
    """What is switched off only in the fold of one station. A pair is (line, gravimeter or '*', station)."""

    station: str
    lines_off: list[str] = field(default_factory=list)
    pairs_off: list[tuple[str, str, str]] = field(default_factory=list)


@dataclass
class FoldResult:
    station: str
    g_ag: float
    sigma_ag: float
    g_est: float
    sigma_est: float
    changes: str = "none"
    estimable: bool = True
    note: str = ""

    @property
    def residual(self) -> float:
        return self.g_ag - self.g_est

    @property
    def uncertainty(self) -> float:
        return math.sqrt(self.sigma_ag**2 + self.sigma_est**2)

    @property
    def within_95(self) -> bool:
        return self.estimable and abs(self.residual) <= 2 * self.uncertainty


def loocv(lines, stations, ag_stations, tested=None, fold_changes=(), progress=None) -> list[FoldResult]:
    """One result per tested AG station. progress(text) is called after each fold."""
    progress = progress or (lambda text: None)
    if len(ag_stations) < 2:
        raise GravitasError(
            "fewAG", "LOOCV needs at least two AG stations (one is left out, the others constrain the network)."
        )
    ag_names = [s.name for s in ag_stations]
    tested = list(tested or ag_names)
    unknown = sorted(set(tested) - set(ag_names))
    if unknown:
        raise GravitasError("unknownStation", f"Not AG stations of this adjustment: {', '.join(unknown)}")
    known = {s.name.lower() for s in stations}
    missing = [name for name in ag_names if name.lower() not in known]
    if missing:
        raise GravitasError(
            "agNotFound", f"AG station(s) not found among the stations of the project: {', '.join(missing)}."
        )
    wrong = sorted({c.station.lower() for c in fold_changes} - {name.lower() for name in tested})
    if wrong:
        raise GravitasError(
            "foldStation",
            f"Changes given for {', '.join(wrong)}, which is not one of the active AG stations ({', '.join(tested)}).",
        )
    if len(ag_stations) == 2:
        progress(
            "Note: with two AG stations both runs test the same gravity difference between them, so the LOOCV gives a "
            "single independent check."
        )

    check_values(ag_stations)  # no fold can be computed without them
    base = Adjustment(lines, stations)
    results = []
    for k, name in enumerate(tested, start=1):
        left_out = next(s for s in ag_stations if s.name == name)
        kept = [s for s in ag_stations if s.name != name]
        result = FoldResult(name, left_out.absolute_g, left_out.uncertainty, float("nan"), float("nan"))
        change = next((c for c in fold_changes if c.station.lower() == name.lower()), None)
        try:
            fold = base
            if change is not None:
                fold_lines, result.changes = _apply_changes(lines, change)
                fold = Adjustment(fold_lines, stations)
            adjusted = fold.invert(kept)
            index = next((i for i, s in enumerate(adjusted.stations) if s.name == name), None)
            if index is not None:
                result.g_est = float(adjusted.gravity[index])
                result.sigma_est = float(adjusted.gravity_sigma[index])
            if math.isnan(result.g_est):
                result.estimable = False
                result.note = "not estimable: no other active AG station is connected to this station by gravity lines"
        except GravitasError as problem:  # this fold is recorded and the others go on
            result.estimable = False
            result.note = f"not adjusted: {problem.message}"
        results.append(result)
        progress(
            f"LOOCV {k}/{len(tested)} {name:<6s} residual {result.residual:8.4f} mGal  "
            f"2 sigma {2 * result.uncertainty:7.4f} mGal  changes: {result.changes}"
        )
    return results


def _find_line(lines, name: str) -> int:
    """Line given by its file name (with or without extension) or by a line name that is unique."""
    name = name.removesuffix(".mat").removesuffix(".json")
    files = [line.file_name for line in lines]
    if name in files:
        return files.index(name)
    found = [k for k, line in enumerate(lines) if line.line_name == name]
    if len(found) > 1:
        raise GravitasError(
            "ambiguousLine",
            f"Gravity line name {name} matches {len(found)} lines; give the file name instead "
            f"({', '.join(files[k] for k in found)}).",
        )
    if not found:
        raise GravitasError("noLine", f"Gravity line {name} is not among the lines of the adjustment.")
    return found[0]


def _apply_changes(lines, change: FoldChange):
    """Lines of one fold; the changed ones are independent copies, so no change reaches another fold."""
    parts = []
    fold_lines = list(lines)
    if change.lines_off:
        off = {_find_line(lines, name) for name in change.lines_off}
        fold_lines = [line for k, line in enumerate(lines) if k not in off]
        parts.append("gravity lines off: " + ", ".join(change.lines_off))
    copied = set()
    for line_name, instrument, station_name in change.pairs_off:
        index = _find_line(fold_lines, line_name)
        if index not in copied:
            fold_lines[index] = fold_lines[index].deep_copy()
            copied.add(index)
        line = fold_lines[index]
        station = next((s for s in line.stations if s.name.lower() == station_name.lower()), None)
        if station is None:
            raise GravitasError("station", f"Station {station_name} is not in gravity line {line_name}.")
        instruments = [i for i in line.instruments if instrument == "*" or i.lower() == instrument.lower()]
        if not instruments:
            raise GravitasError(
                "instrument",
                f"Gravimeter {instrument} is not in gravity line {line_name} (gravimeters: {', '.join(line.instruments)}).",
            )
        for name in instruments:
            line.set_pair_active(name, station, False)
        parts.append(f"{station_name} off in {line_name} ({instrument})")
    return fold_lines, "; ".join(parts) or "none"


def read_fold_changes(path) -> list[FoldChange]:
    """Fold changes from a CSV file with the columns station,line,instrument,benchmark."""
    with open(Path(path), newline="", encoding="utf-8-sig") as stream:
        rows = [[cell.strip() for cell in row] for row in csv.reader(stream) if any(cell.strip() for cell in row)]
    header = [name.lower() for name in rows[0]] if rows else []
    required = ["station", "line", "instrument", "benchmark"]
    if not set(required) <= set(header):
        raise GravitasError("header", "The file must have the header: station,line,instrument,benchmark")
    changes: dict[str, FoldChange] = {}
    for row in rows[1:]:
        row = row + [""] * (len(header) - len(row))
        station, line, instrument, benchmark = (row[header.index(name)] for name in required)
        change = changes.setdefault(station.lower(), FoldChange(station.lower()))
        if not instrument:
            change.lines_off.append(line)
        elif not benchmark:
            raise GravitasError("benchmark", f"Station {station.lower()}: a row with an instrument needs a benchmark.")
        else:
            change.pairs_off.append((line, instrument, benchmark))
    return list(changes.values())
