"""Reader of the projects of the MATLAB version (database.mat, instruments/*.mat and lines/*.mat). Read only."""

from __future__ import annotations

from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np

from ..core.errors import GravitasError
from ..core.line import GravityLine
from ..core.observation import Direction, Observation
from ..core.station import Station


def _load(path: Path) -> dict:
    try:
        from matio import load_from_mat
    except ImportError as problem:
        raise GravitasError(
            "matio",
            "The package mat-io is needed to open projects of the MATLAB version. Close GRAVITAS and type "
            'in the window where you type gravitas: pip install "gravitas-adjust[matlab]"'
            '\n\nIf you installed GRAVITAS with uv, type: uv tool install --python 3.13 "gravitas-adjust[matlab]"',
        ) from problem
    try:
        return load_from_mat(str(path))
    except Exception as problem:
        raise GravitasError("unreadable", f"{path.name}: the file cannot be read ({problem})") from problem


def _properties(value) -> dict:
    """Properties of a MATLAB object, also when it comes inside a 1 x 1 array."""
    while isinstance(value, np.ndarray) and value.size == 1:
        value = value.flat[0]
    return value.properties


def _objects(value) -> list:
    if value is None:
        return []
    if isinstance(value, np.ndarray):
        return [v for v in value.ravel(order="F")]
    return [value]


def _number(value):
    """Number, or None for an empty value."""
    array = np.asarray(value)
    return None if array.size == 0 else float(array.ravel()[0])


def _text(value) -> str:
    array = np.asarray(value)
    if array.size == 0:
        return ""
    return str(array.ravel()[0])


def _cells(value) -> list:
    return [v for v in np.asarray(value, dtype=object).ravel(order="F")]


class _Objects:
    """Stations already converted; the same MATLAB object always gives the same Python object."""

    def __init__(self):
        self.stations: dict[int, Station] = {}
        self.sources: list = []  # keeps the sources alive, so that their ids stay unique

    def station(self, source) -> Station:
        properties = _properties(source)
        key = id(properties)
        if key not in self.stations:
            self.sources.append(properties)
            self.stations[key] = Station(
                _text(properties["name"]),
                *(_number(properties[k]) for k in ("lat", "lon", "height")),
                _number(properties["offset"]) or 0.0,
                *(_number(properties[k]) for k in ("x", "y", "z")),
                _number(properties["absolute_g"]),
                _number(properties["uncertainty"]),
            )
        return self.stations[key]


def _direction(value) -> Direction:
    name = value
    while isinstance(name, np.ndarray):
        name = name.ravel()[0]
    name = getattr(name, "name", name)
    return Direction.FORWARD if str(name).split(".")[-1] == "forward" else Direction.REVERSE


def _time(value) -> datetime:
    """MATLAB datetime to Python datetime, to the microsecond."""
    moment = np.asarray(value).ravel()[0]
    micro = int(np.datetime64(moment, "us").astype("int64"))
    return datetime(1970, 1, 1, tzinfo=timezone.utc).replace(tzinfo=None) + timedelta(microseconds=micro)


def read_line(path) -> GravityLine:
    path = Path(path)
    content = _load(path)
    if "line_struct" not in content:
        raise GravitasError("notLine", f'{path.name}: it is not a GRAVITAS gravity line (no variable "line_struct")')
    source = _properties(content["line_struct"])
    objects = _Objects()
    line = GravityLine()
    line.line_name = _text(source["line_name"])
    line.file_name = path.stem
    line.stations = [objects.station(s) for s in _objects(source["benchmarks"])]
    for item in _objects(source["observations"]):
        p = _properties(item)
        line.observations.append(
            Observation(
                objects.station(p["benchmark"]),
                _text(p["instrument"]),
                _direction(p["direction"]),
                _time(p["timestamp"]),
                [float(v) for v in np.asarray(p["raw_data"], dtype=float).ravel()],
                _number(p["epoch"]),
                _number(p["reading"]),
                _number(p["reduced_g"]),
                tuple(int(_number(p[k])) for k in ("year", "month", "day", "hour", "minute")),
            )
        )
    line.directions = [_direction(d) for d in _objects(source["directions"])]
    line.default_direction = _direction(source["default_dir"])
    line.start_station = objects.station(source["start_benchmark"])
    line.end_station = objects.station(source["end_benchmark"])
    line.instruments = [_text(v) for v in _cells(source["instruments"])]
    line.drifts = np.asarray(source["drifts"], dtype=float).ravel()
    line.deltas = [np.asarray(v, dtype=float).ravel() for v in _cells(source["deltas"])]
    line.residuals = [np.asarray(v, dtype=float).ravel() for v in _cells(source["residuals"])]
    line.status = np.atleast_2d(np.asarray(source["status"], dtype=bool))
    line.design = []
    for v in _cells(source["design"]):
        design = np.asarray(v, dtype=float)
        line.design.append(design if design.size else np.zeros((0, len(line.stations))))
    line.comments = _text(source["comments"])
    return line


def read_database(path) -> tuple[list[Station], list[Station], str]:
    """Stations, AG stations and description of the project."""
    content = _load(Path(path))
    if "database" not in content:
        raise GravitasError("notDatabase", 'database.mat: it is not a GRAVITAS station database (no variable "database")')
    record = content["database"].flat[0]
    names = record.dtype.names
    objects = _Objects()
    stations = [objects.station(s) for s in _objects(record["benchmarks"])] if "benchmarks" in names else []
    ag = [objects.station(s) for s in _objects(record["agravbench"])] if "agravbench" in names else []
    description = _text(record["proj_description"]) if "proj_description" in names else ""
    return stations, ag, description


def read_instrument(path) -> tuple[str, np.ndarray]:
    """Name and calibration table of a gravimeter."""
    path = Path(path)
    content = _load(path)
    if "instrument_struct" not in content:
        raise GravitasError(
            "notInstrument",
            f'{path.name}: it is not a GRAVITAS gravimeter calibration (no variable "instrument_struct")',
        )
    record = content["instrument_struct"].flat[0]
    return _text(record["name"]), np.asarray(record["calibration"], dtype=float).ravel()
