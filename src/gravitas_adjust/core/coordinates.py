"""Update of the coordinates of many stations from a text file (MATLAB gravitas_update_coordinates)."""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

from .errors import GravitasError
from .station import Station


def great_circle(lat1, lon1, lat2, lon2) -> float:
    """Distance in metres on a sphere of 6371 km (haversine); degrees."""
    a, b = math.radians(lat1 - lat2) / 2, math.radians(lon1 - lon2) / 2
    value = math.sin(a) ** 2 + math.cos(math.radians(lat1)) * math.cos(math.radians(lat2)) * math.sin(b) ** 2
    return 2 * math.asin(math.sqrt(value)) * 6371000


@dataclass
class CoordinateRow:
    station: str
    status: str
    shift_m: float = math.nan
    old_height: float = math.nan
    new_height: float = math.nan
    closest: str = ""
    closest_km: float = math.nan


def read_coordinate_file(path, columns=(1, 3, 4, 5)) -> list[tuple[str, float, float, float]]:
    """Station, X, Y, Z of every line; columns: numbers of the columns, from 1."""
    path = Path(path)
    if not path.is_file():
        raise GravitasError("file", f"Coordinate file not found: {path}")
    if len(columns) != 4 or any(not isinstance(c, int) or c < 1 for c in columns):
        raise GravitasError("columns", "The columns must be four column numbers (name, X, Y, Z).")
    shown = " ".join(str(c) for c in columns)
    rows = []
    lines = [text for text in path.read_text(encoding="utf-8-sig", errors="replace").splitlines() if text.strip()]
    for number, text in enumerate(lines, start=1):
        parts = text.split()
        if len(parts) < max(columns):
            raise GravitasError(
                "row", f"Line {number} of {path} has {len(parts)} columns; columns [{shown}] are needed."
            )
        name = parts[columns[0] - 1]
        try:
            xyz = [float(parts[c - 1]) for c in columns[1:]]
        except ValueError:
            xyz = [math.nan] * 3
        if not 6.3e6 <= math.hypot(*xyz) <= 6.4e6:
            raise GravitasError(
                "xyz",
                f"Line {number} of {path} ({name}): columns [{shown[2:]}] are not geocentric X Y Z in metres (distance "
                "to the Earth's centre must be about 6.37e6 m).",
            )
        rows.append((name, *xyz))
    return rows


def update_coordinates(
    project, coordinate_file, apply=False, overwrite_heights=False, max_shift=2000.0, min_height=0.01, columns=(1, 3, 4, 5)
):
    """(rows, summary). With apply=False it only tells what would change."""
    file_rows = read_coordinate_file(coordinate_file, columns)
    if not project.stations:
        raise GravitasError(
            "empty",
            "There are no stations in this project yet. Stations are created when lines are loaded. Load the lines "
            "first (Lines > Add/Edit gravity line), then update their coordinates.",
        )
    known = {s.name.lower(): s for s in project.stations}
    seen, rows, updates = set(), [], []
    for name, x, y, z in file_rows:
        new = Station.from_coordinates(name, x, y, z)
        row = CoordinateRow(name, "", new_height=new.height)
        rows.append(row)
        if name.lower() in seen:
            row.status = "repeated in file"
            continue
        seen.add(name.lower())
        station = known.get(name.lower())
        if station is None:
            row.status = "not found"
            distance, closest = min(
                ((great_circle(s.lat, s.lon, new.lat, new.lon), k) for k, s in enumerate(project.stations))
            )
            row.closest, row.closest_km = project.stations[closest].name, distance / 1000
            continue
        row.old_height = station.height
        row.shift_m = great_circle(station.lat, station.lon, new.lat, new.lon)
        if abs(station.height) > min_height and not overwrite_heights:
            row.status = "conflict: has height"
        elif row.shift_m > max_shift:
            row.status = "conflict: shift"
        else:
            row.status = "to update"
            updates.append(Station.from_coordinates(station.name, x, y, z, station.offset))
    if apply and updates:
        project.update_stations(updates)
        for row in rows:
            if row.status == "to update":
                row.status = "updated"
    zero = [s.name for s in project.stations if abs(s.height) < min_height and s.absolute_g is None]
    if zero:
        summary = f"Stations of the project still with zero height ({len(zero)}): {', '.join(zero)}."
    else:
        summary = "Every station of the project has a height."
    return rows, summary
