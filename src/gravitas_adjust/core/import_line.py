"""Measurements of a file into a gravity line, with all its checks (MATLAB import_sheets of fg_edit_line)."""

from __future__ import annotations

import re

import numpy as np

from .coordinates import great_circle
from .errors import GravitasError
from .observation import Direction, Observation
from .messages import Group, format_message, join_names
from .station import Station, find_station

# words of the error, title of the group, pattern of the value to show
ERROR_TYPES = (
    (
        "the name must be",
        "Sheet names that GRAVITAS does not recognize (Excel file: <gravimeter>-F or <gravimeter>-R; tablet file: "
        "LINE-<gravity line id>-<gravimeter><F|R><number>)",
        "",
    ),
    ("station name", "Station names that are not 4 characters long", r'found ("[^"]*")'),
    ("time", "Times that are not text in the format yyyy-mm-dd HH:MM (UTC)", r'time ("[^"]*")'),
    ("reading", "Readings that are missing, are not numbers, or are all 0", ""),
    (
        "latitude/longitude",
        "Coordinates that are missing or out of range (they must be decimal degrees)",
        r"(\([^)]*\))",
    ),
    ("is empty", "Empty sheets", ""),
)


def group_file_errors(errors) -> list[Group]:
    groups, used = [], set()
    for words, title, pattern in ERROR_TYPES:
        rows = []
        for k, text in enumerate(errors):
            if k in used or words not in text:
                continue
            used.add(k)
            place = re.match(r'^Sheet "[^"]*"(, row \d+)?', text)
            value = re.search(pattern, text) if pattern else None
            rows.append((place[0] if place else text) + (f": {value[1]}" if place and value else ""))
        if rows:
            groups.append(Group(title, rows))
    return groups + [Group(text) for k, text in enumerate(errors) if k not in used]


def calibration_problems(sheets, instruments) -> list[Group]:
    """Gravimeters without calibration, and readings outside their table."""
    missing, no_table, out_of_range = [], [], []
    for sheet in sheets:
        table = instruments.get(sheet.instrument)
        if table is None:
            missing += [sheet.instrument] * (sheet.instrument not in missing)
            continue
        if len(table) < 3:  # created with New, but the table was not pasted and saved
            no_table += [sheet.instrument] * (sheet.instrument not in no_table)
            continue
        top = 100 * (len(table) - 1)
        for station, readings in zip(sheet.station, sheet.readings):
            mean = float(np.mean(readings))
            if mean < 0 or mean > top:
                out_of_range.append(
                    f'Sheet "{sheet.name}", station {station}: reading {mean:.3f} (table of {sheet.instrument}: 0 to '
                    f"{top:g})"
                )
    groups = []
    if missing:
        one = len(missing) == 1
        groups.append(
            Group(
                f"There {'is no calibration file for gravimeter' if one else 'are no calibration files for gravimeters'} "
                f"{join_names(missing)}, used in the gravity line you are trying to load. To load the calibration "
                f"{'file' if one else 'files'}, select Instruments > Add/remove/modify instrument > New and follow the "
                "instructions."
            )
        )
    if len(no_table) == 1:
        groups.append(
            Group(
                f"The calibration file of gravimeter {no_table[0]} has no calibration values. To add them, select "
                f"Instruments > Add/remove/modify instrument, choose {no_table[0]}, paste its calibration table and "
                "press Save."
            )
        )
    elif no_table:
        groups.append(
            Group(
                f"The calibration files of gravimeters {join_names(no_table)} have no calibration values. To add them, "
                "select Instruments > Add/remove/modify instrument, choose each gravimeter, paste its calibration "
                "table and press Save."
            )
        )
    if out_of_range:
        groups.append(
            Group(
                "Readings in the file you are loading that are outside the calibration table of their gravimeter (check "
                "the reading or the calibration table)",
                out_of_range,
            )
        )
    return groups


def import_sheets(line, project, sheets, errors, warnings, file_name) -> str:
    """Add the measurements to the line. Returns the text of the warnings, or ''.

    Raises GravitasError, and changes nothing, when the file has errors. New stations are saved in the project, as in
    MATLAB; the line itself is saved later by the user.
    """
    groups = calibration_problems(sheets, project.instruments) + group_file_errors(errors)
    if groups:
        text = format_message(f'The measurements of "{file_name}" were not loaded, because of these %d %s:', groups)
        raise GravitasError("import", text)
    line_times = [o.timestamp for o in line.observations]
    dropped, offsets, coordinates, new_stations = [], {}, {}, []
    try:
        for sheet in sheets:
            _import_sheet(line, project, sheet, dropped, offsets, coordinates, new_stations)
    finally:
        if new_stations:
            project.save_database()
    return _warning_text(line_times, sheets, dropped, offsets, coordinates, warnings, file_name)


def _import_sheet(line, project, sheet, dropped, offsets, coordinates, new_stations) -> None:
    calibration = project.instruments[sheet.instrument]
    direction = Direction.FORWARD if sheet.direction == "F" else Direction.REVERSE
    for name, time, lat, lon, readings, offset in zip(
        sheet.station, sheet.time, sheet.lat, sheet.lon, sheet.readings, sheet.offset
    ):
        station = find_station(line.stations, name) or find_station(project.stations, name)
        if station is None:
            new = Station.from_coordinates(name, lat, lon, 0.0, offset)
            project.stations.append(new)
            new_stations.append(new)
            station = new.copy()
        else:
            if great_circle(station.lat, station.lon, lat, lon) > 100 and name not in coordinates:
                coordinates[name] = [
                    f"{name}:  in the file {lat:.5f}, {lon:.5f}",
                    f"       stored in the project {station.lat:.5f}, {station.lon:.5f}",
                ]
            if abs(station.offset - offset) > 1e-3 and name not in offsets:
                offsets[name] = f"{name}:  in the file {offset:.3f} m,  stored in the project {station.offset:.3f} m"
            if find_station(line.stations, name) is None:
                station = station.copy()  # the line has its own stations, as after saving it
        before = len(line.observations)
        line.add_observation(
            Observation.create(station, direction, time, sheet.instrument, calibration, readings)
        )
        if len(line.observations) == before:  # all the gravimeters of a line must measure the same stations
            dropped.append((name, sheet.instrument))
    line.compute_deltas()


def _unique(values) -> list:
    return list(dict.fromkeys(values))


def _warning_text(line_times, sheets, dropped, offsets, coordinates, warnings, file_name) -> str:
    groups = []
    times = [t for sheet in sheets for t in sheet.time]
    if line_times and times and (min(times) > max(line_times) or max(times) < min(line_times)):
        days = [join_names(sorted({f"{t:%Y-%m-%d}" for t in values})) for values in (times, line_times)]
        groups.append(
            Group(
                "The file you are loading was measured on a different date from the gravity line already in this window",
                [
                    f"File you are loading: {days[0]}",
                    f"Gravity line already in this window: {days[1]}",
                    "If they are different surveys, close this window without saving and load each file in a new gravity "
                    "line.",
                ],
            )
        )
    if dropped:
        stations = _unique(name for name, _ in dropped)
        subject = f"Station {stations[0]} is" if len(stations) == 1 else f"Stations {join_names(stations)} are"
        groups.append(
            Group(
                f"{len(dropped)} measurements of the file you are loading were not added",
                [
                    f"{subject} not in the gravity line already in this window, and all the gravimeters of a line must "
                    "measure the same stations (gravimeters of these measurements: "
                    f"{join_names(_unique(instrument for _, instrument in dropped))})."
                ],
            )
        )
    if offsets:
        groups.append(
            Group(
                "Offsets in the file you are loading differ from the offsets stored in the project (GRAVITAS uses the "
                "stored ones)",
                list(offsets.values()),
            )
        )
    if coordinates:
        groups.append(
            Group(
                "Coordinates in the file you are loading differ from the coordinates stored in the project (GRAVITAS "
                "uses the stored ones)",
                [row for rows in coordinates.values() for row in rows],
            )
        )
    headers = [re.sub(":.*$", "", text) for text in warnings if "header" in text]
    if headers:
        groups.append(
            Group(
                "First rows of these sheets of the file you are loading were read as headers (column titles) and skipped",
                headers,
            )
        )
    not_numbers = [
        re.sub(r': offset "(.*)" is not a number and was taken as 0\.', r': "\1"', text)
        for text in warnings
        if "is not a number and was taken as 0" in text
    ]
    if not_numbers:
        groups.append(
            Group("Offsets in the file you are loading that are not numbers (0 m was used)", not_numbers)
        )
    if not groups:
        return ""
    return format_message(
        f'The measurements of "{file_name}" were added to this gravity line window. Check these %d %s:', groups
    )
