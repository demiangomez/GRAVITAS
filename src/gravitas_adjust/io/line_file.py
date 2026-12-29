"""Gravity line files: the Excel format of GRAVITAS and the files of the tablet app Log4G (gravitas_read_line_file).

The whole file is checked before anything is imported; the errors name the sheet and the row. Times are UTC.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from pathlib import Path

from ..core.observation import matlab_number


@dataclass
class Sheet:
    name: str
    instrument: str
    direction: str  # 'F' or 'R'
    station: list[str] = field(default_factory=list)
    time: list[datetime] = field(default_factory=list)
    lat: list[float] = field(default_factory=list)
    lon: list[float] = field(default_factory=list)
    readings: list[list[float]] = field(default_factory=list)
    offset: list[float] = field(default_factory=list)


class Workbook:
    """Sheets of an .xlsx or .xls file as lists of rows; the format is told by the content, not by the extension."""

    def __init__(self, path):
        with open(path, "rb") as stream:
            start = stream.read(8)
        if start.startswith(b"\xd0\xcf\x11\xe0"):
            import xlrd

            self._book, self._old = xlrd.open_workbook(str(path)), True
            self.names = self._book.sheet_names()
        else:
            import openpyxl

            with open(path, "rb") as stream:
                self._book, self._old = openpyxl.load_workbook(stream, data_only=True), False
            self.names = [sheet.title for sheet in self._book.worksheets]

    def rows(self, name) -> list[list]:
        if not self._old:
            return [list(row) for row in self._book[name].iter_rows(values_only=True)]
        import xlrd

        sheet, rows = self._book.sheet_by_name(name), []
        for r in range(sheet.nrows):
            row = []
            for cell in sheet.row(r):
                if cell.ctype == xlrd.XL_CELL_DATE:
                    row.append(xlrd.xldate_as_datetime(cell.value, self._book.datemode))
                elif cell.ctype in (xlrd.XL_CELL_EMPTY, xlrd.XL_CELL_BLANK, xlrd.XL_CELL_ERROR):
                    row.append(None)
                else:
                    row.append(cell.value)
            rows.append(row)
        return rows


def _blank(value) -> bool:
    return value is None or (isinstance(value, str) and not value.strip())


def to_number(value) -> float:
    """Number of a cell; NaN when it is not one (text such as '12.5' is accepted, as str2double)."""
    if isinstance(value, bool):
        return math.nan
    if isinstance(value, (int, float)):
        return float(value)
    if isinstance(value, str) and "_" not in value:
        try:
            return float(re.sub("[dD]", "e", value.strip().replace(",", "")))
        except ValueError:
            pass
    return math.nan


_TIME_FORMATS = {
    "excel": ("%Y-%m-%d %H:%M", "%Y-%m-%d-%H:%M", "%Y-%m-%d %H:%M:%S"),
    "log4g": ("%Y-%m-%dT%H:%M:%S.%f", "%Y-%m-%dT%H:%M:%S", "%Y-%m-%d %H:%M:%S.%f", "%Y-%m-%d %H:%M:%S"),
}


def parse_time(value, file_format):
    """(time in UTC, '') or (None, problem). Only explicit formats, so day and month are never swapped."""
    if isinstance(value, datetime):  # a date cell is a fraction of a day: back to the nearest second
        return (value + timedelta(microseconds=500_000)).replace(microsecond=0), ""
    if not isinstance(value, str):
        return None, "the time must be text (yyyy-mm-dd HH:MM, UTC); found a number or an empty cell."
    text, offset = value.strip(), timedelta(0)
    if file_format == "log4g":  # some versions end the time with its zone: Z, +0000 or +00:00
        zone = re.search(r"(Z|[+-]\d{2}:?\d{2})$", text)
        if zone:
            text = text[: zone.start()]
            if zone.group() != "Z":
                digits = re.sub(r"\D", "", zone.group())
                offset = timedelta(hours=int(digits[:2]), minutes=int(digits[2:]))
                offset = -offset if zone.group()[0] == "-" else offset
    for pattern in _TIME_FORMATS[file_format]:
        try:
            return datetime.strptime(text, pattern) - offset, ""
        except ValueError:
            continue
    wanted = "yyyy-mm-dd HH:MM" if file_format == "excel" else "yyyy-mm-ddTHH:MM:SS"
    return None, f'time "{text}" is not in the format {wanted} (UTC).'


def _select_sheets(names, file_format, tablet_lines):
    selected, errors = [], []
    if file_format == "excel":
        for name in names:
            found = re.fullmatch(r"\s*([^-\s]+)\s*-\s*([FR])\s*", name, re.IGNORECASE)
            if found:
                selected.append((name, found[1].lower(), found[2].upper()))
            else:
                errors.append(
                    f'Sheet "{name}": the name must be <gravimeter>-F (forward) or <gravimeter>-R (reverse), for '
                    "example g101-F."
                )
    else:
        if names[0] != "LINE-STRUCT":
            return [], ["The first sheet of a Log4G file must be LINE-STRUCT."]
        wanted = {re.sub(r"^\s*LINE-", "", str(name)) for name in tablet_lines or ()}
        for name in names[1:]:
            found = re.fullmatch(r"LINE-([^-]+)-(.+?)([FR])(\d+)", name)
            if not found:
                errors.append(
                    f'Sheet "{name}": the name must be LINE-<gravity line id>-<gravimeter><F|R><number>, for example '
                    "LINE-12-g101F1."
                )
            elif not wanted or found[1] in wanted:  # the exact id: L05 does not take the sheets of L05a
                selected.append((name, found[2].lower(), found[3]))
    if not selected and not errors:
        errors.append("No sheet of the file matches the selected gravity line(s).")
    # forward sheets first, each group in the order of the file: a new station takes the offset of its first sheet
    return sorted(selected, key=lambda s: s[2] != "F"), errors


def read_line_file(path, file_format="excel", tablet_lines=()):
    """(sheets, errors, warnings). Nothing must be imported when there are errors."""
    try:
        book = Workbook(path)
    except Exception as problem:
        return [], [f"The file {path} cannot be read as an Excel workbook: {problem}"], []
    if not book.names:
        return [], [f"The file {path} has no sheets."], []
    selected, errors = _select_sheets(book.names, file_format, tablet_lines)
    if errors:
        return [], errors, []
    sheets, warnings = [], []
    for name, instrument, direction in selected:
        rows = [(number, (row + [None] * 8)[:8]) for number, row in enumerate(book.rows(name), start=1)]
        rows = [(number, row) for number, row in rows if not all(_blank(v) for v in row)]
        if not rows:
            errors.append(f'Sheet "{name}" is empty.')
            continue
        if not all(math.isfinite(to_number(v)) for v in rows[0][1][2:7]):
            warnings.append(f'Sheet "{name}": the first row was taken as a header and skipped.')
            rows = rows[1:]
        sheet = Sheet(name, instrument, direction)
        for number, row in rows:
            _read_row(sheet, row, f'Sheet "{name}", row {number}', file_format, errors, warnings)
        sheets.append(sheet)
    return sheets, errors, warnings


def _read_row(sheet, row, where, file_format, errors, warnings) -> None:
    station = row[0]
    if isinstance(station, (int, float)) and not isinstance(station, bool):
        station = matlab_number(station)
    station = station.strip() if isinstance(station, str) else ""
    if len(station) != 4:
        found = station if isinstance(row[0], str) or station else "empty cell"
        errors.append(f'{where}: station name must have 4 characters (found "{found}").')
    time, problem = parse_time(row[1], file_format)
    if problem:
        errors.append(f"{where}: {problem}")
    lat, lon, *readings, offset = (to_number(v) for v in row[2:8])
    if not abs(lat) <= 90 or not abs(lon) <= 360:
        shown = ", ".join("NaN" if math.isnan(v) else f"{v:g}" for v in (lat, lon))
        errors.append(f"{where}: latitude/longitude missing or out of range ({shown}); they must be decimal degrees.")
    if not all(math.isfinite(v) for v in readings):
        errors.append(f"{where}: a reading is missing or not a number (all three readings are needed).")
    elif not any(readings):
        errors.append(f"{where}: the three readings are 0.")
    if not math.isfinite(offset):
        offset = 0.0
        if not _blank(row[7]):
            warnings.append(f'{where}: offset "{row[7]}" is not a number and was taken as 0.')
    sheet.station.append(station.lower())
    sheet.time.append(time)
    sheet.lat.append(lat)
    sheet.lon.append(lon)
    sheet.readings.append(readings)
    sheet.offset.append(offset)


def tablet_line_table(path) -> list[list]:
    """Rows of the sheet LINE-STRUCT of a Log4G file, for the window that lets the user choose the lines."""
    return Workbook(Path(path)).rows("LINE-STRUCT")
