"""Files for other programs: tablet database (.xls) and Google Earth files of the stations and lines."""

from __future__ import annotations

import zipfile
from pathlib import Path
from xml.sax.saxutils import escape

from ..core.errors import GravitasError
from .whole_file import whole_file

DONUT = "http://maps.google.com/mapfiles/kml/shapes/donut.png"
SQUARE = "http://maps.google.com/mapfiles/kml/shapes/square.png"
RED, YELLOW, GREEN, BLUE = "FF0000FF", "FF00FFFF", "FF00FF00", "FFFF0000"  # alpha, blue, green, red
TABLET_COLUMNS = ("name", "lat", "lon", "height", "offset", "x", "y", "z", "absolute_g", "uncertainty")


def export_tablet_database(path, stations, instruments) -> None:
    """Workbook for the tablet app Log4G: the stations, and one sheet with the table of each gravimeter."""
    import xlwt

    long = [name for name in instruments if not 0 < len(name) <= 31 or set(name) & set("[]:\\?/*'")]
    if long:
        raise GravitasError(
            "sheetName",
            f"The database was not written: Excel does not accept {', '.join(long)} as the name of a sheet (at most 31 "
            "characters, without [ ] : \\ ? / * '). Use a gravimeter with a shorter name.",
        )
    book = xlwt.Workbook(encoding="utf-8")
    sheet = book.add_sheet("Sheet1")
    for column, name in enumerate(TABLET_COLUMNS):
        sheet.write(0, column, name)
    for row, s in enumerate(stations, start=1):
        for column, value in enumerate((s.name, s.lat, s.lon, s.height, s.offset, s.x, s.y, s.z, 0, 0)):
            sheet.write(row, column, value)
    for name in sorted(instruments):
        sheet = book.add_sheet(name)
        for row, value in enumerate(instruments[name]):
            sheet.write(row, 0, float(value))
    with whole_file(path) as new:
        book.save(str(new))


def _point(name, station, icon, colour=None) -> str:
    colour = f"<color>{colour}</color>" if colour else ""
    return (
        f"<Placemark><name>{escape(name)}</name><Style><IconStyle>{colour}<scale>0.5</scale><Icon><href>{icon}</href>"
        "</Icon></IconStyle></Style><Point><altitudeMode>clampToGround</altitudeMode>"
        f"<coordinates>{station.lon:.10f},{station.lat:.10f},{station.height:.4f}</coordinates></Point></Placemark>\n"
    )


def _path(stations, colour) -> str:
    points = " ".join(f"{s.lon:.10f},{s.lat:.10f},{s.height:.4f}" for s in stations)
    return (
        f"<Placemark><name>gravity line</name><Style><LineStyle><color>{colour}</color><width>3</width></LineStyle>"
        "</Style><LineString><altitudeMode>clampToGround</altitudeMode>"
        f"<coordinates>{points}</coordinates></LineString></Placemark>\n"
    )


def _folder(name, content) -> str:
    return f"<Folder><name>{escape(name)}</name>\n{content}</Folder>\n"


def _save(path, name, content) -> None:
    """KML, or the same inside a KMZ when the file name says so."""
    text = (
        '<?xml version="1.0" encoding="UTF-8"?>\n<kml xmlns="http://www.opengis.net/kml/2.2"><Document>\n'
        f"<name>{escape(name)}</name>\n{content}</Document></kml>\n"
    )
    with whole_file(path) as new:
        if Path(path).suffix.lower() == ".kmz":
            with zipfile.ZipFile(new, "w", zipfile.ZIP_DEFLATED) as package:
                package.writestr("doc.kml", text)
        else:
            new.write_text(text, encoding="utf-8")


def write_no_height(path, stations) -> None:
    """Stations without height; the ones with absolute gravity in green."""
    points = [_point(s.name, s, DONUT, RED if s.absolute_g is None else GREEN) for s in stations]
    _save(path, "Benchmarks", _folder("Benchmarks with no ellipsoidal height", "".join(points)))


def write_rejected_and_good(path, lines, node_names) -> tuple[int, int]:
    """Lines with a station measured by fewer than two active gravimeters (rejected), and the others.

    Red: a station without active observations, yellow: one, green: two or more. Squares are nodes of the network.
    Returns how many lines are in each group.
    """
    node_names = set(node_names)
    folders = {True: "", False: ""}
    count = {True: 0, False: 0}
    for line in lines:
        active = line.status.sum(axis=0)
        rejected = bool((active < 2).any())
        colours = [(RED, YELLOW, GREEN)[min(int(n), 2)] for n in active]
        lowest = (RED, YELLOW, GREEN)[min(int(active.min(initial=2)), 2)]
        content = _path(line.stations, lowest if rejected else BLUE)
        for s, colour in zip(line.stations, colours):
            content += _point(s.name, s, SQUARE if s.name in node_names else DONUT, colour if rejected else None)
        folders[rejected] += _folder(line.line_name, content)
        count[rejected] += 1
    _save(
        path, "Gravity Lines",
        _folder("Rejected benchmarks/lines", folders[True]) + _folder("Good benchmarks/lines", folders[False]),
    )
    return count[True], count[False]
