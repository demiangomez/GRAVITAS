"""Solution files: the text table and the Google Earth file of the adjusted gravity (window Output)."""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from xml.sax.saxutils import escape

from ..core.errors import GravitasError
from .whole_file import whole_file

HEADER = [
    "Number",
    "Station",
    "Latitude_[deg]",
    "Longitude_[deg]",
    "Height-WGS84_[m]",
    "Gravity_[mGal]",
    "Uncertainty_[mGal]",
    "Free-Air_Anomaly_[mGal]",
    "Bouguer_Anomaly_[mGal]",
    "Undulation_[m]",
]


@dataclass
class SolutionRow:
    station: str
    lat: float
    lon: float
    height: float
    g: float
    sigma: float
    free_air: float
    bouguer: float
    undulation: float
    has_height: bool = True


def _fixed(value, width, decimals) -> str:
    return f"{'NaN':>{width}}" if math.isnan(value) else f"{value:{width}.{decimals}f}"


def filter_rows(rows, by_name=True, without_g=True, no_height=False, sigma_max=1.0):
    """Sort and filter; returns the rows and a text with how many were left out by each option (sigma_max None: off)."""
    if by_name:
        rows = sorted(rows, key=lambda r: r.station)
    else:  # largest uncertainty first; stations without a value come before all, as in MATLAB
        rows = sorted(rows, key=lambda r: -math.inf if math.isnan(r.sigma) else -r.sigma)
    parts = []

    def keep(condition, text):
        nonlocal rows
        kept = [r for r in rows if condition(r)]
        parts.append(f"{len(rows) - len(kept)} {text}")
        rows = kept

    if without_g:
        keep(lambda r: not math.isnan(r.g), "without adjusted gravity")
    if no_height:
        keep(lambda r: r.has_height, "with no ellipsoidal height")
    if sigma_max is not None:
        keep(lambda r: r.sigma < sigma_max, f"with an uncertainty of {sigma_max:g} mGal or more")
    return rows, ", ".join(parts) or "none (no option ticked)"


def write_solution(path, rows) -> None:
    lines = [" ".join(HEADER)]
    for number, r in enumerate(rows, start=1):
        lines.append(
            f"{number:6d} {r.station:>7s} {_fixed(r.lat, 14, 8)} {_fixed(r.lon, 15, 8)} {_fixed(r.height, 16, 3)} "
            f"{_fixed(r.g, 14, 3)} {_fixed(r.sigma, 18, 3)} {_fixed(r.free_air, 23, 3)} {_fixed(r.bouguer, 22, 3)} "
            f"{_fixed(r.undulation, 14, 3)}"
        )
    try:
        with whole_file(path) as new:
            new.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    except OSError as problem:
        raise GravitasError(
            "write",
            f"The file {path} cannot be written (check the folder and that the file is not open in another program).",
        ) from problem


def write_kml(path, stations, gravity) -> None:
    """Stations for Google Earth; the ones without adjusted gravity have another icon."""
    icons = {
        True: "http://maps.google.com/mapfiles/kml/pal4/icon48.png",
        False: "http://maps.google.com/mapfiles/kml/shapes/square.png",
    }
    marks = "".join(
        f"<Placemark><name>{escape(s.name)}</name><description>{s.lat:.6f} {s.lon:.6f} {s.height:.3f}</description>"
        f"<Style><IconStyle><scale>0.4</scale><Icon><href>{icons[bool(math.isnan(g))]}</href></Icon></IconStyle></Style>"
        f"<Point><coordinates>{s.lon:.10f},{s.lat:.10f},{s.height:.4f}</coordinates></Point></Placemark>\n"
        for s, g in zip(stations, gravity)
    )
    with whole_file(path) as new:
        new.write_text(
            '<?xml version="1.0" encoding="UTF-8"?>\n<kml xmlns="http://www.opengis.net/kml/2.2"><Document>\n'
            f"<name>{escape(Path(path).stem)}</name>\n{marks}</Document></kml>\n",
            encoding="utf-8",
        )


def read_solution(path) -> list[SolutionRow]:
    path = Path(path)
    if not path.is_file():
        raise GravitasError("file", f"Solution file not found: {path}")
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    if not lines or lines[0].split() != HEADER:
        raise GravitasError(
            "header",
            f'{path} is not a GRAVITAS solution file: the first line must be the header "{" ".join(HEADER)}".',
        )
    rows, bad = [], []
    for number, line in enumerate((text for text in lines[1:] if text.strip()), start=1):
        parts = line.split()
        try:
            row = SolutionRow(parts[1], *(float(v) for v in parts[2:10]))
        except (IndexError, ValueError, TypeError):
            bad.append(str(number))
            continue
        if math.isnan(row.g) or math.isnan(row.sigma):
            bad.append(str(number))
        rows.append(row)
    if bad:
        raise GravitasError(
            "row",
            f"{path}: rows without a station name, gravity or uncertainty: {', '.join(bad[:10])} (row numbers after the "
            "header).",
        )
    if not rows:
        raise GravitasError("empty", f"The solution file has no stations: {path}")
    names = [r.station.lower() for r in rows]
    repeated = sorted({name for name in names if names.count(name) > 1}) if len(set(names)) < len(names) else []
    if repeated:
        raise GravitasError(
            "duplicate", f"{path}: station names that appear more than once: {', '.join(repeated[:10])}."
        )
    return rows
