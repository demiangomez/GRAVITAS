"""Geoid undulation from the EGM2008 grid of NGA, and gravity anomalies.

The interpolation is the one of the NGA program interp_1min.f (6 x 6 points, natural cubic splines by R. Forsberg), so
the undulations are those of the MATLAB version without compiling anything.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from .errors import GravitasError

GRID_NAME = "Und_min1x1_egm2008_isw=82_WGS84_TideFree_SE"
ROWS, COLUMNS = 10801, 21600  # 1 arc-minute, from 90 N and 0 E
GRID_BYTES = ROWS * (COLUMNS + 2) * 4  # every Fortran record has a length mark before and after
WINDOW = 6


class Geoid:
    def __init__(self, path):
        path = Path(path)
        if not path.is_file():
            raise GravitasError("geoidMissing", f"The EGM2008 grid was not found: {path}")
        if path.stat().st_size != GRID_BYTES:
            raise GravitasError(
                "geoidSize",
                f"{path.name} is not the complete EGM2008 1 x 1 arc-minute grid: it has {path.stat().st_size} bytes "
                f"and must have {GRID_BYTES}. Download it again.",
            )
        records = np.memmap(path, dtype="<f4", mode="r", shape=(ROWS, COLUMNS + 2))
        mark = np.array([COLUMNS * 4], dtype="<i4").view("<f4")[0].tobytes()
        if records[0, 0].tobytes() != mark or records[-1, -1].tobytes() != mark:
            raise GravitasError("geoidFormat", f"{path.name} is not the EGM2008 grid in the format of NGA (small endian).")
        self._grid = records[:, 1:-1]

    def undulation(self, lat: float, lon: float) -> float:
        """Undulation in metres, not rounded."""
        if not abs(lat) <= 90 or not abs(lon) <= 360:
            raise GravitasError("coordinates", f"Latitude or longitude out of range: {lat}, {lon}")
        if lon < 0:
            lon += 360
        row, column = (lat + 90) * 60, lon * 60
        first_row, first_column = int(row) - WINDOW // 2 + 1, int(column) - WINDOW // 2 + 1
        by_row = [
            _spline(column - first_column, self._row(first_row + k, first_column)) for k in range(WINDOW)
        ]
        return _spline(row - first_row, by_row)

    def _row(self, row: int, first_column: int) -> list[float]:
        """Values of a parallel, counted from the south pole; beyond a pole it is the opposite meridian."""
        half_turn = 0
        if row < 0:
            row, half_turn = -row - 1, COLUMNS // 2  # as the padding of interp_1min.f
        elif row >= ROWS:
            row, half_turn = 2 * ROWS - 1 - row, COLUMNS // 2
        columns = (first_column + half_turn + np.arange(WINDOW)) % COLUMNS
        return [float(v) for v in self._grid[ROWS - 1 - row, columns]]


def _spline(position: float, values) -> float:
    """Natural cubic spline through equidistant values; position 0 is the first one."""
    n = len(values)
    q, r = [0.0] * n, [0.0] * n
    for k in range(1, n - 1):
        p = q[k - 1] / 2 + 2
        q[k] = -0.5 / p
        r[k] = (3 * (values[k + 1] - 2 * values[k] + values[k - 1]) - r[k - 1] / 2) / p
    for k in range(n - 2, 0, -1):
        r[k] = q[k] * r[k + 1] + r[k]
    j = min(int(position), n - 2)
    x = position - j
    return values[j] + x * (
        (values[j + 1] - values[j] - r[j] / 3 - r[j + 1] / 6) + x * (r[j] / 2 + x * (r[j + 1] - r[j]) / 6)
    )


def normal_gravity(lat: float) -> float:
    """WGS84 normal gravity on the ellipsoid (Somigliana formula), mGal; lat in degrees."""
    a, b = 6378137.0, 6356752.3142
    equator, pole = 9.7803253359, 9.8321849378
    e = 8.1819190842622e-2
    k = (b * pole - a * equator) / (a * equator)
    sin2 = math.sin(lat * math.pi / 180) ** 2
    return equator * ((1 + k * sin2) / math.sqrt(1 - e**2 * sin2)) * 1e5


def anomalies(gravity, lat, height, undulation):
    """Free-air and Bouguer anomalies in mGal, with the height above the geoid (height - undulation)."""
    gravity, orthometric = np.asarray(gravity, float), np.asarray(height, float) - np.asarray(undulation, float)
    normal = np.array([normal_gravity(value) for value in lat])
    return gravity + 0.3086 * orthometric - normal, gravity + 0.1967 * orthometric - normal


def undulations(geoid: Geoid, stations) -> np.ndarray:
    """Undulation of every station, rounded to 1 mm as interp_1min writes it (the anomalies use this value)."""
    bad = [s.name for s in stations if not (abs(s.lat) <= 90 and abs(s.lon) <= 360)]
    if bad:
        raise GravitasError(
            "coordinates",
            f"Latitude or longitude missing or out of range for: {', '.join(bad)}. Correct them in the benchmark window "
            "before saving the solution.",
        )
    return np.array([round(geoid.undulation(s.lat, s.lon), 3) for s in stations])
