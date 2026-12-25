"""Coordinates from the result file (.sum) of the CSRS-PPP online service of Natural Resources Canada.

The file has one line per coordinate, with the columns named in the line POS CRD:

    POS CRD  SYST        EPOCH          A_PRIORI         ESTIMATED       DIFF SIGMA(95%) CORRELATIONS
    POS   X IGS08 12:082:55680       594560.1234       594560.5678     0.4444     0.0196  1.0000

The estimated X, Y, Z are used; the height is checked against the line HGT of the same file.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

from ..core.errors import GravitasError
from ..core.station import xyz_to_ellipsoidal


@dataclass
class PppResult:
    file_name: str
    marker: str
    mode: str
    frame: str
    epoch: str
    x: float
    y: float
    z: float
    sigma: tuple[float, float, float]  # 95 %, latitude, longitude, height (m)
    lat: float
    lon: float
    height: float

    def describe(self) -> str:
        north, east, up = self.sigma
        return (
            f"{self.file_name} (marker {self.marker or 'not given'}, {self.frame}, epoch {self.epoch})\n"
            f"Latitude {self.lat:.8f}\nLongitude {self.lon:.8f}\nEllipsoidal height {self.height:.3f} m\n"
            f"Uncertainty (95%): north {north:.3f}, east {east:.3f}, up {up:.3f} m"
        )


def read_ppp_summary(path) -> PppResult:
    path = Path(path)

    def wrong(reason):
        return GravitasError(
            "ppp",
            f"{path.name} is not a usable CSRS-PPP result: {reason}. Choose the file with extension .sum of the results "
            "that the service sends. Nothing was changed.",
        )

    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError as problem:
        raise wrong(f"it cannot be read ({problem.strerror})") from problem
    records: dict[str, list[str]] = {}
    texts = {"MKR": "", "MOD": ""}
    for line in lines:
        words = line.split()
        if not words:
            continue
        if words[0] in texts:
            texts[words[0]] = " ".join(words[1:])
        elif words[0] == "POS" and len(words) > 7:
            records[words[1]] = words[2:]
    missing = [name for name in ("CRD", "X", "Y", "Z", "LAT", "LON", "HGT") if name not in records]
    if missing:
        raise wrong(f"it has no line(s) POS {', '.join(missing)}")
    if records["CRD"][2:5] != ["A_PRIORI", "ESTIMATED", "DIFF"]:
        raise wrong("the columns of its lines POS are not the expected ones")
    if texts["MOD"].upper() == "KINEMATIC":
        raise wrong("it was processed as kinematic, and a station needs a static solution")
    try:
        x, y, z = (float(records[name][3]) for name in "XYZ")
        height = float(records["HGT"][3])
        # latitude and longitude are in degrees, minutes and seconds, so their columns are shifted by four words
        sigma = tuple(float(records[name][k]) for name, k in (("LAT", 9), ("LON", 9), ("HGT", 5)))
    except (ValueError, IndexError) as problem:
        raise wrong(f"a coordinate is not a number ({problem})") from problem
    if not 6.3e6 <= math.hypot(x, y, z) <= 6.4e6:
        raise wrong("its X, Y, Z are not geocentric coordinates in metres")
    lat, lon, computed = xyz_to_ellipsoidal(x, y, z)
    if abs(computed - height) > 0.01:
        raise wrong(f"its height ({height:.3f} m) does not agree with its X, Y, Z ({computed:.3f} m)")
    return PppResult(
        path.name, texts["MKR"], texts["MOD"], records["X"][0], records["X"][1], x, y, z, sigma,
        math.degrees(lat), math.degrees(lon), height,
    )
