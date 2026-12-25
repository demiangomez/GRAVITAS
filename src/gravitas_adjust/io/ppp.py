"""Coordinates from the results of the CSRS-PPP online service of Natural Resources Canada.

The service sends a .zip for each observation file, and the coordinates are in the file .sum inside it.

The .sum has one line per coordinate, with the columns named in the line POS CRD:

    POS CRD  SYST        EPOCH          A_PRIORI         ESTIMATED       DIFF SIGMA(95%) CORRELATIONS
    POS   X IGS08 12:082:55680       594560.1234       594560.5678     0.4444     0.0196  1.0000

The estimated X, Y, Z are used; the height is checked against the line HGT of the same file.
"""

from __future__ import annotations

import io
import math
import zipfile
from dataclasses import dataclass
from pathlib import Path

from ..core.errors import GravitasError
from ..core.station import xyz_to_ellipsoidal

LARGEST = 20_000_000  # bytes of one file inside a .zip; a .sum has a few thousand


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

    @property
    def year(self) -> float:
        """Epoch as a decimal year; it is written as two digits of the year, day of the year and seconds."""
        year, day, seconds = (int(v) for v in self.epoch.split(":"))
        return (1900 if year >= 80 else 2000) + year + (day - 1 + seconds / 86400) / 365.25

    @property
    def names(self) -> list[str]:
        """Names that the station can have: the marker of the observation file and the name of the file."""
        stem = self.file_name.rsplit("/", 1)[-1].rsplit(".", 1)[0]
        return list(dict.fromkeys(n for n in (self.marker.strip().lower(), stem.strip().lower()) if n))

    def describe(self) -> str:
        north, east, up = self.sigma
        return (
            f"{self.file_name} (marker {self.marker or 'not given'}, {self.frame}, epoch {self.epoch})\n"
            f"Latitude {self.lat:.8f}\nLongitude {self.lon:.8f}\nEllipsoidal height {self.height:.3f} m\n"
            f"Uncertainty (95%): north {north:.3f}, east {east:.3f}, up {up:.3f} m"
        )


def _wrong(name, reason) -> GravitasError:
    return GravitasError(
        "ppp",
        f"{name} is not a usable CSRS-PPP result: {reason}. Choose the .zip that the service sends, or the file .sum that "
        "is inside it.",
    )


def read_ppp(path) -> list[PppResult]:
    """Results of a .sum, or of every .sum inside a .zip (also when the .zip holds the .zip of several stations)."""
    path = Path(path)
    try:
        content = path.read_bytes()
    except OSError as problem:
        raise _wrong(path.name, f"it cannot be read ({problem.strerror})") from problem
    if not content.startswith(b"PK"):
        return [_result(path.name, content)]
    found = _summaries(path.name, content)
    if not found:
        raise _wrong(path.name, "there is no file .sum inside it")
    return [_result(name, summary) for name, summary in found]


def _summaries(name, content, deeper=True) -> list[tuple[str, bytes]]:
    try:
        with zipfile.ZipFile(io.BytesIO(content)) as package:
            found = []
            for member in package.infolist():
                kind = Path(member.filename).suffix.lower()
                hidden = member.filename.startswith("__MACOSX/")
                if hidden or not (kind == ".sum" or (kind == ".zip" and deeper)):
                    continue
                if member.file_size > LARGEST:
                    raise _wrong(name, f"{member.filename} is too large")
                inside = package.read(member)
                if kind == ".sum":
                    found.append((f"{name}/{Path(member.filename).name}", inside))
                else:
                    found += _summaries(f"{name}/{Path(member.filename).name}", inside, deeper=False)
            return found
    except GravitasError:
        raise
    except Exception as problem:  # damaged, incomplete or with a password
        raise _wrong(name, f"the .zip cannot be opened; it may be incomplete ({problem})") from problem


def _result(name, content) -> PppResult:
    def wrong(reason):
        return _wrong(name, reason)

    lines = content.decode("utf-8", errors="replace").splitlines()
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
    frame, epoch = records["X"][:2]
    if len(epoch.split(":")) != 3 or not all(v.isdigit() for v in epoch.split(":")):
        raise wrong(f"its epoch ({epoch}) is not written as year:day:seconds")
    lat, lon, computed = xyz_to_ellipsoidal(x, y, z)
    if abs(computed - height) > 0.01:
        raise wrong(f"its height ({height:.3f} m) does not agree with its X, Y, Z ({computed:.3f} m)")
    return PppResult(
        name, texts["MKR"], texts["MOD"], frame, epoch, x, y, z, sigma,
        math.degrees(lat), math.degrees(lon), height,
    )
