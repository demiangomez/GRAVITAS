"""Gravity stations (MATLAB class CssBenchmark) and WGS84 coordinates."""

from __future__ import annotations

import copy as _copy
import math
from dataclasses import dataclass

FLATTENING = 1 / 298.257223563  # WGS84
SEMI_MAJOR_AXIS = 6378137.0  # m, WGS84


def xyz_to_ellipsoidal(x, y, z, f=FLATTENING, a=SEMI_MAJOR_AXIS):
    """Geocentric X, Y, Z (m) to latitude, longitude (radians) and ellipsoidal height (m).

    Iterative solution of the MATLAB function x2e (M. Bevis 1995; its reference is given in CssBenchmark.m).
    """
    tolerance = 2 * 2.0**-52
    max_iterations = 10
    esq = 2 * f - f**2
    p = math.sqrt(x**2 + y**2)
    lat = math.atan2(z / (1 - esq), p)
    previous = lat
    iteration = 0
    difference = 2 * tolerance
    h = float("nan")
    while difference > tolerance and iteration < max_iterations:
        iteration += 1
        n = a / math.sqrt(1 - esq * math.sin(lat) ** 2)
        h = p / math.cos(lat) - n
        lat = math.atan2(z, p * (1 - esq * n / (n + h)))
        difference = abs(lat - previous)
        previous = lat
    if iteration >= max_iterations:
        raise ArithmeticError("x2e did not converge")
    return lat, math.atan2(y, x), h


def ellipsoidal_to_xyz(lat, lon, h, f=FLATTENING, a=SEMI_MAJOR_AXIS):
    """Latitude, longitude (radians) and height (m) to geocentric X, Y, Z (m) (MATLAB e2x)."""
    esq = 2 * f - f**2
    n = a / math.sqrt(1 - esq * math.sin(lat) ** 2)
    return (
        (n + h) * math.cos(lat) * math.cos(lon),
        (n + h) * math.cos(lat) * math.sin(lon),
        ((1 - esq) * n + h) * math.sin(lat),
    )


NO_HEIGHT = 1e-6  # m; files of MATLAB and of older versions have zero (with rounding) when the height is not known


@dataclass(eq=False)
class Station:
    """One station. Two stations are the same only when they are the same object, as the MATLAB handles."""

    name: str
    lat: float  # degrees
    lon: float  # degrees
    height: float  # m, ellipsoidal
    offset: float = 0.0  # m, from the mark to the gravimeter
    x: float = float("nan")
    y: float = float("nan")
    z: float = float("nan")
    absolute_g: float | None = None  # mGal
    uncertainty: float | None = None  # mGal
    frame: str = ""  # of the coordinates, when they come from CSRS-PPP; they are lost when others are typed
    epoch: float | None = None  # decimal year, of the same coordinates
    has_height: bool | None = None  # False: not known, and height is 0 only for the computations; None: told by height

    def __post_init__(self):
        if self.has_height is None:
            self.has_height = abs(self.height) > NO_HEIGHT  # also False for NaN

    @classmethod
    def from_coordinates(cls, name, c1, c2, c3, offset=0.0, has_height=None):
        """From X, Y, Z in metres or from latitude, longitude in degrees and height; told apart by their size.

        With X, Y, Z the height is always known, also when it is zero.
        """
        if math.sqrt(c1**2 + c2**2 + c3**2) > 6300e3:
            lat, lon, h = xyz_to_ellipsoidal(c1, c2, c3)
            return cls(name, lat * 180 / math.pi, lon * 180 / math.pi, h, offset, c1, c2, c3, has_height=True)
        x, y, z = ellipsoidal_to_xyz(c1 * math.pi / 180, c2 * math.pi / 180, c3)
        return cls(name, c1, c2, c3, offset, x, y, z, has_height=has_height)

    def copy(self) -> "Station":
        return _copy.copy(self)

    def update_coordinates(self, other: "Station") -> None:
        """Take the position of another station, with its frame and epoch; the offset is not touched."""
        for field in ("x", "y", "z", "lat", "lon", "height", "has_height", "frame", "epoch"):
            setattr(self, field, getattr(other, field))


def find_station(stations, name) -> Station | None:
    """First station with exactly that name, or None."""
    for station in stations:
        if station.name == name:
            return station
    return None
