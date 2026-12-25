"""One reading of one gravimeter at one station (MATLAB classes CssObservation and CssDirections)."""

from __future__ import annotations

import copy as _copy
from dataclasses import dataclass, field
from datetime import datetime
from enum import IntEnum

import numpy as np
from scipy.interpolate import CubicSpline

from .errors import GravitasError
from .station import Station
from .tide import days_since_1900, gravity_tide

FREE_AIR_GRADIENT = 0.3086  # mGal/m, correction of the offset


class Direction(IntEnum):
    FORWARD = 0
    REVERSE = 1

    @property
    def label(self) -> str:
        return "Forward" if self is Direction.FORWARD else "Reverse"

    @property
    def flipped(self) -> "Direction":
        return Direction.REVERSE if self is Direction.FORWARD else Direction.FORWARD


def matlab_number(value) -> str:
    """Number as num2str writes it (up to 4 decimals for numbers of this size)."""
    return f"{value:.4f}".rstrip("0").rstrip(".") if value != int(value) else str(int(value))


def calibrated_reading(calibration, reading) -> float:
    """Reading in counter units to mGal: spline through the calibration table, one value every 100 units."""
    calibration = np.asarray(calibration, dtype=float).ravel()
    table = 100.0 * np.arange(len(calibration))
    if reading < table[0] or reading > table[-1]:
        raise GravitasError(
            "calibration_error",
            "The g_reading falls outside the calibrated range of this instrument! "
            f"({matlab_number(table[0])} to {matlab_number(table[-1])}; entered value: {matlab_number(reading)})",
        )
    return float(CubicSpline(table, calibration)(reading))


def epoch_of(time: datetime) -> float:
    """Epoch of the tide; the seconds are not used, as in MATLAB."""
    return days_since_1900(time.year, time.month, time.day, time.hour, time.minute)


@dataclass(eq=False)
class Observation:
    """One observation; the time is UTC. Observations are compared as objects, as the MATLAB handles."""

    station: Station
    instrument: str
    direction: Direction
    timestamp: datetime
    raw_data: list[float] = field(default_factory=list)
    epoch: float = float("nan")
    reading: float = float("nan")
    reduced_g: float = float("nan")
    entered_time: tuple = ()  # year, month, day, hour, minute when it was created (not changed later, as in MATLAB)

    @classmethod
    def create(cls, station, direction, time, instrument, calibration, raw_data) -> "Observation":
        """New observation, reduced with the calibration, the tide and the offset of the station."""
        time = time.replace(second=0, microsecond=0)
        new = cls(
            station,
            instrument,
            Direction(direction),
            time,
            [float(v) for v in raw_data],
            epoch_of(time),
            entered_time=(time.year, time.month, time.day, time.hour, time.minute),
        )
        new.reduce(calibration)
        return new

    def copy(self) -> "Observation":
        """Copy that refers to the same station."""
        new = _copy.copy(self)
        new.raw_data = list(self.raw_data)
        return new

    def tide(self) -> float:
        return gravity_tide(self.epoch, self.station.lat, self.station.lon, self.station.height)

    def reduce(self, calibration) -> None:
        """Calibration, tide and offset (0.3086 mGal/m)."""
        self.reading = float(np.mean(self.raw_data))
        self.reduced_g = calibrated_reading(calibration, self.reading) + self.tide()
        self.reduced_g = self.reduced_g + self.station.offset * FREE_AIR_GRADIENT

    def update_time(self, calibration, time: datetime) -> None:
        self.timestamp = time
        self.epoch = epoch_of(time)
        self.reduce(calibration)

    def update_reading(self, calibration, index: int, value: float) -> None:
        self.raw_data[index] = float(value)
        self.reduce(calibration)

    def update_offset(self, calibration, value: float) -> None:
        self.station.offset = float(value)
        self.reduce(calibration)

    def change_station(self, station: Station, calibration) -> None:
        different_offset = self.station.offset != station.offset
        self.station = station
        if different_offset:
            self.update_offset(calibration, station.offset)

    def change_instrument(self, instrument: str, calibration) -> None:
        self.instrument = instrument
        self.reduce(calibration)

    def switch_direction(self) -> None:
        self.direction = self.direction.flipped
