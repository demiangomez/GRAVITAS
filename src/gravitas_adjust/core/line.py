"""Gravity line: observations of one or more gravimeters along a sequence of stations (MATLAB class CssGravityLine).

For each gravimeter the line adjustment estimates the drift and the gravity difference between consecutive stations.
The status table says which station-gravimeter pairs are used (rows = gravimeters, columns = stations). The design of
a gravimeter has one row per difference, with -1 at the first station and 1 at the second.
"""

from __future__ import annotations

import copy as _copy
from datetime import datetime, timedelta

import numpy as np
from scipy.linalg import lapack

from .errors import GravitasError
from .observation import FREE_AIR_GRADIENT, Direction, Observation, calibrated_reading, epoch_of
from .station import Station, find_station
from .tide import gravity_tide

EPS = 2.0**-52


def _hours(later: datetime, earlier: datetime) -> float:
    return (later - earlier).total_seconds() / 3600


def _reciprocal_condition(matrix) -> float:
    """Reciprocal condition number in the 1-norm (the LAPACK estimate, as rcond in MATLAB)."""
    lu, _, info = lapack.dgetrf(matrix)
    if info > 0:
        return 0.0
    value, _ = lapack.dgecon(lu, np.linalg.norm(matrix, 1))
    return float(value)


def _least_squares(design, data):
    """Solution of the normal equations, NaN when they are singular."""
    try:
        return np.linalg.solve(design.T @ design, design.T @ data)
    except np.linalg.LinAlgError:
        return np.full(design.shape[1], np.nan)


class GravityLine:
    def __init__(self):
        self.line_name = ""
        self.file_name = ""
        self.stations: list[Station] = []
        self.observations: list[Observation] = []
        self.directions: list[Direction] = []
        self.default_direction: Direction | None = None
        self.start_station: Station | None = None
        self.end_station: Station | None = None
        self.instruments: list[str] = []
        self.drifts = np.zeros(0)
        self.deltas: list[np.ndarray] = []
        self.residuals: list[np.ndarray] = []
        self.status = np.zeros((0, 0), dtype=bool)
        self.design: list[np.ndarray] = []
        self.comments = ""
        self.version = 0  # of the saved line that this one comes from; the project gives it, and the copies keep it

    def copy(self) -> "GravityLine":
        """Copy of the line that shares stations and observations with the original (as a MATLAB value class)."""
        new = _copy.copy(self)
        for name in ("stations", "observations", "directions", "instruments", "deltas", "residuals", "design"):
            setattr(new, name, list(getattr(self, name)))
        new.status = self.status.copy()
        new.drifts = self.drifts.copy()
        return new

    def deep_copy(self) -> "GravityLine":
        """Independent copy: changes of one do not reach the other."""
        return _copy.deepcopy(self)

    # ---------------------------------------------------------------- queries
    def _station_index(self, station: Station) -> int:
        for index, candidate in enumerate(self.stations):
            if candidate is station:
                return index
        raise GravitasError("station", f"Station {station.name} is not in gravity line {self.line_name}.")

    def is_active(self, observation: Observation) -> bool:
        return bool(self.status[self.instruments.index(observation.instrument), self._station_index(observation.station)])

    def select(self, instrument=None, direction=None, station=None, include_inactive=False) -> list[Observation]:
        """Observations of a gravimeter, a direction and a station name (any of them can be left out)."""
        found = [
            o
            for o in self.observations
            if (instrument is None or o.instrument == instrument)
            and (direction is None or o.direction == direction)
            and (station is None or o.station.name == station)
        ]
        return found if include_inactive else [o for o in found if self.is_active(o)]

    def delta_names(self, instrument) -> list[tuple[str, str]]:
        """(second station, first station) of every difference of a gravimeter (its name or its index)."""
        if isinstance(instrument, str):
            if instrument not in self.instruments:
                return []
            instrument = self.instruments.index(instrument)
        names = []
        for row in self.design[instrument]:
            names.append(
                (
                    "".join(self.stations[c].name for c in np.flatnonzero(row == 1)),
                    "".join(self.stations[c].name for c in np.flatnonzero(row == -1)),
                )
            )
        return names

    # ------------------------------------------------------------ status table
    def status_by_name(self):
        """Status table with its names, or None when it does not match the gravimeters and stations of the line."""
        if self.status.size and self.status.shape == (len(self.instruments), len(self.stations)):
            return {
                (instrument, station.name): bool(self.status[i, j])
                for i, instrument in reversed(list(enumerate(self.instruments)))
                for j, station in reversed(list(enumerate(self.stations)))
            }
        return None

    def _restore_status(self, previous) -> None:
        for i, instrument in enumerate(self.instruments):
            for j, station in enumerate(self.stations):
                self.status[i, j] = previous.get((instrument, station.name), self.status[i, j])

    # ----------------------------------------------------------- line geometry
    def sort_stations(self, previous_status=None) -> None:
        """Order observations and stations, then update names, status, design and differences."""
        if not self.observations:
            return
        self.observations.sort(key=lambda o: (o.instrument, o.epoch))
        self.directions = sorted({o.direction for o in self.observations})
        self.instruments = sorted({o.instrument for o in self.observations})
        self.default_direction = Direction.FORWARD if Direction.FORWARD in self.directions else Direction.REVERSE

        # the gravimeter with most observations in the default direction gives the order of the stations
        longest: list[Observation] = []
        for instrument in self.instruments:
            found = self.select(instrument, self.default_direction, include_inactive=True)
            if len(found) > len(longest):
                longest = found
        names = list(dict.fromkeys(o.station.name for o in longest))
        self.stations = [find_station(self.stations, name) for name in names]
        self.start_station = self.stations[0]
        self.end_station = self.stations[-1]
        self.line_name = f"{self.start_station.name}-{self.end_station.name}"

        self.status = np.ones((len(self.instruments), len(self.stations)), dtype=bool)
        if previous_status is not None:
            self._restore_status(previous_status)
        self.update_design()
        self.compute_deltas()

    def update_design(self) -> None:
        self.design = []
        one_direction = len(self.directions) == 1
        for instrument in self.instruments:
            first: dict[str, Observation] = {}
            for o in self.select(instrument, include_inactive=True):
                if o.station.name not in first and (o.direction == Direction.FORWARD or one_direction):
                    first[o.station.name] = o
            ordered = sorted(first.values(), key=lambda o: o.timestamp)
            active = [k for k, o in enumerate(ordered) if self.is_active(o)]
            design = np.zeros((max(len(active) - 1, 0), len(self.stations)))
            for row in range(len(active) - 1):
                design[row, active[row]] = -1
                design[row, active[row + 1]] = 1
            self.design.append(design)

    # --------------------------------------------------------- line adjustment
    def compute_deltas(self) -> None:
        """Drift (mGal/h), gravity differences and their residuals for every gravimeter."""
        deltas, residuals, drifts = [], [], []
        for i, instrument in enumerate(self.instruments):
            if len(self.directions) == 2:
                result = self._two_way(instrument, self.design[i].shape[0])
            else:
                result = self._one_way(instrument)
            if result is None:  # nothing to estimate: line under construction or without repeated stations
                result = float("nan"), np.array([np.nan]), np.array([np.nan])
            drifts.append(result[0])
            deltas.append(result[1])
            residuals.append(result[2])
        self.drifts, self.deltas, self.residuals = np.array(drifts), deltas, residuals

    def _two_way(self, instrument, count):
        active = self.select(instrument)
        forward = [o for o in active if o.direction == Direction.FORWARD]
        reverse = [o for o in active if o.direction == Direction.REVERSE]
        if len(forward) != len(reverse) or count == 0:
            return None
        if count == len(forward) - 1:
            passes_forward, passes_reverse = [forward], [reverse]
        else:  # several passes of the line with the same gravimeter
            passes_forward, passes_reverse = self._passes(forward), self._passes(reverse)
            # passes with another number of stations cannot be stacked: the differences stay undefined
            if any(len(p) != count + 1 for p in passes_forward + passes_reverse):
                return None
        blocks, data = [], []
        for one_pass in passes_forward:
            blocks.append(np.column_stack([-self._time_steps(one_pass), np.eye(count)]))
            data.append(self._gravity_steps(one_pass))
        for one_pass in passes_reverse:
            blocks.append(np.column_stack([-self._time_steps(one_pass), np.flipud(-np.eye(count))]))
            data.append(self._gravity_steps(one_pass))
        design, data = np.vstack(blocks), np.concatenate(data)
        normal = design.T @ design
        if not np.all(np.isfinite(design)) or _reciprocal_condition(normal) < EPS:
            return None
        solution = _least_squares(design, data)
        # only the residuals of the first forward pass are kept
        return solution[0], solution[1:], (data - design @ solution)[:count]

    def _one_way(self, instrument):
        first: dict[str, Observation] = {}
        repeated: list[tuple[Observation, Observation]] = []
        for o in self.select(instrument):
            if o.station.name in first:
                repeated.append((first[o.station.name], o))
            else:
                first[o.station.name] = o
        if not repeated:
            return None
        unique = list(first.values())
        count = len(unique) - 1
        repeated_time = np.array([_hours(b.timestamp, a.timestamp) for a, b in repeated])
        design = np.vstack(
            [
                np.column_stack([-self._time_steps(unique), np.eye(count)]),
                np.column_stack([-repeated_time, np.zeros((len(repeated), count))]),
            ]
        )
        data = np.concatenate([self._gravity_steps(unique), [b.reduced_g - a.reduced_g for a, b in repeated]])
        solution = _least_squares(design, data)
        return solution[0], solution[1:], (data - design @ solution)[:count]

    @staticmethod
    def _passes(observations) -> list[list[Observation]]:
        """Split the observations each time a station appears again."""
        passes, names = [[]], set()
        for o in observations:
            if o.station.name in names:
                passes.append([])
                names = set()
            names.add(o.station.name)
            passes[-1].append(o)
        return passes

    @staticmethod
    def _time_steps(observations):
        return np.array([_hours(b.timestamp, a.timestamp) for a, b in zip(observations, observations[1:])], dtype=float)

    @staticmethod
    def _gravity_steps(observations):
        return np.diff(np.array([o.reduced_g for o in observations], dtype=float))

    # ----------------------------------------------------------------- changes
    def set_pair_active(self, instrument: str, station: Station, active: bool) -> None:
        """Use or leave out the observations of a gravimeter at a station."""
        self.status[self.instruments.index(instrument), self._station_index(station)] = active
        self.update_design()
        self.compute_deltas()

    def toggle(self, observation: Observation) -> None:
        self.set_pair_active(observation.instrument, observation.station, not self.is_active(observation))

    def set_time(self, observation: Observation, time: datetime, calibration) -> None:
        previous = self.status_by_name()
        observation.update_time(calibration, time)
        self.sort_stations(previous)
        self.compute_deltas()

    def set_reading(self, observation: Observation, index: int, value: float, calibration) -> None:
        observation.update_reading(calibration, index, value)
        self.compute_deltas()

    def set_offset(self, observation: Observation, value: float, calibration) -> None:
        """The offset belongs to the station: its other observations in the line get the same correction."""
        old = observation.station.offset
        observation.update_offset(calibration, value)
        for other in self.observations:
            if other is not observation and other.station.name == observation.station.name:
                other.reduced_g += FREE_AIR_GRADIENT * (value - old)
        self.compute_deltas()

    def recalibrate(self, instrument: str, old, new) -> float:
        """Readings of a gravimeter from its old calibration table to a new one; returns the largest change (mGal).

        Only the part of the calibration changes. The tide and the offset stay as they were saved, and so does what was
        edited or switched off: projects of earlier versions can have another tide in the saved values. A reading that is
        outside the old table is converted from the start.
        """
        largest = 0.0
        for o in self.observations:
            if o.instrument != instrument:
                continue
            if not 0 <= o.reading <= 100.0 * (len(old) - 1):
                o.reduce(new)
                largest = np.inf
                continue
            change = calibrated_reading(new, o.reading) - calibrated_reading(old, o.reading)
            o.reduced_g += change
            largest = max(largest, abs(change))
        self.compute_deltas()
        return largest

    def add_observation(self, observation: Observation, warn=None, ask_conversion=None) -> bool:
        """Insert a copy of the observation. Returns False when it was not added.

        warn(text) shows a message. ask_conversion() is called when a forward observation enters a reverse-only line
        and returns 'copy', 'transfer' or 'cancel'.
        """
        warn = warn or (lambda text: None)
        previous, stations = self.status_by_name(), list(self.stations)
        self.observations.append(observation.copy())
        if find_station(self.stations, observation.station.name) is None:
            if any(name != observation.instrument for name in self.instruments):
                warn(
                    "This gravity line has more than one instrument and the selected benchmark is not part of the other "
                    "instrument(s)!"
                )
                self.observations.pop()
                return False
            self.stations.append(find_station([o.station for o in self.observations], observation.station.name))

        if len(self.directions) == 2 and observation.direction == Direction.REVERSE:
            opposite = self.select(observation.instrument, Direction.FORWARD, include_inactive=True)
            if opposite and not any(o.station is observation.station for o in opposite):
                # the forward line needs the station too: one hour before its first observation
                observation.switch_direction()
                observation.timestamp = min(o.timestamp for o in opposite) - timedelta(hours=1)
                observation.epoch = epoch_of(observation.timestamp)
                self.add_observation(observation, warn, ask_conversion)
        elif (
            len(self.directions) == 1
            and self.default_direction == Direction.REVERSE
            and observation.direction == Direction.FORWARD
        ):
            answer = ask_conversion() if ask_conversion else "cancel"
            if answer not in ("copy", "transfer"):
                self.stations = stations  # without the new station, if there was one
                self.observations.pop()
                return False
            existing = self.select(observation.instrument, self.default_direction, include_inactive=True)
            for k, o in enumerate(existing, start=1):
                if answer == "transfer":
                    o.switch_direction()
                else:
                    new = o.copy()
                    new.switch_direction()
                    new.timestamp = min(e.timestamp for e in existing) - timedelta(hours=k)
                    new.epoch = epoch_of(new.timestamp)
                    self.observations.append(new)
            warn("Copy and flip done. Please remember to modify the observations accordingly!")
        self.sort_stations(previous)
        return True

    def delete_observations(self, observations) -> None:
        previous = self.status_by_name()
        self.observations = [o for o in self.observations if not any(o is d for d in observations)]
        self.sort_stations(previous)

    def replace_station(self, original_name: str, replacement: Station, calibrations: dict) -> None:
        """Update a station (same name) or replace it by another one in all its observations.

        The offset of the line is kept. When the position changes, the tide in reduced_g is corrected.
        calibrations: calibration table of every gravimeter, by name.
        """
        original = find_station(self.stations, original_name)
        previous = self.status_by_name()
        if find_station(self.stations, replacement.name) is None:
            replacement = replacement.copy()
            self.stations.append(replacement)
        elif original.name == replacement.name:
            replacement = replacement.copy()
            self.stations = [replacement if s is original else s for s in self.stations]
        else:
            replacement = find_station(self.stations, replacement.name)
        replacement.offset = original.offset

        recompute = False
        for o in self.observations:
            if o.station is original:
                change = gravity_tide(o.epoch, replacement.lat, replacement.lon, replacement.height) - gravity_tide(
                    o.epoch, original.lat, original.lon, original.height
                )
                o.change_station(replacement, calibrations.get(o.instrument))
                if np.isfinite(change) and change != 0:
                    o.reduced_g += change
                    recompute = True
        self.stations = [s for s in self.stations if s is not original]
        if previous is not None:
            previous = {
                (instrument, replacement.name if name == original_name else name): value
                for (instrument, name), value in previous.items()
            }
        self.sort_stations(previous)
        if recompute:
            self.compute_deltas()

    def suggested_file_name(self) -> str:
        """Name for a new file: line name and median date of the observations."""
        times = sorted(o.timestamp for o in self.observations)
        middle = len(times) // 2
        median = times[middle] if len(times) % 2 else times[middle - 1] + (times[middle] - times[middle - 1]) / 2
        return f"{self.line_name}-{median:%Y-%m-%d}"
