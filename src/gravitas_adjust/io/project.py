"""Project folder of the Python version.

    project.json              description, stations and AG stations
    instruments/<name>.json   calibration table of each gravimeter
    lines/<file name>.json    one gravity line per file
    backup/                   the previous version of each file
    recovery/                 work that was not saved, only while there is some (io/recovery.py)

The files are plain text (JSON); numbers are written with all their digits, so saving and opening changes nothing. How
they are written, so that no accident loses them, is in io/safe_files.py.
Projects of the MATLAB version (.mat) are imported into a new folder and are never changed.
"""

from __future__ import annotations

import itertools
import json
import math
import shutil
from datetime import datetime
from pathlib import Path

import numpy as np

from ..core.errors import GravitasError
from ..core.line import GravityLine
from ..core.observation import Direction, Observation
from ..core.station import NO_HEIGHT, Station, find_station
from .safe_files import backup_path, finish_pending, read, restore, write_files

VERSION = 1
_versions = itertools.count(1)  # one for each time that a line is read or saved
SAME_GRAVITY = 1e-6  # mGal: a smaller change of a reading is only the rounding of the computer
STATION_FIELDS = ("name", "lat", "lon", "height", "offset", "x", "y", "z", "absolute_g", "uncertainty")


# ----------------------------------------------------------------------- reading
def _read(path: Path, kind: str) -> dict:
    try:
        content = json.loads(read(path))
    except ValueError as problem:
        raise GravitasError(
            "unreadable", f"{path.name}: the file cannot be read (it is damaged or it is not a GRAVITAS file: {problem})"
        ) from problem
    if not isinstance(content, dict) or content.get("format") != kind:
        raise GravitasError("format", f"{path.name}: it is not a GRAVITAS file of this kind ({kind})")
    if content.get("version", 0) > VERSION:
        raise GravitasError("version", f"{path.name}: it was saved by a newer version of GRAVITAS; update the program")
    return content


def _number(value) -> float:
    return math.nan if value is None else float(value)


def _station_record(station: Station) -> dict:
    record = {name: getattr(station, name) for name in STATION_FIELDS}
    if station.has_height and abs(station.height) <= NO_HEIGHT:
        record["has_height"] = True  # a real height of zero; without this, zero means that it is not known
    return record | ({"frame": station.frame, "epoch": station.epoch} if station.frame else {})


def _station(record: dict) -> Station:
    optional = ("absolute_g", "uncertainty")
    values = {k: _number(record[k]) for k in STATION_FIELDS if k != "name" and k not in optional}
    values |= {k: None if record.get(k) is None else float(record[k]) for k in optional}
    epoch = record.get("epoch")
    return Station(
        name=record["name"], **values, frame=str(record.get("frame", "")), epoch=None if epoch is None else float(epoch),
        has_height=True if record.get("has_height") is True else None,
    )


# ----------------------------------------------------------------------- lines
def line_to_dict(line: GravityLine) -> dict:
    # stations used by observations but not in the list of the line go at the end
    stations = list(line.stations)
    for station in [o.station for o in line.observations] + [line.start_station, line.end_station]:
        if station is not None and not any(station is s for s in stations):
            stations.append(station)
    index = {id(s): k for k, s in enumerate(stations)}
    design = []
    for matrix in line.design:
        rows = []
        for row in matrix:
            first, second = np.flatnonzero(row == -1), np.flatnonzero(row == 1)
            if len(first) != 1 or len(second) != 1 or np.count_nonzero(row) != 2:
                raise GravitasError("design", f"Gravity line {line.line_name}: the design of the differences is not valid.")
            rows.append([int(first[0]), int(second[0])])
        design.append(rows)
    return {
        "format": "gravitas-line",
        "version": VERSION,
        "line_name": line.line_name,
        "comments": line.comments,
        "time_system": "UTC",
        "station_count": len(line.stations),
        "start": None if line.start_station is None else index[id(line.start_station)],
        "end": None if line.end_station is None else index[id(line.end_station)],
        "directions": [d.label for d in line.directions],
        "default_direction": None if line.default_direction is None else line.default_direction.label,
        "instruments": line.instruments,
        "stations": [_station_record(s) for s in stations],
        "observations": [
            {
                "station": index[id(o.station)],
                "instrument": o.instrument,
                "direction": o.direction.label,
                "time": o.timestamp.isoformat(),
                "readings": o.raw_data,
                "mean_reading": o.reading,
                "reduced_g": o.reduced_g,
                "epoch": o.epoch,
                "entered_time": o.entered_time,
            }
            for o in line.observations
        ],
        "status": line.status,
        "design": design,
        "drifts": line.drifts,
        "deltas": line.deltas,
        "residuals": line.residuals,
    }


def _calibration_record(name: str, calibration) -> dict:
    return {"format": "gravitas-gravimeter", "version": VERSION, "name": name, "calibration": calibration}


def line_from_dict(content: dict, file_name: str) -> GravityLine:
    direction = {d.label: d for d in Direction}
    line = GravityLine()
    stations = [_station(r) for r in content["stations"]]
    line.file_name = file_name
    line.version = next(_versions)
    line.line_name, line.comments = content["line_name"], content["comments"]
    line.stations = stations[: content["station_count"]]
    line.start_station = None if content["start"] is None else stations[content["start"]]
    line.end_station = None if content["end"] is None else stations[content["end"]]
    line.directions = [direction[d] for d in content["directions"]]
    line.default_direction = direction.get(content["default_direction"])
    line.instruments = list(content["instruments"])
    line.observations = [
        Observation(
            stations[o["station"]],
            o["instrument"],
            direction[o["direction"]],
            datetime.fromisoformat(o["time"]),
            [_number(v) for v in o["readings"]],
            _number(o["epoch"]),
            _number(o["mean_reading"]),
            _number(o["reduced_g"]),
            tuple(o["entered_time"]),
        )
        for o in content["observations"]
    ]
    line.status = np.array(content["status"], dtype=bool).reshape(len(content["status"]), -1)
    for rows in content["design"]:
        matrix = np.zeros((len(rows), len(line.stations)))
        for k, (first, second) in enumerate(rows):
            matrix[k, first], matrix[k, second] = -1, 1
        line.design.append(matrix)
    line.drifts = np.array([_number(v) for v in content["drifts"]])
    line.deltas = [np.array([_number(v) for v in values]) for values in content["deltas"]]
    line.residuals = [np.array([_number(v) for v in values]) for values in content["residuals"]]
    return line


# --------------------------------------------------------------------- project
class Project:
    """An open project: everything is in memory; each change is written to its file when it is saved."""

    def __init__(self, folder):
        self.folder = Path(folder)
        self.description = ""
        self.stations: list[Station] = []
        self.ag_stations: list[Station] = []
        self.instruments: dict[str, np.ndarray] = {}
        self.lines: list[GravityLine] = []

    @staticmethod
    def is_project(folder) -> bool:
        return (Path(folder) / "project.json").is_file()

    @staticmethod
    def is_matlab_project(folder) -> bool:
        return (Path(folder) / "database.mat").is_file()

    @classmethod
    def create(cls, folder, description="") -> "Project":
        project = cls(folder)
        if cls.is_project(folder) or cls.is_matlab_project(folder):
            raise GravitasError("exists", f"There is already a GRAVITAS project in {folder}.")
        for name in ("lines", "instruments"):
            (project.folder / name).mkdir(parents=True, exist_ok=True)
        project.description = description
        project.save_database()
        return project

    @classmethod
    def open(cls, folder, progress=None) -> "Project":
        """Open a project; when files cannot be read the error lists all of them and nothing is opened."""
        project = cls(folder)
        if not cls.is_project(folder):
            raise GravitasError("noProject", f"There is no GRAVITAS project in {folder} (file project.json not found).")
        finish_pending(project.folder)
        problems, damaged = [], []
        files = project._files("instruments") + project._files("lines")
        for k, path in enumerate([project.folder / "project.json", *files]):
            try:
                project._load(path)
            except GravitasError as problem:
                if problem.code in ("held", "version"):  # the file is good: its previous version must not replace it
                    raise
                problems.append(problem.message)
                damaged.append(path)
            if progress:
                progress(k, len(files))
        if problems:
            error = GravitasError("damaged", "\n".join(problems))
            error.files = damaged
            raise error
        return project

    def _load(self, path, source=None) -> None:
        """Read one file of the project into memory. source: read this copy of the file instead."""
        source = source or path
        try:
            if path.name == "project.json" and path.parent == self.folder:
                content = _read(source, "gravitas-project")
                stations = [_station(r) for r in content["stations"]]
                ag_stations = [_station(r) for r in content["ag_stations"]]
                self.description, self.stations, self.ag_stations = content["description"], stations, ag_stations
            elif path.parent.name == "instruments":
                content = _read(source, "gravitas-gravimeter")
                self.instruments[content["name"]] = np.array([_number(v) for v in content["calibration"]])
            else:
                self.lines.append(line_from_dict(_read(source, "gravitas-line"), path.stem))
        except (KeyError, TypeError, ValueError, IndexError, AttributeError) as problem:
            raise GravitasError(
                "damaged", f"{path.name}: the file is damaged (missing or wrong value: {problem})"
            ) from problem

    @classmethod
    def can_recover(cls, folder, files) -> bool:
        """Every one of these damaged files has a previous version that can be read."""
        try:
            for path in files:
                cls(folder)._load(path, backup_path(Path(folder), path))
        except GravitasError:
            return False
        return bool(files)

    @staticmethod
    def recover(folder, files) -> None:
        for path in files:
            restore(Path(folder), path)

    @classmethod
    def lost_database(cls, folder) -> bool:
        """The folder has the lines of a project, but its project.json is missing and the previous version is there."""
        path = Path(folder) / "project.json"
        return not path.exists() and cls.can_recover(folder, [path])

    @classmethod
    def import_matlab(cls, source, folder, progress=None) -> "Project":
        """New project with the content of a MATLAB project. The MATLAB files are only read."""
        from .matlab_project import read_database, read_instrument, read_line

        source = Path(source)
        if not cls.is_matlab_project(source):
            raise GravitasError("noProject", f"There is no MATLAB GRAVITAS project in {source} (database.mat not found).")
        problems, instruments, lines = [], {}, []
        try:
            stations, ag_stations, description = read_database(source / "database.mat")
        except GravitasError as problem:
            problems.append(problem.message)
        instrument_files = cls._matlab_files(source / "instruments")
        line_files = cls._matlab_files(source / "lines")
        total = len(instrument_files) + len(line_files)
        for k, path in enumerate(instrument_files + line_files, start=1):
            try:
                if path.parent.name == "instruments":
                    name, table = read_instrument(path)
                    instruments[name] = table
                else:
                    lines.append(read_line(path))
            except GravitasError as problem:
                problems.append(problem.message)
            if progress:
                progress(k, total + len(line_files))
        if problems:
            raise GravitasError("damaged", "\n".join(problems))
        folder = Path(folder)
        if folder.exists():
            raise GravitasError("exists", f"The folder {folder} already exists.")
        # it gets its name when it is complete: a stopped import never looks like a project
        unfinished = folder.with_name(folder.name + "_unfinished")
        if unfinished.exists():
            shutil.rmtree(unfinished)
        try:
            project = cls.create(unfinished, description)
            project.stations, project.ag_stations = stations, ag_stations
            project.instruments, project.lines = instruments, lines
            project.save_database()
            for name in instruments:
                project.save_instrument(name)
            for k, line in enumerate(lines, start=1):
                project._write_line(line)
                if progress:
                    progress(total + k, total + len(lines))
            shutil.rmtree(unfinished / "backup", ignore_errors=True)
            unfinished.rename(folder)
        except BaseException:
            shutil.rmtree(unfinished, ignore_errors=True)
            raise
        project.folder = folder
        return project

    @staticmethod
    def _matlab_files(folder) -> list[Path]:
        return sorted(p for p in Path(folder).glob("*.mat") if not p.name.startswith("."))

    def _files(self, kind) -> list[Path]:
        return sorted(p for p in (self.folder / kind).glob("*.json") if not p.name.startswith("."))

    # ------------------------------------------------------------------ saving
    def _database(self) -> dict:
        return {
            "format": "gravitas-project",
            "version": VERSION,
            "description": self.description,
            "stations": [_station_record(s) for s in self.stations],
            "ag_stations": [_station_record(s) for s in self.ag_stations],
        }

    def save_database(self) -> None:
        write_files(self.folder, {self.folder / "project.json": self._database()})

    def save_instrument(self, name: str) -> None:
        content = _calibration_record(name, self.instruments[name])
        write_files(self.folder, {self.folder / "instruments" / f"{name}.json": content})

    def lines_to_recalibrate(self, name: str, calibration) -> list[GravityLine]:
        """Copies of the saved lines whose readings change with this calibration table, already converted with it.

        An error, with the readings, when some of them are outside the table.
        """
        limit, outside, changed = 100.0 * (len(calibration) - 1), [], []
        for line in self.lines:
            found = [o for o in line.observations if o.instrument == name]
            wrong = [o for o in found if not 0 <= o.reading <= limit]
            outside += [f"gravity line {line.file_name}, station {o.station.name}: {o.reading:.3f}" for o in wrong]
            if found and not wrong:
                new = line.deep_copy()
                if new.recalibrate(name, self.instruments[name], calibration) > SAME_GRAVITY:
                    changed.append(new)
        if outside:
            more = [f"... and {len(outside) - 12} more"] if len(outside) > 12 else []
            raise GravitasError(
                "calibration_error",
                f"The new calibration goes from 0 to {limit:.0f} counter units, and these saved readings of gravimeter "
                f"{name} are outside it:\n" + "\n".join(outside[:12] + more) + "\n\nNothing was saved. Check that you "
                "pasted the complete table.",
            )
        return changed

    def save_calibration(self, name: str, calibration, lines) -> None:
        """Save the calibration of a gravimeter and the lines converted with it: all the files change, or none."""
        contents = {self.folder / "instruments" / f"{name}.json": _calibration_record(name, calibration)}
        contents |= {self.folder / "lines" / f"{line.file_name}.json": line_to_dict(line) for line in lines}
        write_files(self.folder, contents)
        self.instruments[name] = calibration
        new = {line.file_name: line for line in lines}
        for line in lines:
            line.version = next(_versions)
        self.lines = [new.get(line.file_name, line) for line in self.lines]

    def lines_using(self, instrument: str) -> list[str]:
        return [line.file_name for line in self.lines if instrument in line.instruments]

    def remove_instrument(self, name: str) -> None:
        used = self.lines_using(name)
        if used:
            raise GravitasError(
                "inUse", f"Gravimeter {name} is used by {len(used)} saved gravity line(s): {', '.join(used)}."
            )
        try:
            (self.folder / "instruments" / f"{name}.json").unlink(missing_ok=True)
        except OSError as problem:
            raise GravitasError(
                "write", f"The calibration file of {name} cannot be deleted: {problem.strerror or problem}."
            ) from problem
        self.instruments.pop(name, None)

    def line_path(self, line: GravityLine) -> Path:
        return self.folder / "lines" / f"{line.file_name or line.suggested_file_name()}.json"

    def save_line(self, line: GravityLine, overwrite=False) -> Path:
        """Save a line; it keeps its file name, also when its stations or times changed.

        Two windows can have the same line open. The changes that the other one saved are lost only with overwrite, and
        the coordinates that were updated meanwhile are always kept.
        """
        saved = next((other for other in self.lines if line.file_name and other.file_name == line.file_name), None)
        if saved is not None and saved.version != line.version and not overwrite:
            raise GravitasError(
                "changedElsewhere",
                f"Gravity line {line.line_name} was changed and saved in another window after it was opened in this one.",
            )
        newest = self.stations if saved is None else saved.stations
        for station in list(line.stations):
            new = find_station(newest, station.name)
            if new is not None and (new.x, new.y, new.z) != (station.x, station.y, station.z):
                line.replace_station(station.name, new, self.instruments)
        line.compute_deltas()
        previous = line.file_name
        line.file_name = line.file_name or line.suggested_file_name()
        try:
            path = self._write_line(line)
        except GravitasError:
            line.file_name = previous
            raise
        line.version = next(_versions)
        for k, other in enumerate(self.lines):
            if other.file_name == line.file_name:
                self.lines[k] = line
                break
        else:
            self.lines.append(line)
            self.lines.sort(key=lambda saved: saved.file_name)
        return path

    def _write_line(self, line: GravityLine) -> Path:
        path = self.folder / "lines" / f"{line.file_name}.json"
        write_files(self.folder, {path: line_to_dict(line)})
        return path

    def update_stations(self, stations) -> list[str]:
        """Add new stations and update the coordinates of the others, in the database and in the saved lines.

        Every line is updated in memory first; the files are written only when all the updates worked, and all of them
        change or none does. Returns the names of the lines that changed.
        """
        lines = list(self.lines)
        changed = set()
        for station in stations:
            if find_station(self.stations, station.name) is None:
                continue
            for k, line in enumerate(lines):
                if find_station(line.stations, station.name) is None:
                    continue
                if k not in changed:
                    lines[k] = line = line.deep_copy()
                    changed.add(k)
                try:
                    line.replace_station(station.name, station, self.instruments)
                    line.compute_deltas()
                except Exception as problem:
                    raise GravitasError(
                        "UpdateBenchmarks",
                        f"Benchmark {station.name} could not be updated in gravity line {line.line_name} ({problem}). "
                        "Nothing was saved.",
                    ) from problem
        number, previous = len(self.stations), [(s, s.copy()) for s in self.stations + self.ag_stations]
        for station in stations:
            known = find_station(self.stations, station.name)
            if known is None:
                self.stations.append(station.copy())
            else:
                known.update_coordinates(station)
            ag = find_station(self.ag_stations, station.name)
            if ag is not None and ag is not known:
                ag.update_coordinates(station)
        contents = {self.folder / "lines" / f"{lines[k].file_name}.json": line_to_dict(lines[k]) for k in sorted(changed)}
        try:
            write_files(self.folder, contents | {self.folder / "project.json": self._database()})
        except GravitasError:
            del self.stations[number:]
            for station, before in previous:
                vars(station).update(vars(before))
            raise
        self.lines = lines
        return [lines[k].line_name for k in sorted(changed)]
