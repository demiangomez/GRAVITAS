"""List of stations: choose one for a line, or add, edit and delete them (MATLAB fg_find_benchmark)."""

from __future__ import annotations

import math

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QDialog,
    QFrame,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QListWidget,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from ..core.coordinates import great_circle
from ..core.distance import geodesic_distance
from ..core.errors import GravitasError
from ..core.station import Station, find_station
from ..io.ppp import read_ppp
from . import background, theme
from .common import MARK, button, dialogs, fill_list, number, save_first

NEAR_KM = 80
FAR = 2000.0  # m, the limit of the update from a text file (core.coordinates)
ONE_YEAR = 1.0  # between the epochs of two stations: they were measured in different campaigns
MOST = 12  # rows shown in a message
FILE_COLUMNS = ("1. Station", "2. Ignored", "3. X (m)", "4. Y (m)", "5. Z (m)")
FILE_EXAMPLE = ("sy05", "2026", "614765.6760", "-4841473.3168", "4093095.7842")  # of the example network


def known(station) -> bool:
    """A new station is at latitude and longitude zero until somebody gives its coordinates."""
    return (station.lat, station.lon) != (0, 0)


def shift(station, result) -> float:
    return great_circle(station.lat, station.lon, result.lat, result.lon)


def shift_text(station, result) -> str:
    if not known(station):
        return f"Station {station.name} had no coordinates."
    heights = f"{station.height:.3f} to {result.height:.3f} m" if station.has_height else f"{result.height:.3f} m"
    text = f"Station {station.name} moves {shift(station, result):.1f} m, height {heights}."
    return f"ATTENTION: {text}" if shift(station, result) > FAR else text


def result_station(result) -> Station:
    made = Station.from_coordinates("", result.lat, result.lon, result.height, has_height=True)
    made.frame, made.epoch = result.frame, round(result.year, 4)
    return made


class StationsDialog(QDialog):
    """With near=(lat, lon) it is used to choose a station (self.chosen); without it, to edit the list."""

    def __init__(self, project, near=None, parent=None):
        super().__init__(parent)
        self.project = project
        self.near = near if near and near != (0, 0) else None
        self.choosing = near is not None
        self.setWindowTitle("Select Benchmark or Create New" if self.choosing else "Benchmarks")
        self.stations = [s.copy() for s in project.stations]  # nothing changes in the project until it is accepted
        self.modified: dict[str, Station] = {}
        self.chosen: Station | None = None
        self.search = QLineEdit()
        self.search.setObjectName("txtSearch")
        self.search.textEdited.connect(self.find)
        self.list = QListWidget()
        self.list.setObjectName("lstBenchmarks")
        self.list.currentRowChanged.connect(lambda _: self.show_station())
        self.list.itemDoubleClicked.connect(lambda _: self.finish())
        self.hide_far = QCheckBox("Hide unlikely benchmarks")
        self.hide_far.setToolTip("Put the nearest benchmarks first, in green those within 80 km")
        self.hide_far.setObjectName("chkHide")
        self.hide_far.setVisible(self.near is not None)
        self.hide_far.toggled.connect(lambda _: self.fill(self.name()))

        self.group = QGroupBox("Benchmark Metadata")
        grid = QGridLayout(self.group)
        self.boxes = {}
        for column, names in enumerate((("lat", "lon", "height"), ("x", "y", "z"))):
            for row, name in enumerate(names):
                label = {"lat": "Latitude [deg]", "lon": "Longitude [deg]", "height": "Height [m]"}
                box = self.boxes[name] = QLineEdit()
                box.setObjectName({"height": "txtHeight"}.get(name, f"txt{name.capitalize()}"))
                box.editingFinished.connect(lambda name=name: self.edited(name))
                grid.addWidget(QLabel(label.get(name, f"{name.upper()} [m]")), 2 * row, 2 * column)
                grid.addWidget(box, 2 * row + 1, 2 * column)
        grid.addWidget(button(">>", "cmdLLA2XYZ", self.from_ellipsoidal, "Compute X, Y, Z"), 3, 1)
        grid.addWidget(button("<<", "cmdXYZ2LLA", self.from_xyz, "Compute latitude, longitude, height"), 5, 1)
        grid.addWidget(
            button("Load CSRS-PPP results...", "cmdPPP", self.load_ppp,
                   "Take the coordinates from the .zip or .sum files of the CSRS-PPP online service: one file for the "
                   "selected station, or several files, each one for the station with its name"),
            6, 0, 1, 3,
        )
        delete = button("Delete current Benchmark...", "cmdDeleteBenckmark", self.delete)
        delete.setVisible(not self.choosing)
        right = QVBoxLayout()
        right.addWidget(self.group)
        right.addStretch(1)
        right.addWidget(delete)
        right.addWidget(button("New Benchmark...", "cmdNew", self.create_station))
        text = "Select Benchmark" if self.choosing else "Save and Exit"
        right.addWidget(button(text, "cmdSelect", self.finish, primary=True))
        left = QVBoxLayout()
        left.addWidget(QLabel("Search Benchmark"))
        left.addWidget(self.search)
        left.addWidget(self.hide_far)
        left.addWidget(self.list, 1)
        layout = QHBoxLayout(self)
        layout.addLayout(left, 1)
        layout.addLayout(right, 2)
        self.resize(760, 520)
        self.fill()

    # ------------------------------------------------------------------- list
    def fill(self, current=None):
        sorted_by_distance = self.near is not None and self.hide_far.isChecked()
        distance = {}
        if sorted_by_distance:
            lat, lon = self.near
            distance = {id(s): geodesic_distance(s.lat, s.lon, lat, lon) / 1000 for s in self.stations}
        self.stations.sort(key=lambda s: (distance.get(id(s), 0), s.name))
        texts, colours = [], {}
        ag_names = {s.name for s in self.project.ag_stations}
        for row, s in enumerate(self.stations):
            text = s.name
            if distance.get(id(s), math.inf) <= NEAR_KM:
                text, colours[row] = f"{s.name} ({distance[id(s)]:.0f} km)", theme.SUCCESS
            elif s.name in ag_names:
                text, colours[row] = f"{s.name} (absolute)", MARK
            texts.append(text)
        names = [s.name for s in self.stations]
        row = names.index(current) if current in names else 0 if names else None
        fill_list(self.list, texts, colours=colours, current=row)
        self.show_station()

    def find(self, text):
        """Go to the first station whose name starts with the text."""
        text = text.strip().lower()
        for row, s in enumerate(self.stations):
            if text and s.name.lower().startswith(text):
                self.list.setCurrentRow(row)
                return

    def station(self) -> Station | None:
        row = self.list.currentRow()
        return self.stations[row] if 0 <= row < len(self.stations) else None

    def name(self) -> str:
        return self.station().name if self.station() else ""

    def show_station(self):
        s = self.station()
        self.group.setTitle(f"Benchmark Metadata: {s.name}" if s else "Benchmark Metadata")
        for name, box in self.boxes.items():
            decimals = 8 if name in ("lat", "lon") else 3
            shown = s and (name != "height" or s.has_height)
            box.setText(f"{getattr(s, name):.{decimals}f}" if shown else "")
            box.setModified(False)

    # ------------------------------------------------------------ coordinates
    def edited(self, name):
        if not self.boxes[name].isModified():
            return
        self.boxes[name].setModified(False)
        if name in ("lat", "lon", "height"):
            self.from_ellipsoidal()
        else:
            self.from_xyz()

    def _selected(self) -> bool:
        if self.station() is None:
            dialogs.info(self, "No station", "There are no stations in the list. Press New to create a station first.")
        return self.station() is not None

    def from_ellipsoidal(self):
        if not self._selected():
            return
        texts = [self.boxes[k].text() for k in ("lat", "lon", "height")]
        has_height = bool(texts[2].strip())  # an empty box: the height is not known
        lat, lon, height = number(texts[0]), number(texts[1]), number(texts[2]) if has_height else 0.0
        if not (abs(lat) <= 90 and -180 <= lon <= 360 and abs(height) < 1e4):
            self._not_changed(
                "Latitude, longitude and height must be numbers (latitude -90 to 90, longitude -180 to 360, height in "
                f'm). Entered: "{texts[0]}", "{texts[1]}", "{texts[2]}". Nothing was changed.'
            )
            return
        self._update(Station.from_coordinates("", lat, lon, height, has_height=has_height))

    def from_xyz(self):
        if not self._selected():
            return
        s, texts = self.station(), [self.boxes[k].text() for k in ("x", "y", "z")]
        if not s.has_height and texts == [f"{getattr(s, k):.3f}" for k in ("x", "y", "z")]:
            return  # X, Y, Z of height zero, only for the computations: nothing was typed
        xyz = [number(t) for t in texts]
        if not 6.3e6 <= math.hypot(*xyz) <= 6.4e6:
            self._not_changed(
                "X, Y and Z must be geocentric coordinates in m (distance to the Earth's centre about 6.37e6 m). "
                f'Entered: "{texts[0]}", "{texts[1]}", "{texts[2]}". Nothing was changed.'
            )
            return
        self._update(Station.from_coordinates("", *xyz))

    def _not_changed(self, text):
        self.show_station()  # before the message: losing the focus must not check the text again
        dialogs.error(self, "Coordinates not changed", text)

    def _update(self, new):
        s = self.station()
        s.update_coordinates(new)
        self.modified[s.name] = s
        self.show_station()

    def load_ppp(self):
        """One result: for the selected station. Several: each one for the station with its name."""
        if not self._selected():
            return
        paths = dialogs.open_files(
            self, "Choose the CSRS-PPP results", "CSRS-PPP results (*.zip *.sum *.ZIP *.SUM);;All files (*)"
        )
        if not paths:
            return

        def read(progress):
            results, problems = [], []
            for k, path in enumerate(paths):
                progress(k, len(paths), f"Reading {k + 1} of {len(paths)} results...")
                try:
                    results += read_ppp(path)
                except GravitasError as problem:
                    problems.append(problem.message)
            return results, problems

        try:
            results, problems = background.run(self, "CSRS-PPP", "Reading the results...", read, can_cancel=True)
        except background.Cancelled:
            return
        if not results:
            dialogs.error(self, "Coordinates not changed", "\n\n".join(problems[:5]))
        elif len(results) == 1 and not problems:
            self.use_result(results[0])
        else:
            self.use_results(results, problems)

    def use_result(self, result):
        s = self.station()
        text = f"{result.describe()}\n\n{shift_text(s, result)}"
        other = next((k for n in result.names if (k := find_station(self.stations, n)) is not None), None)
        if other is not None and other is not s:
            text += f"\nATTENTION: the names in the file are those of station {other.name}, not of {s.name}."
        answer = dialogs.question(
            self, "Coordinates from CSRS-PPP", f"{text}\n\nUse these coordinates for station {s.name}?",
            ["Use them", "Cancel"], "Cancel",
        )
        if answer == "Use them":
            self._update(result_station(result))
            self.tell_frames()

    def use_results(self, results, problems):
        chosen, left = {}, [f"Not read: {text}" for text in problems]
        for result in results:
            found = {k.name: k for n in result.names if (k := find_station(self.stations, n)) is not None}
            if len(found) != 1:
                why = "is of no station of this project" if not found else f"could be of {' or '.join(found)}"
                left.append(f"{result.file_name} (marker {result.marker or 'not given'}) {why}.")
            else:
                chosen.setdefault(*found, []).append(result)
        for name in [n for n, several in chosen.items() if len(several) > 1]:
            files = ", ".join(r.file_name for r in chosen.pop(name))
            left.append(f"Station {name} has more than one result ({files}). Load the one to use by itself.")
        for name in list(chosen):
            (result,) = chosen[name]
            s = find_station(self.stations, name)
            if known(s) and shift(s, result) > FAR:
                del chosen[name]
                left.append(f"{result.file_name}: {shift_text(s, result)} Load it by itself if it is right.")
        rows = [
            f"{name}: {r.file_name}, {r.frame}, {r.year:.2f}. {shift_text(find_station(self.stations, name), r)}"
            for name, (r,) in sorted(chosen.items())
        ]
        text = "\n".join(rows[:MOST] + ([f"... and {len(rows) - MOST} more."] if len(rows) > MOST else []))
        others = "\n".join(left[:MOST] + ([f"... and {len(left) - MOST} more."] if len(left) > MOST else []))
        if not chosen:
            dialogs.error(self, "Coordinates not changed", f"No result can be used.\n\n{others}")
            return
        accept = f"Use {len(chosen)} result{'s' if len(chosen) != 1 else ''}"
        answer = dialogs.question(
            self, "Coordinates from CSRS-PPP",
            f"{text}\n\n" + (f"NOT USED:\n{others}\n\n" if left else "")
            + "The names were taken from the marker and the name of each file. The project changes when you press Save and "
            "Exit.",
            [accept, "Cancel"], "Cancel",
        )
        if answer != accept:
            return
        for name, (result,) in chosen.items():
            s = find_station(self.stations, name)
            s.update_coordinates(result_station(result))
            self.modified[name] = s
        self.fill(self.name())
        self.tell_frames()

    def tell_frames(self):
        """Notice when the coordinates of CSRS-PPP in this project are not in one frame, or are of different years."""
        dated = [s for s in self.stations if s.frame and s.epoch is not None]
        frames = {f: [s.name for s in dated if s.frame == f] for f in sorted({s.frame for s in dated})}
        years = [s.epoch for s in dated]
        if len(frames) > 1 or (years and max(years) - min(years) > ONE_YEAR):
            groups = "; ".join(f"{f}: {len(names)} ({', '.join(names[:4])}{', ...' if len(names) > 4 else ''})"
                               for f, names in frames.items())
            dialogs.tell(
                self, "Coordinates in different frames or epochs",
                f"Stations with coordinates of CSRS-PPP: {groups}. Epochs {min(years):.2f} to {max(years):.2f}. Use the "
                "same frame for all of them if you can: a difference of 1 cm in the height is 0.003 mGal in the gravity.",
                careful=True,
            )

    # -------------------------------------------------------- new and deleted
    def create_station(self):
        name = dialogs.text(self, "New Benchmark", "Enter the new benchmark name:")
        if name is None:
            return
        name = name.strip().lower()
        if not name or any(c.isspace() for c in name):
            dialogs.warning(
                self, "New Benchmark",
                "Type a name without spaces (4 characters, as in the files with the gravity readings).",
            )
            return
        if find_station(self.stations, name) is not None:
            dialogs.warning(self, "New Benchmark", "The name entered already exists in the database")
        else:
            station = Station.from_coordinates(name, 0.0, 0.0, 0.0)
            self.stations.append(station)
            self.modified[name] = station
        self.fill(name)

    def delete(self):
        if not self._selected():
            return
        name = self.name()
        used = [line.line_name for line in self.project.lines if find_station(line.stations, name) is not None]
        if used:
            dialogs.info(
                self, "Benchmark in use", f"This benchmark is in use in gravity line {used[0]}. Remove it and try again!"
            )
            return
        row = self.list.currentRow()
        previous = self.project.stations, self.project.ag_stations
        self.project.stations = [s for s in self.project.stations if s.name != name]
        self.project.ag_stations = [s for s in self.project.ag_stations if s.name != name]
        try:
            self.project.save_database()
        except GravitasError as problem:
            self.project.stations, self.project.ag_stations = previous
            dialogs.error(self, "Benchmark not deleted", problem.message)
            return
        self.modified.pop(name, None)
        self.stations = [s for s in self.stations if s.name != name]
        self.fill(self.stations[min(row, len(self.stations) - 1)].name if self.stations else None)

    def reject(self):
        if self.modified:
            what = "These stations have changes that were not saved: " + ", ".join(sorted(self.modified)) + "."
            if not save_first(self, what, self.save_changes):
                return
            self.modified.clear()
        super().reject()

    def save_changes(self) -> bool:
        if self.modified:
            try:
                changed = list(self.modified.values())
                background.run(
                    self, "Benchmarks", "Updating the stations and their gravity lines...",
                    lambda progress: self.project.update_stations(changed),
                )
            except GravitasError as problem:
                dialogs.error(self, "Benchmarks not saved", problem.message)
                return False
            self.modified.clear()
        return True

    def finish(self):
        """Write the changes to the project and to its saved lines, and close."""
        if not self.save_changes():
            return
        if self.choosing and self.station() is not None:
            self.chosen = find_station(self.project.stations, self.name())
        self.accept()


class CoordinatesDialog(QDialog):
    """How the file with the coordinates of many stations must be, before the window of the system asks for it."""

    def __init__(self, project, parent):
        super().__init__(parent)
        self.setWindowTitle("GRAVITAS - Station coordinates")
        self.table = self._example()
        missing = sum(not s.has_height for s in project.stations)
        state, rule = self.state(missing)
        card = QFrame()
        card.setProperty("role", "card")
        inside = QVBoxLayout(card)
        inside.setContentsMargins(16, 12, 16, 12)
        inside.setSpacing(4)
        for part in (self._text("THIS PROJECT", "caption"), theme.section(state), self._text(rule)):
            inside.addWidget(part)
        buttons = QHBoxLayout()
        buttons.addStretch(1)
        buttons.addWidget(button("Cancel", "cmdCancel", self.reject))
        choose = button("Choose file...", "cmdChooseFile", self.accept, primary=True)
        choose.setDefault(True)
        choose.setEnabled(missing > 0)
        buttons.addWidget(choose)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(24, 20, 24, 20)
        layout.setSpacing(8)
        layout.addWidget(card)
        layout.addSpacing(12)
        for part in (
            self._text("FILE TO LOAD", "caption"),
            self._text("The file must have one row for each station and no header, with the columns separated by spaces:"),
            self.table,
            self._text(
                "Column 2 must be there, but it is not read (for example, the year). X, Y and Z are geocentric.",
                "secondary",
            ),
        ):
            layout.addWidget(part)
        layout.addSpacing(6)
        layout.addLayout(buttons)
        self.setFixedWidth(640)
        choose.setFocus()

    @staticmethod
    def _text(text, role=None) -> QLabel:
        label = QLabel(text)
        label.setWordWrap(True)
        if role:
            label.setProperty("role", role)
        return label

    @staticmethod
    def state(missing) -> tuple[str, str]:
        if missing == 1:
            return (
                "There is 1 station in this project with no ellipsoidal height.",
                "Only this station can be updated from a file.",
            )
        return (
            f"There are {missing} stations in this project with no ellipsoidal height.",
            "Only these stations can be updated from a file." if missing else "To edit a station, use the Benchmarks menu.",
        )

    @staticmethod
    def _example() -> QTableWidget:
        table = QTableWidget(2, len(FILE_COLUMNS))
        table.setHorizontalHeaderLabels(FILE_COLUMNS)
        for column, text in enumerate(FILE_EXAMPLE):
            table.setItem(0, column, QTableWidgetItem(text))
            table.setItem(1, column, QTableWidgetItem("..."))
        table.setObjectName("tblFileExample")
        table.setAccessibleName("Example of the file")
        table.verticalHeader().hide()
        table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        table.setSelectionMode(QAbstractItemView.SelectionMode.NoSelection)
        table.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        table.resizeRowsToContents()
        table.setFixedHeight(table.horizontalHeader().sizeHint().height() + table.verticalHeader().length() + 14)
        return table
