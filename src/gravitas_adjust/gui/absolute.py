"""Absolute gravity stations (MATLAB fg_absolute). Nothing is written until the lower Save is pressed."""

from __future__ import annotations

import math

from PySide6.QtWidgets import (
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLineEdit,
    QListWidget,
    QSplitter,
    QVBoxLayout,
    QWidget,
)

from ..core.errors import GravitasError
from ..core.station import find_station
from . import theme
from .common import button, dialogs, fill_list, number
from .map_view import MapView

# surface gravity in mGal: WGS84 normal gravity from equator to pole, up to 9000 m, plus or minus 500 mGal
LOWEST = 978032.5 - 0.3086 * 9000 - 500
HIGHEST = 983218.5 + 500
NO_STATIONS = (
    "There are no stations in this project yet. Stations are created when gravity lines are loaded (Lines > Add/Edit "
    "gravity line)."
)


def shown(value) -> str:
    """Value for a text box; empty when there is none."""
    return "" if value is None or math.isnan(value) else repr(float(value))


class AbsoluteWindow(QWidget):
    title = "Absolute gravity points"

    def __init__(self, main):
        super().__init__()
        self.main, self.project = main, main.project
        # station name: [gravity, uncertainty]; a copy, so Cancel changes nothing
        self.values = {s.name: [s.absolute_g, s.uncertainty] for s in self.project.ag_stations}
        self.ag_list, self.station_list = QListWidget(), QListWidget()
        self.ag_list.setObjectName("lstAbsBenchmarks")
        self.station_list.setObjectName("lstAllBench")
        self.ag_list.currentRowChanged.connect(lambda _: self.ag_selected())
        self.ag_list.itemClicked.connect(lambda _: self.ag_selected())
        self.station_list.currentRowChanged.connect(lambda _: self.station_selected())
        self.gravity, self.uncertainty = QLineEdit(), QLineEdit()
        self.gravity.setObjectName("txtAbsGrav")
        self.uncertainty.setObjectName("txtUncert")

        form = QFormLayout()
        form.addRow("Absolute Gravity [mGal]", self.gravity)
        form.addRow("Uncertainty [mGal]", self.uncertainty)
        form.addRow(button("Save value", "cmdSaveValue", self.save_value))
        top = QHBoxLayout()
        top.addWidget(self.ag_list, 1)
        top.addLayout(form, 1)

        group = QGroupBox("Available Gravity Benchmarks")
        buttons = QVBoxLayout()
        buttons.addWidget(button("Add as Absolute Benchmark", "cmdAdd", self.add))
        buttons.addWidget(button("Remove as Absolute Benchmark", "cmdRemove", self.remove))
        buttons.addStretch(1)
        buttons.addWidget(button("Select from map (click)", "cmdSelectMap", self.select_on_map))
        inside = QHBoxLayout(group)
        inside.addWidget(self.station_list, 1)
        inside.addLayout(buttons, 1)

        bottom = QHBoxLayout()
        bottom.addWidget(button("Save", "cmdSave", self.save, primary=True))
        bottom.addWidget(button("Cancel", "cmdCancel", self.cancel))
        left = QWidget()
        column = QVBoxLayout(left)
        column.addWidget(theme.section("Absolute Gravity Benchmarks"))
        column.addLayout(top, 1)
        column.addWidget(group, 2)
        column.addLayout(bottom)
        self.map = MapView(self.project.stations)
        self.map.draw_stations(lambda s: s.name in self.values)
        split = QSplitter()
        split.addWidget(left)
        split.addWidget(self.map)
        split.setStretchFactor(1, 1)
        QVBoxLayout(self).addWidget(split)
        self.resize(1200, 700)
        fill_list(self.station_list, sorted(s.name for s in self.project.stations))
        self.fill()

    def opened(self):
        if not self.project.stations:
            dialogs.warning(
                self, "No stations",
                "There are no stations in this project yet.\n\nStations are created when gravity lines are loaded. Load "
                "the lines first (Lines > Add/Edit gravity line), then add the absolute gravity stations here.",
            )

    def fill(self, current=None):
        names = sorted(self.values)
        fill_list(self.ag_list, names, current=names.index(current) if current in names else None)
        self.show_values()

    def selected_ag(self) -> str:
        item = self.ag_list.currentItem()
        return item.text() if item else ""

    def show_values(self):
        gravity, uncertainty = self.values.get(self.selected_ag(), (None, None))
        self.gravity.setText(shown(gravity))
        self.uncertainty.setText(shown(uncertainty))

    def ag_selected(self):
        if self.selected_ag():
            self.show_values()
            self.map.select_stations([self.selected_ag()])

    def station_selected(self):
        if self.station_list.currentItem():
            self.map.select_stations([self.station_list.currentItem().text()])

    def add(self):
        if not self.project.stations:
            dialogs.info(self, "No stations", NO_STATIONS)
            return
        if not self.station_list.currentItem():
            dialogs.info(
                self, "No station selected",
                "Select a station in Available Gravity Benchmarks, then press Add as Absolute Benchmark.",
            )
            return
        name = self.station_list.currentItem().text()
        self.values.setdefault(name, [None, None])
        self.fill(name)
        self.redraw(name)

    def remove(self):
        if not self.values:
            dialogs.info(self, "Nothing to remove", "There are no absolute gravity stations to remove.")
            return
        if not self.selected_ag():
            dialogs.info(self, "No AG station selected", "Select an AG station in the upper list, then press Remove.")
            return
        row = self.ag_list.currentRow()
        del self.values[self.selected_ag()]
        names = sorted(self.values)
        self.fill(names[min(row, len(names) - 1)] if names else None)
        self.redraw(self.selected_ag())

    def redraw(self, name):
        self.map.draw_stations(lambda s: s.name in self.values)
        self.map.select_stations([name])

    def select_on_map(self):
        if not self.project.stations:
            dialogs.info(self, "No stations", NO_STATIONS)
            return
        self.map.pick_once(self.picked)

    def picked(self, x, y):
        station = self.map.station_at(x, y)
        if station is not None:
            self.station_list.setCurrentRow(sorted(s.name for s in self.project.stations).index(station.name))

    def save_value(self) -> bool:
        if not self.values:
            dialogs.info(
                self, "No AG stations",
                "There are no AG stations yet. Select a station in Available Gravity Benchmarks and press Add as "
                "Absolute Benchmark first.",
            )
            return False
        name = self.selected_ag()
        if not name:
            dialogs.info(
                self, "No AG station selected",
                "Select an AG station in the list, type its absolute gravity and uncertainty, then press Save value.",
            )
            return False
        gravity, uncertainty = number(self.gravity.text()), number(self.uncertainty.text())
        problems = []
        if not LOWEST <= gravity <= HIGHEST:
            problems.append(
                f'Absolute gravity "{self.gravity.text().strip()}": type the value in mGal, between {LOWEST:.0f} and '
                f"{HIGHEST:.0f} mGal (the range of gravity at the Earth's surface; for example 977654.321, not "
                "9.77654321 m/s2)."
            )
        if not 0 < uncertainty < math.inf:
            problems.append(
                f'Uncertainty "{self.uncertainty.text().strip()}": type a number larger than 0, in mGal (for example '
                "0.005)."
            )
        if problems:
            dialogs.warning(
                self, "Values not changed",
                f"The values of station {name} were not changed:\n\n" + "\n".join(problems),
            )
            return False
        self.values[name] = [gravity, uncertainty]
        self.window().statusBar().showMessage(f"Values of {name} accepted; press Save to write the project.", 8000)
        return True

    def pending(self) -> bool:
        """The boxes show something different from the accepted values of the selected station."""
        name = self.selected_ag()
        if not name:
            return False
        texts = self.gravity.text().strip(), self.uncertainty.text().strip()
        return texts != tuple(shown(v) for v in self.values[name])

    def unsaved(self) -> str:
        saved = {s.name: [s.absolute_g, s.uncertainty] for s in self.project.ag_stations}
        return "The absolute gravity stations have changes that were not saved." * (self.pending() or self.values != saved)

    def save_all(self) -> bool:
        return self.save()

    def drafts(self) -> dict[str, dict]:
        if not self.unsaved():
            return {}
        return {"absolute_gravity": {"format": "gravitas-draft", "kind": "ag_values", "values": self.values}}

    def recover(self, values):
        self.values = values
        self.fill()
        self.redraw("")

    def cancel(self):
        self.window().discard = True
        self.window().close()

    def save(self) -> bool:
        if self.pending() and not self.save_value():
            return False  # typed values that were never accepted are not lost without a word
        known = {s.name for s in self.project.stations + self.project.ag_stations}
        gone = [name for name in self.values if name not in known]
        if gone:
            self.values = {name: value for name, value in self.values.items() if name in known}
            self.fill()
            self.redraw(self.selected_ag())
            dialogs.warning(
                self, "Stations no longer in the project",
                f"These stations were deleted from the project after they were added here: {', '.join(gone)}. They were "
                "taken off the list; the others are saved now.",
            )
        previous = [(s, s.absolute_g, s.uncertainty) for s in self.project.stations + self.project.ag_stations]
        previous_list = self.project.ag_stations
        order = [s.name for s in previous_list if s.name in self.values]
        order += [name for name in self.values if name not in order]
        stations = []
        for name in order:
            station = find_station(self.project.stations, name) or find_station(previous_list, name)
            station.absolute_g, station.uncertainty = self.values[name]
            stations.append(station)
        for station in self.project.stations:
            if station.name not in self.values:
                station.absolute_g = station.uncertainty = None
        self.project.ag_stations = stations
        try:
            self.project.save_database()
        except GravitasError as problem:
            self.project.ag_stations = previous_list
            for station, gravity, uncertainty in previous:
                station.absolute_g, station.uncertainty = gravity, uncertainty
            dialogs.error(self, "Not saved", problem.message)
            return False
        n = len(stations)
        text = f"The absolute gravity stations were saved to this project ({n} station{'s' if n != 1 else ''})."
        missing = [s.name for s in stations if not shown(s.absolute_g) or not shown(s.uncertainty)]
        if missing:
            dialogs.warning(
                self, "Saved",
                f"{text}\n\nThese stations have no absolute gravity value or uncertainty yet, and the adjustment will "
                "not run until they have one (select the station, type both values, press Save value and Save): "
                f"{', '.join(missing)}",
            )
        else:
            dialogs.tell(self, "Saved", text)
        return True
