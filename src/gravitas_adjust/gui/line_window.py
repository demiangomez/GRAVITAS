"""Window of a gravity line: load, look at, edit and save its observations (MATLAB fg_edit_line and uigetdate)."""

from __future__ import annotations

import math
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from PySide6.QtCore import QDate, QDateTime, Qt, QTime
from PySide6.QtWidgets import (
    QFrame,
    QApplication,
    QCheckBox,
    QDateTimeEdit,
    QDialog,
    QDialogButtonBox,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QListWidget,
    QPlainTextEdit,
    QRadioButton,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..core.distance import geodesic_distance
from ..core.errors import GravitasError
from ..core.import_line import import_sheets
from ..core.line import GravityLine
from ..core.observation import Direction, Observation, epoch_of
from ..core.station import find_station
from ..io.line_file import Workbook, read_line_file, tablet_line_table
from ..io.project import line_to_dict
from . import theme
from .common import MARK, busy, button, dialogs, fill_list, number, save_line
from .plots import PlotWindow, plot_comparison, plot_deltas, plot_line_time, plot_raw
from .stations import StationsDialog
from .tablet import TabletDialog, tablet_lines

COLUMNS = (
    "Benchmark", "Timestamp", "Offset", "Reading 1", "Reading 2", "Reading 3", "Mean Reading", "Reduced gravity",
    "Active?",
)
STATION, TIME, OFFSET, FIRST_READING, ACTIVE = 0, 1, 2, 3, 8
DIRECTIONS = (Direction.FORWARD, Direction.REVERSE)
COORDINATE_TIP = "To change the coordinates of a station, use Lines > Benchmarks > Add/Edit/Remove benchmarks."
TABLE_TIP = "Right-click (or Ctrl-click) a station to replace it, or a time to change it"
DELTAS_TIP = "Differences of gravity between consecutive stations"


class DateDialog(QDialog):
    """Date and time in UTC; the tide of every observation is computed with it."""

    def __init__(self, time: datetime, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Date and time (UTC)")
        self.box = QDateTimeEdit(QDateTime(QDate(time.year, time.month, time.day), QTime(time.hour, time.minute)))
        self.box.setObjectName("time")
        self.box.setDisplayFormat("yyyy-MM-dd HH:mm")
        self.box.setCalendarPopup(True)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel("Date and time of the observation, in UTC:"))
        layout.addWidget(self.box)
        layout.addWidget(buttons)

    def value(self) -> datetime:
        d, t = self.box.date(), self.box.time()
        return datetime(d.year(), d.month(), d.day(), t.hour(), t.minute())


def ask_date(parent, time):
    dialog = DateDialog(time, parent)
    return dialog.value() if dialogs.run(dialog) else None


def ask_station(parent, project, near):
    dialog = StationsDialog(project, near, parent)
    return dialog.chosen if dialogs.run(dialog) else None


def line_draft(name, line) -> dict:
    return {"format": "gravitas-draft", "kind": "line", "file_name": name, "line": line_to_dict(line)}


class LineWindow(QWidget):
    title = "Gravity line"

    def __init__(self, main):
        super().__init__()
        self.main, self.project = main, main.project
        self.names = sorted(self.project.instruments)
        self.in_memory: dict[str, GravityLine] = {}  # opened lines with changes that were not saved
        self.line, self.from_project = GravityLine(), False
        self.changed = False
        self.observations: list[Observation] = []

        self.heading = QLabel()
        self.heading.setObjectName("lblTitle")
        self.heading.setProperty("role", "brand")
        self.heading.setFont(theme.ui_font(16))
        band = QFrame()
        band.setProperty("role", "header")
        top = QHBoxLayout(band)
        top.addWidget(self.heading, 1)
        for text, tag, action in (
            ("Open line", "cmdOpenLine", self.open_line), ("New line", "cmdNew", self.new_line),
            ("Save line", "cmdSave", self.save_line),
        ):
            top.addWidget(button(text, tag, action, primary=tag == "cmdSave"))

        self.instrument_list, self.direction_list, self.delta_list = QListWidget(), QListWidget(), QListWidget()
        for widget, tag in (
            (self.instrument_list, "dropInstruments"), (self.direction_list, "dropDirections"),
            (self.delta_list, "lstDeltas"),
        ):
            widget.setObjectName(tag)
        self.delta_list.setToolTip(DELTAS_TIP)
        self.instrument_list.currentRowChanged.connect(lambda _: self.instrument_selected())
        self.direction_list.currentRowChanged.connect(lambda _: self.refresh())
        self.comments = QPlainTextEdit()
        self.comments.setObjectName("txtComments")
        self.comments.textChanged.connect(self.comments_edited)
        lists = QGridLayout()
        for column, (text, widget) in enumerate(
            (("Instrument", self.instrument_list), ("Direction", self.direction_list), ("Deltas", self.delta_list),
             ("Comments", self.comments))
        ):
            lists.addWidget(theme.section(text), 0, column)
            widget.setMinimumHeight(52)
            lists.addWidget(widget, 1, column)
            lists.setColumnStretch(column, 3 if widget is self.comments else 2)

        self.table = QTableWidget(0, len(COLUMNS))
        self.table.setObjectName("tblObs")
        self.table.setHorizontalHeaderLabels(COLUMNS)
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.setToolTip(TABLE_TIP)
        self.table.setSelectionMode(QTableWidget.SelectionMode.SingleSelection)
        self.table.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.table.customContextMenuRequested.connect(self.right_click)
        self.table.cellClicked.connect(self.cell_clicked)
        self.table.currentCellChanged.connect(lambda *_: self.show_station())
        self.table.itemChanged.connect(self.cell_edited)

        self.station_group = QGroupBox("Benchmark Metadata")
        grid = QGridLayout(self.station_group)
        self.boxes = {}
        labels = {"lat": "Latitude [deg]", "lon": "Longitude [deg]", "height": "Height [m]"}
        for column, names in enumerate((("lat", "lon", "height"), ("x", "y", "z"))):
            for row, name in enumerate(names):
                box = self.boxes[name] = QLineEdit()
                box.setObjectName({"height": "txtHeight"}.get(name, f"txt{name.capitalize()}"))
                box.setReadOnly(True)
                box.setToolTip(COORDINATE_TIP)
                grid.addWidget(QLabel(labels.get(name, f"{name.upper()} [m]")), row, 2 * column)
                grid.addWidget(box, row, 2 * column + 1)
        actions = QGridLayout()
        for k, (text, tag, action) in enumerate(
            (
                ("Insert Observation", "cmdInsert", self.insert), ("Copy and flip", "cmdCopy", self.copy_and_flip),
                ("Clone instrument", "cmdClone", self.clone), ("Delete Observation", "cmdDelete", self.delete),
                ("Load from XLSX", "cmdLoad", self.load_excel),
                ("Load file from tablet", "cmdLoadFromTablet", self.load_tablet),
            )
        ):
            actions.addWidget(button(text, tag, action), k // 3, k % 3)
        options = QHBoxLayout()  # in one row with the buttons of the graph: the height is for the graph
        options.setContentsMargins(14, 0, 14, 0)
        options.setSpacing(14)
        options.addWidget(theme.section("Plot type:"))
        self.deltas, self.raw, self.times = (
            QRadioButton("Deltas/Residuals"), QRadioButton("Raw observations"), QRadioButton("Line times")
        )
        self.both = QCheckBox("Both directions")
        self.deltas.setChecked(True)
        self.both.setChecked(True)
        for widget, tag in (
            (self.deltas, "optDeltas"), (self.raw, "optRaw"), (self.times, "optLineTimes"), (self.both, "chkBothDirs")
        ):
            widget.setObjectName(tag)
            widget.toggled.connect(lambda _: self.draw())
            options.addWidget(widget)
        options.addWidget(button("Compare instruments", "cmdCompare", self.compare))
        right = QWidget()
        column = QVBoxLayout(right)
        column.addWidget(self.station_group)
        column.addLayout(actions)
        column.addStretch()
        middle = QSplitter()
        middle.addWidget(self.table)
        middle.addWidget(right)
        middle.setStretchFactor(0, 3)
        middle.setSizes([860, 430])

        self.figure = Figure(layout="constrained")
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.canvas.setObjectName("axPlot")
        self.canvas.setMinimumHeight(225)  # the graph is not squashed in a small screen: the panels above give the height
        plot = QWidget()
        column = QVBoxLayout(plot)
        column.setContentsMargins(0, 0, 0, 0)
        self.no_closure = QLabel("Instrument without closure!")
        self.no_closure.setObjectName("lblError")
        self.no_closure.setProperty("role", "alarm")
        self.no_closure.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.no_closure.hide()
        column.addWidget(self.no_closure)
        column.addWidget(self.canvas, 1)
        options.addStretch()
        tools = theme.graph_toolbar(self.canvas, plot)
        tools.setProperty("plain", True)
        options.addWidget(tools)
        column.addLayout(options)
        body = QSplitter(Qt.Orientation.Vertical)
        upper = QWidget()
        column = QVBoxLayout(upper)
        column.setContentsMargins(14, 8, 14, 4)
        column.addLayout(lists, 1)
        column.addWidget(middle, 3)
        body.addWidget(upper)
        body.addWidget(plot)
        body.setSizes([400, 440])
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(band)
        layout.addWidget(body, 1)
        self.resize(1340, 900)
        self.refresh()

    # ---------------------------------------------------------------- display
    def instrument(self) -> str:
        row = self.instrument_list.currentRow()
        return self.names[row] if row >= 0 else ""

    def direction(self) -> Direction | None:
        row = self.direction_list.currentRow()
        return DIRECTIONS[row] if row >= 0 and self.instrument() else None

    def calibration(self):
        return self.project.instruments[self.instrument()]

    def instruments_changed(self):
        """A gravimeter was added or removed in its window."""
        name, names = self.instrument(), sorted(self.project.instruments)
        if names != self.names:
            self.names = names
            fill_list(self.instrument_list, names, current=names.index(name) if name in names else None)
            self.refresh(self.table.currentRow() if name in names else -1)

    def lines_updated(self):
        """The saved lines were converted with another calibration: show the new values (nothing here is unsaved)."""
        if self.from_project and not self.changed:
            saved = next((line for line in self.project.lines if line.file_name == self.line.file_name), None)
            if saved is not None and saved.version != self.line.version:
                self.set_line(saved.deep_copy(), True)

    def lines_open(self) -> list[GravityLine]:
        return [self.line, *self.in_memory.values()]

    def instrument_selected(self):
        self.direction_list.blockSignals(True)
        self.direction_list.setCurrentRow(-1)
        self.direction_list.blockSignals(False)
        self.refresh()

    def refresh(self, row=-1):
        """Show the line as it is now."""
        kind = "modifying" if self.from_project else "New Gravity Line"
        self.heading.setText(f"Gravity Line - {kind}: {self.line.line_name}")
        used = {k: MARK for k, name in enumerate(self.names) if name in self.line.instruments}
        fill_list(self.instrument_list, self.names, colours=used, current=self.instrument_list.currentRow())
        used = {k: MARK for k, d in enumerate(DIRECTIONS) if d in self.line.directions}
        fill_list(
            self.direction_list, [d.label for d in DIRECTIONS], colours=used, current=self.direction_list.currentRow()
        )
        pairs = self.line.delta_names(self.instrument()) if self.instrument() else []
        fill_list(self.delta_list, [f"{second}-{first}" for second, first in pairs])
        direction = self.direction()
        self.observations = (
            [] if direction is None else self.line.select(self.instrument(), direction, include_inactive=True)
        )
        self.table.blockSignals(True)
        self.table.setRowCount(len(self.observations))
        for k, o in enumerate(self.observations):
            texts = [o.station.name, f"{o.timestamp:%Y-%m-%d %H:%M}", f"{o.station.offset:.3f}"]
            texts += [f"{v:.3f}" for v in (*o.raw_data, o.reading, o.reduced_g)] + [""]
            for column, text in enumerate(texts):
                item = QTableWidgetItem(text)
                flags = Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable
                if column in range(OFFSET, FIRST_READING + 3):
                    flags |= Qt.ItemFlag.ItemIsEditable
                if column == ACTIVE:
                    flags |= Qt.ItemFlag.ItemIsUserCheckable
                    on = self.line.is_active(o)
                    item.setCheckState(Qt.CheckState.Checked if on else Qt.CheckState.Unchecked)
                item.setFlags(flags)
                self.table.setItem(k, column, item)
        self.table.setCurrentCell(min(row, len(self.observations) - 1), 0)
        self.table.blockSignals(False)
        self.show_station()
        self.draw()

    def selected(self) -> Observation | None:
        row = self.table.currentRow()
        return self.observations[row] if 0 <= row < len(self.observations) else None

    def show_station(self):
        o = self.selected()
        self.station_group.setTitle(f"Benchmark Metadata: {o.station.name}" if o else "Benchmark Metadata")
        for name, box in self.boxes.items():
            decimals = 8 if name in ("lat", "lon") else 3
            shown = o and (name != "height" or o.station.has_height)
            box.setText(f"{getattr(o.station, name):.{decimals}f}" if shown else "")

    def draw(self):
        self.figure.clear()
        name, closed = self.instrument(), True
        if name in self.line.instruments:
            if self.deltas.isChecked():
                values = self.line.deltas[self.line.instruments.index(name)]
                closed = len(values) > 0 and not np.isnan(values).any()
                if closed:
                    plot_deltas(self.figure.add_subplot(), self.line, name)
            elif self.raw.isChecked():
                plot_raw(self.figure.add_subplot(), self.line, name)
            else:
                direction = None if self.both.isChecked() else self.direction()
                plot_line_time(self.figure.add_subplot(), self.line, name, direction)
        elif name and self.deltas.isChecked():
            closed = False
        self.no_closure.setVisible(not closed)
        self.canvas.draw_idle()

    def compare(self):
        if self.line.instruments:
            self.comparison = PlotWindow(f"Instrument comparison for gravity line {self.line.line_name}", (900, 500), self)
            plot_comparison(self.comparison.figure.add_subplot(), self.line)
            self.comparison.show()

    # -------------------------------------------------------- open, new, save
    def set_line(self, line, opened):
        self.line, self.from_project, self.changed = line, opened, line.file_name in self.in_memory
        self.instrument_list.setCurrentRow(-1)
        self.direction_list.setCurrentRow(-1)
        self.comments.blockSignals(True)
        self.comments.setPlainText(line.comments)
        self.comments.blockSignals(False)
        self.refresh()

    def leave_line(self) -> bool:
        """What to do with the line in the window before another one; False: stay."""
        if self.from_project:
            if self.changed:
                self.in_memory[self.line.file_name] = self.line
                dialogs.tell(
                    self, "Gravity line closed",
                    f"Changes to gravity line {self.line.line_name} that you did not save are kept in memory until you "
                    "close this window. To keep them in the project, open the line again and press Save.", careful=True,
                )
        elif self.changed and self.line.observations:
            answer = dialogs.question(
                self, "Save changes?",
                "Do you want to save the current new gravity line? If you answer No, all changes to the current new line "
                "will be lost!",
                ["Yes", "No", "Cancel"], "Cancel",
            )
            if answer == "Cancel" or (answer == "Yes" and not self._write()):
                return False
        self.set_line(GravityLine(), False)
        return True

    def new_line(self):
        self.leave_line()

    def open_line(self):
        if not self.leave_line():
            return
        names = [line.file_name for line in self.project.lines]
        if not names:
            dialogs.info(
                self, "No saved gravity lines",
                "This project has no saved gravity lines yet. Load a line (Load from XLSX or Load file from tablet) and "
                "press Save line; then it can be opened here.",
            )
            return
        k = dialogs.choose(self, "Open line", "Select a gravity line", names)
        if k is not None:
            line = self.in_memory.get(names[k]) or self.project.lines[k].deep_copy()
            self.set_line(line, True)

    def unsaved_lines(self) -> dict[str, GravityLine]:
        """Lines with changes that were not saved, by file name ('' for a new line)."""
        lines = dict(self.in_memory)
        if self.changed and self.line.observations:
            lines[self.line.file_name] = self.line
        return lines

    def unsaved(self) -> str:
        names = [
            f"  - {line.line_name}{'' if name else ' (new gravity line)'}" for name, line in self.unsaved_lines().items()
        ]
        return "These gravity lines have changes that were not saved:\n" + "\n".join(names) if names else ""

    def save_all(self) -> bool:
        if self.changed and self.line.observations and not self._write():
            return False
        for name, line in list(self.in_memory.items()):
            if not save_line(self, self.project, line):
                return False
            del self.in_memory[name]
        return True

    def drafts(self) -> dict[str, dict]:
        return {f"line_{name or 'new'}": line_draft(name, line) for name, line in self.unsaved_lines().items()}

    def recover(self, lines):
        """Lines of a session that did not end well: the new one stays in the window, the others wait in Open line."""
        new = lines.pop("", None)
        self.in_memory = lines
        for line in lines.values():  # the project was opened just now: nobody changed them in between
            line.version = next((k.version for k in self.project.lines if k.file_name == line.file_name), 0)
        last = new or list(lines.values())[-1]
        self.set_line(last, new is None)
        self.changed = True

    def _write(self) -> bool:
        if not self.line.observations:
            dialogs.error(self, "Gravity line not saved", "The gravity line has no observations; there is nothing to save.")
            return False
        path = self.project.line_path(self.line)
        if not self.line.file_name and path.exists():
            answer = dialogs.question(
                self, "Save line", f"The gravity line file {path} already exists. Overwrite?", ["Yes", "No"], "No"
            )
            if answer != "Yes":
                return False
        if not save_line(self, self.project, self.line):
            return False
        self.in_memory.pop(self.line.file_name, None)
        self.line = self.line.deep_copy()  # the window goes on with its own copy
        self.changed = False
        return True

    def save_line(self):
        if self._write():
            self.refresh(self.table.currentRow())
            dialogs.tell(
                self, "Gravity line saved",
                f"The gravity line {self.line.line_name} was saved to this project (file "
                f"lines/{self.line.file_name}.json).",
            )

    def comments_edited(self):
        self.line.comments = self.comments.toPlainText()
        self.changed = True

    # ----------------------------------------------------------- observations
    def _changed(self, row=-1):
        self.changed = True
        self.refresh(row)

    def cell_clicked(self, row, column):
        if QApplication.keyboardModifiers() & (Qt.KeyboardModifier.ControlModifier | Qt.KeyboardModifier.MetaModifier):
            self.change_cell(row, column)

    def right_click(self, position):
        item = self.table.itemAt(position)
        if item is not None:
            self.table.setCurrentItem(item)
            self.change_cell(item.row(), item.column())

    def change_cell(self, row, column):
        if column == STATION:
            self.replace_station(row)
        elif column == TIME:
            time = ask_date(self, self.observations[row].timestamp)
            if time is not None:
                self.line.set_time(self.observations[row], time, self.calibration())
                self._changed(row)

    def replace_station(self, row):
        answer = dialogs.question(
            self, "Replace benchmark",
            "You are about to modify the benchmark. This operation will replace this benchmark from ALL observations "
            "(and all instruments). Do you want to continue?",
            ["Yes", "No", "Cancel"], "Cancel",
        )
        if answer != "Yes":
            return
        n = len(self.observations)
        near = self.observations[row - 1 if row > 0 else 1 if n > 1 else 0].station
        chosen = ask_station(self, self.project, (near.lat, near.lon))
        if chosen is None:
            return
        if find_station(self.line.stations, chosen.name) is not None and len(self.line.directions) > 1:
            dialogs.warning(
                self, "Benchmark not replaced",
                "You are trying to replace a benchmark with a benchmark that is already a member of this gravity line. "
                "This could lead to inconsistencies during delta estimation in lines with forward and reverse directions. "
                "The change will not be performed. If you want to edit the coordinate of an existing benchmark go to "
                "Lines -> Benchmarks -> Add/Edit/Remove benchmarks.",
            )
            return
        self.line.replace_station(self.observations[row].station.name, chosen, self.project.instruments)
        self.line.compute_deltas()
        self._changed(row)

    def cell_edited(self, item):
        row, column = item.row(), item.column()
        o = self.observations[row]
        if column == ACTIVE:
            self.line.toggle(o)
        elif column == OFFSET:
            value = number(item.text())
            if not math.isfinite(value):
                dialogs.warning(
                    self, "Offset not changed",
                    f'The offset was not changed: "{item.text()}" is not a number (offset in m).',
                )
                self.refresh(row)
                return
            self.line.set_offset(o, value, self.calibration())
        else:
            value = number(item.text())
            if not math.isfinite(value):
                dialogs.warning(
                    self, "Reading not changed", f'The reading was not changed: "{item.text()}" is not a number.'
                )
                self.refresh(row)
                return
            shift = bool(QApplication.keyboardModifiers() & Qt.KeyboardModifier.ShiftModifier)
            first, previous = column - FIRST_READING, list(o.raw_data)
            try:
                self.line.set_reading(o, first, value, self.calibration())
                for k in range(first + 1, 3):  # the next readings too, when they are 0 or with the shift key
                    if o.raw_data[k] == 0 or shift:
                        self.line.set_reading(o, k, value, self.calibration())
            except GravitasError as problem:
                o.raw_data = previous
                o.reduce(self.calibration())
                self.line.compute_deltas()
                dialogs.warning(self, "Reading not changed", problem.message)
                self.refresh(row)
                return
        self._changed(row)

    def insert(self):
        name, direction = self.instrument(), self.direction()
        if direction is None:
            dialogs.warning(self, "Insert Observation", "Please select an instrument and a direction")
            return
        if len(self.calibration()) < 3:
            dialogs.warning(
                self, "Insert Observation",
                f"The calibration file of gravimeter {name} has no calibration values. To add them, select Instruments "
                f"> Add/remove/modify instrument, choose {name}, paste its calibration table and press Save.",
            )
            return
        near = self.observations[-1].station if self.observations else None
        chosen = ask_station(self, self.project, (near.lat, near.lon) if near else (0, 0))
        if chosen is None:
            return
        station = find_station(self.line.stations, chosen.name) or chosen.copy()
        new = Observation.create(
            station, direction, self._next_time(name, direction, station), name, self.calibration(), [0, 0, 0]
        )
        self.line.add_observation(
            new, lambda text: dialogs.warning(self, "Insert Observation", text), self.ask_conversion
        )
        self.line.compute_deltas()
        self._changed()

    def _next_time(self, name, direction, station) -> datetime:
        """Time of arrival at a new station with the mean speed of the line."""
        found = self.line.select(name, direction)
        if not found:
            return datetime.now(timezone.utc).replace(tzinfo=None) + timedelta(hours=1)
        speeds = []
        for a, b in zip(found, found[1:]):
            hours = (b.timestamp - a.timestamp).total_seconds() / 3600
            km = geodesic_distance(a.station.lat, a.station.lon, b.station.lat, b.station.lon) / 1000
            speeds.append(km / hours if hours else math.nan)
        speed = float(np.mean(speeds)) if speeds else 25.0
        if not (math.isfinite(speed) and speed > 0):
            speed = 25.0  # km/h
        last = found[-1]
        km = geodesic_distance(last.station.lat, last.station.lon, station.lat, station.lon) / 1000
        return last.timestamp + timedelta(hours=km / speed)

    def ask_conversion(self) -> str:
        answer = dialogs.question(
            self, "About to convert gravity line",
            "You are about to add an observation to a reverse-only gravity line, thus transforming this line into a "
            "two-way line. To do this, the observations in the reverse line have to exist in the forward. Do you want to "
            "copy and flip the current reverse observations to the forward direction? Or do you want to transfer all "
            "observations to the forward direction? (In this case, the timestamps will not be modified)",
            ["Copy and Flip", "Transfer forward", "Cancel"], "Cancel",
        )
        return {"Copy and Flip": "copy", "Transfer forward": "transfer"}.get(answer, "cancel")

    def delete(self):
        o = self.selected()
        if o is None:
            return
        answer = dialogs.question(
            self, "Delete Observation", "Are you sure you want to delete this observation?", ["Yes", "No", "Cancel"],
            "Cancel",
        )
        if answer == "Yes":
            self.line.delete_observations([o])
            self.line.compute_deltas()
            self._changed()

    def copy_and_flip(self):
        direction = self.direction()
        if direction is None:
            return
        found = self.observations
        if not found:
            dialogs.warning(self, "Copy and flip", "No observations to copy!")
            return
        if len({o.station.name for o in found}) < len(found):
            dialogs.warning(
                self, "Copy and flip",
                "This gravity line contains a direction with more than one observation in one or more benchmarks. This "
                "operation is not allowed on this type of lines",
            )
            return
        here, there = direction.label, direction.flipped.label
        answer = dialogs.question(
            self, "Copy and flip",
            f"You are about to copy and flip all the observations from the {here} gravity line to the {there} line. Are "
            f"you sure? You will be requested to enter the datetime of the first observation in the {there} gravity line.",
            ["Yes", "No"], "No",
        )
        if answer != "Yes":
            return
        last = max(o.timestamp for o in found)
        start = ask_date(self, last)
        if start is None:
            return
        for o in reversed(found):
            new = o.copy()
            new.switch_direction()
            new.timestamp = start + (found[-1].timestamp - o.timestamp)
            new.epoch = epoch_of(new.timestamp)
            self.line.add_observation(
                new, lambda text: dialogs.warning(self, "Copy and flip", text), self.ask_conversion
            )
        self.line.compute_deltas()
        self._changed()

    def clone(self):
        if not self.line.instruments:
            dialogs.info(
                self, "Nothing to clone",
                "This gravity line has no observations yet, so there is no gravimeter to clone. Load a line first (Load "
                "from XLSX, Load file from tablet or Open line).",
            )
            return
        source = dialogs.choose(self, "Clone instrument", "Select an instrument to clone from", self.line.instruments)
        if source is None:
            return
        target = dialogs.choose(self, "Clone instrument", "Select an instrument to clone to", self.names)
        if target is None:
            return
        origin, name = self.line.instruments[source], self.names[target]
        if name in self.line.instruments:
            dialogs.error(
                self, "Clone not done", f"Gravimeter {name} is already in this gravity line; clone to another gravimeter."
            )
            return
        previous = self.line.status_by_name()
        new = [o.copy() for d in DIRECTIONS for o in self.line.select(origin, d, include_inactive=True)]
        try:
            for o in new:
                o.change_instrument(name, self.project.instruments[name])
        except (GravitasError, ValueError):  # no calibration table, or readings outside it
            dialogs.error(
                self, "Clone not done",
                f"The readings of {origin} are outside the calibration table of gravimeter {name}. Check it in "
                "Instruments > Add/remove/modify instrument.",
            )
            return
        self.line.observations += new
        self.line.sort_stations(previous)
        self.line.compute_deltas()
        self._changed()

    # ------------------------------------------------------------------ files
    def load_excel(self):
        path = dialogs.open_file(
            self, "Select an Excel file with the appropriate format", "Excel Files (*.xlsx *.xls)"
        )
        if path:
            self.import_file(path, *read_line_file(path, "excel"))

    def load_tablet(self):
        path = dialogs.open_file(
            self, "Select an Excel file with the appropriate format", "Excel Files (*.xls *.xlsx)"
        )
        if not path:
            return
        try:
            names = Workbook(path).names
        except Exception as problem:  # any damaged or foreign file
            dialogs.error(self, "Invalid File", f"The file cannot be read as an Excel workbook: {problem}")
            return
        if not names or names[0] != "LINE-STRUCT":
            dialogs.error(
                self, "Invalid File",
                'You must select an XLS file exported by the app Log4G. The first sheet must be "LINE-STRUCT"',
            )
            return
        try:
            lines = tablet_lines(tablet_line_table(path))
        except GravitasError as problem:
            dialogs.error(self, "Invalid File", problem.message)
            return
        dialog = TabletDialog(lines, self.line, self)
        if dialogs.run(dialog):
            self.import_file(path, *read_line_file(path, "log4g", dialog.chosen))

    def import_file(self, path, sheets, errors, warnings):
        try:
            with busy():
                text = import_sheets(self.line, self.project, sheets, errors, warnings, Path(path).name)
        except GravitasError as problem:
            dialogs.error(self, "Gravity line not imported", problem.message)
            return
        self._changed()
        if text:
            dialogs.warning(self, "Import warnings", text)
