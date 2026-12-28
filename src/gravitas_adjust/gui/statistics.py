"""Statistics of the lines (MATLAB fg_linestats). Changes are written only with Save."""

from __future__ import annotations

import numpy as np
from PySide6.QtWidgets import (
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QRadioButton,
    QSplitter,
    QVBoxLayout,
    QWidget,
)

from ..core.adjustment import Network
from .adjust import without_closure
from . import theme
from .common import OFF, button, dialogs, fill_list, save_line
from .line_window import line_draft
from .map_view import NORMAL, SELECTED, WRONG, MapView
from .plots import PlotWindow, draw_line_information, network_figure


class Pair:
    """Connection between two stations, as the differences of the adjustment."""

    def __init__(self, second, first):
        self.second, self.first = second, first


def network_of(lines, stations) -> Network:
    """Network of all the differences of the lines with closure."""
    pairs = [
        Pair(second, first)
        for line in lines
        for j in range(len(line.instruments))
        if len(line.deltas[j]) and not np.isnan(line.deltas[j]).any()
        for second, first in line.delta_names(j)
    ]
    known = {s.name for s in stations}
    return Network([s.name for s in stations], [p for p in pairs if p.first in known and p.second in known])


def residual_std(lines) -> float:
    """Standard deviation of the residuals; a line with a gravimeter without closure is left out."""
    values = [np.concatenate(line.residuals) for line in lines if line.residuals]
    values = [v for v in values if not np.isnan(v).any()]
    values = np.concatenate(values) if values else np.zeros(0)
    return float(np.std(values, ddof=1)) if len(values) > 1 else float("nan")


class StatisticsWindow(QWidget):
    title = "Line statistics"

    def __init__(self, main):
        super().__init__()
        self.main, self.project = main, main.project
        self.lines = list(self.project.lines)
        self.changed: set[int] = set()
        self.plots: dict[int, PlotWindow] = {}
        self.sigma = residual_std(self.lines)
        self.line_list, self.instrument_list, self.station_list = QListWidget(), QListWidget(), QListWidget()
        for widget, tag in (
            (self.line_list, "lstLines"), (self.instrument_list, "lstInstruments"), (self.station_list, "lstBenchmarks"),
        ):
            widget.setObjectName(tag)
        self.line_list.currentRowChanged.connect(lambda _: self.line_selected())
        self.line_list.itemClicked.connect(lambda _: self.line_selected())
        self.line_list.itemDoubleClicked.connect(lambda _: self.plot_line())
        self.line_list.setToolTip("Click to select a gravity line; double click to plot it")
        self.instrument_list.currentRowChanged.connect(lambda _: self.fill_stations())
        self.instrument_list.itemClicked.connect(lambda _: self.fill_stations())
        self.instrument_list.itemDoubleClicked.connect(lambda _: self.toggle_instrument())
        self.station_list.itemDoubleClicked.connect(lambda _: self.toggle_station())

        info = QGroupBox("Network Information")
        form = QFormLayout(info)
        self.sigma_label = QLabel()
        self.sigma_label.setObjectName("lblStd")
        form.addRow("Number of gravity lines:", QLabel(str(len(self.lines))))
        form.addRow("Number of benchmarks:", QLabel(str(len(self.project.stations))))
        form.addRow("3 sigma of residuals:", self.sigma_label)
        form.addRow(QLabel("In red: gravity lines with residuals > 3*std"))
        form.addRow(QLabel("In yellow: gravity lines without closure!"))
        options = QGroupBox("Plot options")
        self.time, self.deltas, self.compare = (
            QRadioButton("Timeline"), QRadioButton("Deltas/res."), QRadioButton("Compare deltas")
        )
        self.deltas.setChecked(True)
        row = QHBoxLayout(options)
        for widget, tag in ((self.deltas, "optDeltas"), (self.time, "optTime"), (self.compare, "optCompare")):
            widget.setObjectName(tag)
            row.addWidget(widget)
        row.addStretch(1)
        plot = button("Plot line", "cmdPlot", self.plot_line)
        plot.setToolTip("Graph of the selected gravity line, with the option chosen here")
        plot.setEnabled(bool(self.lines))
        row.addWidget(plot)
        first, second = QHBoxLayout(), QHBoxLayout()
        first.addWidget(button("Find benchmark in line...", "cmdFind", self.find))
        first.addWidget(button("Select line from Map...", "cmdSelectMap", self.select_on_map))
        first.addWidget(button("Zoom In", "cmdZoomIn", self.zoom))
        second.addWidget(button("Network Analysis Plot...", "cmdNetworkAnalysis", self.plot_network))
        second.addWidget(button("Save", "cmdSave", self.save, primary=True))
        left = QWidget()
        column = QVBoxLayout(left)
        column.addWidget(info)
        column.addWidget(QLabel("Gravity Lines (click to select)"))
        column.addWidget(self.line_list, 3)
        column.addWidget(options)
        column.addWidget(QLabel("Instruments (double click: enable/disable observations)"))
        column.addWidget(self.instrument_list, 1)
        column.addWidget(QLabel("Benchmarks (double click: enable/disable observations)"))
        column.addWidget(self.station_list, 2)
        column.addLayout(first)
        column.addLayout(second)
        self.map = MapView(self.project.stations, self.lines)
        self.map.draw_lines([NORMAL] * len(self.lines), [without_closure(line) for line in self.lines])
        self.network = network_of(self.lines, self.project.stations)
        ag_names = {s.name for s in self.project.ag_stations}
        self.map.draw_nodes(self.network.nodes(), lambda s: s.name in ag_names)
        split = QSplitter()
        split.addWidget(left)
        split.addWidget(self.map)
        split.setStretchFactor(1, 1)
        split.setSizes([420, 900])
        QVBoxLayout(self).addWidget(split)
        self.resize(1350, 850)
        self.fill_lines(0)
        self.line_selected()

    # ------------------------------------------------------------------ lists
    def state(self, line) -> str:
        values = np.concatenate(line.residuals) if line.residuals else np.zeros(0)
        if (np.abs(values[np.isfinite(values)]) > 3 * self.sigma).any():
            return "large"
        return "no closure" if np.isnan(values).all() else ""

    def fill_lines(self, current):
        self.states = [self.state(line) for line in self.lines]
        colours = {"large": theme.LARGE, "no closure": theme.CAUTION}
        backgrounds = {k: colours[s] for k, s in enumerate(self.states) if s}
        fill_list(self.line_list, [line.line_name for line in self.lines], backgrounds=backgrounds, current=current)
        self.sigma_label.setText(f"{3 * self.sigma:.3f} mGal")

    def line_selected(self, instrument=0):
        row = self.line_list.currentRow()
        if row < 0:
            return
        self.fill_instruments(instrument)
        colours = [WRONG if state else NORMAL for state in self.states]
        colours[row] = SELECTED
        self.map.paint_lines(colours, [2 if k == row else 1 for k in range(len(self.lines))])

    def fill_instruments(self, current=0):
        line = self.lines[self.line_list.currentRow()]
        off = {i: OFF for i in range(len(line.instruments)) if not line.status[i].any()}
        fill_list(self.instrument_list, line.instruments, colours=off, current=current)
        self.fill_stations()

    def fill_stations(self, current=None):
        line, i = self.lines[self.line_list.currentRow()], self.instrument_list.currentRow()
        off = {j: OFF for j in range(len(line.stations)) if i >= 0 and not line.status[i, j]}
        fill_list(self.station_list, [s.name for s in line.stations], colours=off, current=current)

    # ---------------------------------------------------------------- changes
    def _editable(self, row):
        """Copy of the line, so the project keeps its own until Save."""
        if row not in self.changed:
            self.lines[row] = self.map.lines[row] = self.lines[row].deep_copy()
            self.changed.add(row)
        return self.lines[row]

    def toggle_instrument(self):
        row, i = self.line_list.currentRow(), self.instrument_list.currentRow()
        line = self._editable(row)
        line.status[i, :] = not line.status[i].any()
        self._updated(row, i)

    def toggle_station(self):
        row, i, j = self.line_list.currentRow(), self.instrument_list.currentRow(), self.station_list.currentRow()
        if i < 0:
            return
        line = self._editable(row)
        line.status[i, j] = not line.status[i, j]
        self._updated(row, i, j)

    def _updated(self, row, i, j=None):
        self.lines[row].update_design()
        self.lines[row].compute_deltas()
        self.sigma = residual_std(self.lines)
        self.fill_lines(row)
        self.line_selected(i)  # straight to the instrument: by way of the first one, its list would move
        self.fill_stations(j)
        self.plot(row, False)

    def unsaved(self) -> str:
        names = [f"  - {self.lines[row].line_name}" for row in sorted(self.changed)]
        return "These gravity lines have changes that were not saved:\n" + "\n".join(names) if names else ""

    def save_all(self) -> bool:
        self.save()
        return not self.changed

    def unsaved_lines(self) -> dict:
        return {self.lines[row].file_name: self.lines[row] for row in sorted(self.changed)}

    def lines_updated(self):
        """The saved lines were converted with another calibration: show the new values and keep the changes made here."""
        saved = {line.file_name: line for line in self.project.lines}
        for row, line in enumerate(self.lines):
            new = saved.get(line.file_name)
            if row not in self.changed and new is not None and new.version != line.version:
                self.lines[row] = self.map.lines[row] = new
        self.sigma = residual_std(self.lines)
        self.fill_lines(self.line_list.currentRow())
        self.line_selected()
        for row in list(self.plots):
            self.plot(row, False)

    def drafts(self) -> dict[str, dict]:
        lines = [self.lines[row] for row in sorted(self.changed)]
        return {f"statistics_{line.file_name}": line_draft(line.file_name, line) for line in lines}

    def save(self):
        """Write the lines that changed; the others are not touched."""
        saved = []
        for row in sorted(self.changed):
            line = self.lines[row].deep_copy()
            if save_line(self, self.project, line):
                self.lines[row].version = line.version
                saved.append(row)
        self.changed -= set(saved)
        self.window().statusBar().showMessage(f"{len(saved)} changed gravity line(s) saved.", 8000)

    # ---------------------------------------------------------------- figures
    def plot_line(self):
        """Figure of the selected line, in front of the other windows."""
        row = self.line_list.currentRow()
        if row >= 0:
            self.plot(row, True)
            self.plots[row].raise_()

    def plot(self, row, force):
        """Figure of a line. A change only updates a figure that is already open."""
        window = self.plots.get(row)
        if window is None:
            if not force:
                return
            window = PlotWindow(f"Information for gravity line {self.lines[row].line_name}", (1250, 780), self)
            window.destroyed.connect(lambda _=None, row=row: self.plots.pop(row, None))
            self.plots[row] = window
        kind = "time" if self.time.isChecked() else "compare" if self.compare.isChecked() else "deltas"
        draw_line_information(window.figure, self.lines[row], kind, self.sigma)
        window.canvas.draw_idle()
        window.show()

    def plot_network(self):
        self.network_window = PlotWindow(
            f"Information for network of project {self.project.description}", (1200, 800), self
        )
        network_figure(self.network_window.figure, self.network, [s.name for s in self.project.ag_stations])
        self.network_window.show()

    def zoom(self):
        if self.line_list.currentRow() >= 0:
            self.map.zoom_to_line(self.line_list.currentRow())

    def select_on_map(self):
        self.map.pick_once(self.picked)

    def picked(self, x, y):
        row = self.map.line_at(x, y)
        if row is not None:
            self.line_list.setCurrentRow(row)

    def find(self):
        name = dialogs.text(self, "Find benchmark", "Enter benchmark name")
        if name is None:
            return
        for row, line in enumerate(self.lines):
            if any(s.name.lower() == name.strip().lower() for s in line.stations):
                self.line_list.setCurrentRow(row)
                return
        dialogs.warning(self, "Find benchmark", "Could not find specified benchmark name")
