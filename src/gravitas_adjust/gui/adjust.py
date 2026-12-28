"""Adjustment of the network, its solution and its output (MATLAB fg_adjust, fg_view_solution, fg_adjustment_save)."""

from __future__ import annotations

import csv
import math
import re
from pathlib import Path

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QListWidget,
    QMessageBox,
    QRadioButton,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..core.adjustment import OUTLIER_LIMIT, Adjustment
from ..core.errors import GravitasError
from ..core.geoid import Geoid, anomalies, undulations
from ..core.loocv import loocv
from ..io.solution import SolutionRow, filter_rows, write_kml, write_solution
from ..io.whole_file import whole_file
from . import background, theme
from .common import OFF, button, dialogs, fill_list, fixed_font, number
from .geoid_file import find_geoid
from .map_view import NORMAL, SELECTED, SWITCHED_OFF, WRONG, MapView
from .plots import PlotWindow, loocv_figure, residuals_figure

NO_AG_IN_PROJECT = (
    "There are no absolute gravity (AG) stations in this project, and at least one is needed to fix the gravity level "
    "of the network. To add one, close this window, select Gravity > Absolute gravity points in the main window, add "
    "a station and type its absolute gravity and uncertainty. Then open Gravity > Adjustment > Adjust... again."
)
ALL_AG_OFF = (
    "All the absolute gravity (AG) stations are switched off, and at least one is needed to fix the gravity level of "
    "the network. To switch one on, double-click it in the list Toggle enable/disable AG station (top left of this "
    "window)."
)
LOOCV_COLUMNS = (
    "station", "g_ag", "sigma_ag", "g_est", "sigma_est", "residual", "uncertainty", "within_95", "changes",
    "estimable", "note",
)


def without_closure(line) -> bool:
    values = np.concatenate(line.residuals) if line.residuals else np.zeros(0)
    return bool(np.isnan(values).all())


def std(values) -> float:
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    return float(np.std(values, ddof=1)) if len(values) > 1 else (0.0 if len(values) else math.nan)


def warning_text(warnings) -> str:
    """Warnings of an adjustment; the stations left out are said in the first sentence."""
    first, others = "The network was adjusted.", []
    for text in warnings:
        found = re.match(r"^(\d+) station\(s\) are not tied.*\(no gravity value\): (.*)$", text)
        if not found:
            others.append(text)
            continue
        count, names = int(found[1]), found[2].strip()
        if count > len(names.split(", ")):
            names += ", ..."
        if count == 1:
            detail = f"1 station ({names}) was left out because it is not tied to any active AG station."
        else:
            detail = f"{count} stations ({names}) were left out because they are not tied to any active AG station."
        first = f"The network was adjusted, but {detail}"
    return "\n\n".join([first, *others]) if warnings else ""


def solution_rows(result: Adjustment, geoid: Geoid | None = None) -> list[SolutionRow]:
    stations = result.stations
    if geoid is None:
        n = free_air = bouguer = np.full(len(stations), np.nan)
    else:
        n = undulations(geoid, stations)
        free_air, bouguer = anomalies(result.gravity, [s.lat for s in stations], [s.height for s in stations], n)
    return [
        SolutionRow(s.name, s.lat, s.lon, s.height, float(g), float(u), float(f), float(b), float(o), s.has_height)
        for s, g, u, f, b, o in zip(stations, result.gravity, result.gravity_sigma, free_air, bouguer, n)
    ]


class AdjustWindow(QWidget):
    title = "Adjustment"

    def __init__(self, main):
        super().__init__()
        self.main, self.project = main, main.project
        # what the window shows is what the project had when it was opened, as in MATLAB
        self.lines = list(self.project.lines)
        self.opened_with = self.project_now()
        self.stations = list(self.project.stations)
        self.ag_stations = sorted((s.copy() for s in self.project.ag_stations), key=lambda s: s.name)
        self.ag_active = {s.name for s in self.ag_stations}
        self.no_closure = [without_closure(line) for line in self.lines]
        self.line_active = [True] * len(self.lines)
        self.design = None  # (active lines, Adjustment with its design)
        self.result = None
        self.warnings_box = self.residuals_window = self.solution_window = None

        self.ag_list, self.line_list = QListWidget(), QListWidget()
        self.stats_list, self.outlier_list = QListWidget(), QListWidget()
        for widget, tag in (
            (self.ag_list, "lstAbsBenchmarks"), (self.line_list, "lstLines"), (self.stats_list, "lstStats"),
            (self.outlier_list, "lstOutliers"),
        ):
            widget.setObjectName(tag)
            widget.setFont(fixed_font())
        for widget in (self.stats_list, self.outlier_list):
            widget.setSelectionMode(QListWidget.SelectionMode.NoSelection)
        self.ag_list.itemClicked.connect(lambda _: self.ag_selected())
        self.ag_list.itemDoubleClicked.connect(lambda _: self.toggle_ag(self.ag_list.currentRow()))
        self.line_list.currentRowChanged.connect(lambda _: self.paint())
        self.line_list.itemClicked.connect(lambda _: self.paint())
        self.line_list.itemDoubleClicked.connect(lambda _: self.toggle_line(self.line_list.currentRow()))

        conditions = QGroupBox("Condition equations")
        box = QVBoxLayout(conditions)
        box.addWidget(QLabel("Toggle enable/disable AG station (double-click)"))
        box.addWidget(self.ag_list)
        box.addWidget(button("Leave-one-out validation (LOOCV)...", "cmdLoocv", self.run_loocv))
        line_buttons = QHBoxLayout()
        toggle = QLabel("Toggle enable/disable gravity line (double-click)")
        toggle.setWordWrap(True)  # in a small screen it takes two rows; it must not make the window wider
        line_buttons.addWidget(toggle, 1)
        every = "Switch every gravity line: on to off, off to on"
        line_buttons.addWidget(button("T/S", "cmdToggle", self.toggle_all, every))
        line_buttons.addWidget(button("Select from Map...", "cmdSelectMap", self.select_on_map))
        actions = QHBoxLayout()
        actions.addWidget(button("Adjust Network", "cmdAdjust", self.adjust, primary=True))
        actions.addWidget(button("View Solution", "cmdView", self.view))
        actions.addWidget(button("Output Result", "cmdOutput", self.output))
        statistics = QGroupBox("Adjustment Statistics")
        box = QVBoxLayout(statistics)
        box.addWidget(self.stats_list, 1)
        box.addWidget(QLabel("Outlier information"))
        box.addWidget(self.outlier_list, 1)
        left = QWidget()
        column = QVBoxLayout(left)
        column.addWidget(conditions, 2)
        column.addLayout(line_buttons)
        column.addWidget(self.line_list, 3)
        column.addLayout(actions)
        column.addWidget(statistics, 4)
        self.map = MapView(self.stations, self.lines)
        self.map.draw_lines([WRONG if off else NORMAL for off in self.no_closure], self.no_closure)
        self.map.draw_stations(lambda s: s.name in self.ag_active_or_not())
        split = QSplitter()
        split.addWidget(left)
        self.cards = {
            "sigma_0": theme.NumberCard("Variance of unit weight"),
            "chi2": theme.NumberCard("Chi-square test"),
            "dof": theme.NumberCard("Degrees of freedom"),
            "residuals": theme.NumberCard("Residuals, st. dev.", "mGal"),
        }
        right = QWidget()
        column = QVBoxLayout(right)
        column.addWidget(theme.number_row(self.cards.values()))
        column.addWidget(self.map, 1)
        split.addWidget(right)
        split.setStretchFactor(1, 1)
        split.setSizes([430, 900])
        QVBoxLayout(self).addWidget(split)
        self.resize(1350, 820)
        self.fill_ag()
        self.fill_lines()

    def ag_active_or_not(self):
        return {s.name for s in self.ag_stations}

    # ------------------------------------------------------------------ lists
    def fill_ag(self, current=None):
        off = {k: OFF for k, s in enumerate(self.ag_stations) if s.name not in self.ag_active}
        fill_list(self.ag_list, [s.name for s in self.ag_stations], colours=off, current=current)

    def fill_lines(self, current=None):
        names = [f"{line.line_name} ({' '.join(d.label for d in line.directions)})" for line in self.lines]
        off = {k: OFF for k, active in enumerate(self.line_active) if not active}
        yellow = {k: theme.CAUTION for k, no_closure in enumerate(self.no_closure) if no_closure}
        fill_list(self.line_list, names, colours=off, backgrounds=yellow, current=current)

    def paint(self):
        row = self.line_list.currentRow()
        colours, widths = [], []
        for k in range(len(self.lines)):
            colour = NORMAL if self.line_active[k] else SWITCHED_OFF
            colour = WRONG if self.no_closure[k] else colour
            colours.append(SELECTED if k == row else colour)
            widths.append(2 if k == row or not self.line_active[k] else 1)
        self.map.paint_lines(colours, widths)

    def ag_selected(self):
        if self.ag_list.currentItem():
            self.map.select_stations([self.ag_stations[self.ag_list.currentRow()].name])

    def toggle_ag(self, row):
        self.ag_active ^= {self.ag_stations[row].name}
        self.fill_ag(row)
        self.ag_selected()

    def toggle_line(self, row):
        if not self.no_closure[row]:  # a line without closure has nothing to switch on
            self.line_active[row] = not self.line_active[row]
        self.fill_lines(row)
        self.paint()

    def toggle_all(self):
        self.line_active = [a if n else not a for a, n in zip(self.line_active, self.no_closure)]
        self.fill_lines(self.line_list.currentRow())
        self.paint()

    def select_on_map(self):
        self.map.pick_once(self.picked)

    def picked(self, x, y):
        row = self.map.line_at(x, y)
        if row is not None:
            self.line_list.setCurrentRow(row)

    # ------------------------------------------------------------- adjustment
    def active_lines(self):
        return [line for line, active in zip(self.lines, self.line_active) if active]

    def constraints(self):
        return [s for s in self.project_order() if s.name in self.ag_active]

    def project_order(self):
        order = {s.name: k for k, s in enumerate(self.project.ag_stations)}
        return sorted(self.ag_stations, key=lambda s: order.get(s.name, len(order)))

    def project_now(self):
        """What the adjustment uses of the project, to know whether another window changed it."""
        p = self.project
        return (
            [(line.file_name, line.version) for line in p.lines],
            [(s.name, s.x, s.y, s.z, s.absolute_g, s.uncertainty) for s in p.stations],
        )

    def solve(self):
        lines = self.active_lines()
        if self.design is None or [id(v) for v in self.design[0]] != [id(v) for v in lines]:
            self.design = lines, Adjustment(lines, self.stations)
        return self.design[1].invert(self.constraints())

    def adjust(self):
        self.result = None  # View and Output only after a successful adjustment
        if self.opened_with != self.project_now():
            dialogs.tell(
                self, "The project changed",
                "Gravity lines, stations or absolute gravity values were changed after this window was opened, and it "
                "still uses the ones it had then. Close it and open it again to adjust with the changes.",
                careful=True,
            )
        try:
            result = background.run(self, "Adjustment", "Adjusting the network...", lambda progress: self.solve())
        except GravitasError as problem:
            text = problem.message
            if problem.code == "noAG":
                text = ALL_AG_OFF if self.ag_stations else NO_AG_IN_PROJECT
            dialogs.error(self, "Adjustment not run", text)
            return
        self.result = result
        self.show_statistics(result)
        self.show_map(result)
        self.show_residuals(result)
        self.show_warnings(result)

    def show_statistics(self, r):
        rows = [
            f"       Variance unit weight: {r.sigma_0:.3f}",
            f"            Chi-square test: {'passed' if r.chi2_pass else 'NOT passed'}",
            f"         Degrees of freedom: {r.dof}",
            f"                 Iterations: {r.iterations}",
            f"  Res. st.dev (no outliers): {std(r.residuals[r.accepted]):.3f}",
            f"Res. st.dev (with outliers): {std(r.residuals):.3f}",
        ]
        rows += [
            f"Sigmas {name:>6s}: A: {r.apriori_sigmas[name]:.3f} P: {r.aposteriori_sigmas[name]:.3f}"
            for name in r.instruments
        ]
        fill_list(self.stats_list, rows)
        self.cards["sigma_0"].show_value(f"{r.sigma_0:.3f}")
        self.cards["chi2"].show_value("Passed" if r.chi2_pass else "Not passed", alarm=not r.chi2_pass)
        self.cards["dof"].show_value(r.dof)
        self.cards["residuals"].show_value(f"{std(r.residuals[r.accepted]):.3f}")
        flagged = np.flatnonzero(~r.accepted & np.isfinite(r.residuals))
        flagged = flagged[np.argsort(-np.abs(r.residuals[flagged]), kind="stable")]
        self.outliers = [(r.differences[k], float(r.residuals[k])) for k in flagged]
        fill_list(
            self.outlier_list,
            [f"{d.line_name}: {d.instrument:>6s}->{d.second}-{d.first}: {v: .3f}" for d, v in self.outliers],
        )

    def show_map(self, r):
        by_name = {s.name: s for s in self.stations}
        tolerance = OUTLIER_LIMIT * std(r.residuals)
        self.map.draw_residuals(
            [(by_name[d.second], by_name[d.first], v) for d, v in self.outliers],
            [
                f"Outlier: residual > {tolerance:+.2f} mGal ({OUTLIER_LIMIT:.1f} σ)",
                f"Outlier: residual < {-tolerance:+.2f} mGal ({OUTLIER_LIMIT:.1f} σ)",
            ],
        )

    def show_residuals(self, r):
        old, self.residuals_window = self.residuals_window, None
        if old is not None:  # its signal arrives late and must not forget the new window
            old.destroyed.disconnect()
            old.close()
        window = PlotWindow("Adjustment residuals")
        window.destroyed.connect(lambda: setattr(self, "residuals_window", None))
        residuals_figure(window.figure, r.residuals, r.accepted)
        window.show()
        self.residuals_window = window

    def show_warnings(self, r):
        self._close(self.warnings_box)
        self.warnings_box = None
        text = warning_text(r.warnings)
        if text:  # not modal: the map can be used while it is read
            self.warnings_box = QMessageBox(QMessageBox.Icon.Warning, "Adjustment warnings", text, parent=self)
            self.warnings_box.setTextFormat(Qt.TextFormat.PlainText)
            self.warnings_box.setModal(False)
            self.warnings_box.show()

    def _close(self, window):
        if window is not None:
            window.close()

    def closing(self):
        for window in (self.residuals_window, self.warnings_box, self.solution_window):
            self._close(window)

    # ------------------------------------------------------------------ LOOCV
    def run_loocv(self):
        constraints = self.constraints()
        lines = self.active_lines()

        def work(progress):
            def step(text):
                found = re.match(r"LOOCV (\d+)/", text)
                progress(int(found[1]) if found else 0, len(constraints), text)

            return loocv(lines, self.stations, constraints, progress=step)

        try:
            results = background.run(self, "LOOCV", "Running LOOCV...", work, can_cancel=True)
        except background.Cancelled:
            self.window().statusBar().showMessage("LOOCV cancelled.", 8000)
            return
        except GravitasError as problem:
            dialogs.error(self, "LOOCV not run", problem.message)
            return
        self.loocv_results = results
        self.loocv_window = PlotWindow("LOOCV", (1000, 600), self)
        loocv_figure(self.loocv_window.figure, results)
        path = dialogs.save_file(
            self, "Save the LOOCV table (a PNG figure with the same name is also saved)", "loocv_results.csv",
            "Table (*.csv)",
        )
        if path:
            try:
                write_loocv(path, results)
                self.loocv_window.figure.savefig(Path(path).with_suffix(".png"), dpi=200)
            except OSError as problem:
                dialogs.error(self, "LOOCV not saved", f"The LOOCV table could not be saved ({problem}).")
        self.loocv_window.show()

    # ----------------------------------------------------------------- result
    def view(self):
        if self.result is None:
            dialogs.error(
                self, "No solution",
                "Press Adjust first (or adjust again after the last change): there is no solution to show.",
            )
            return
        self._close(self.solution_window)
        self.solution_window = SolutionWindow(self.result)
        self.solution_window.show()

    def output(self):
        if self.result is None:
            dialogs.error(
                self, "Nothing to save",
                "Press Adjust first (or adjust again after the last change): there is no valid adjustment to save.",
            )
            return
        dialogs.run(SaveDialog(self.result, self))


def write_loocv(path, results) -> None:
    with whole_file(path) as new, open(new, "w", newline="", encoding="utf-8") as stream:
        table = csv.writer(stream)
        table.writerow(LOOCV_COLUMNS)
        for r in results:
            row = [getattr(r, name) for name in LOOCV_COLUMNS]
            table.writerow([int(v) if isinstance(v, (bool, np.bool_)) else v for v in row])


class SolutionWindow(QWidget):
    """Table of the adjusted gravity."""

    COLUMNS = ("Benchmark", "Latitude", "Longitude", "Ellipsoidal Height", "Gravity", "Uncertainty")

    def __init__(self, result):
        super().__init__()
        self.rows = solution_rows(result)
        self.setWindowTitle("Adjusted gravity")
        self.sort = QComboBox()
        self.sort.setObjectName("cboSort")
        self.sort.addItems(["Benchmark", "Uncertainty"])
        self.no_g = QCheckBox("Remove benchmarks with no adjusted gravity")
        self.no_g.setObjectName("chkNoGRemove")
        self.no_g.setChecked(True)
        self.no_height = QCheckBox("Remove benchmarks with no ellipsoidal height")
        self.no_height.setObjectName("chkZeroHRemove")
        self.no_height.setChecked(True)
        self.table = QTableWidget(0, len(self.COLUMNS))
        self.table.setObjectName("tblAdj")
        self.table.setHorizontalHeaderLabels(self.COLUMNS)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        options = QHBoxLayout()
        options.addWidget(QLabel("Sort by"))
        options.addWidget(self.sort)
        options.addWidget(self.no_g)
        options.addWidget(self.no_height)
        options.addStretch(1)
        layout = QVBoxLayout(self)
        layout.addLayout(options)
        layout.addWidget(self.table)
        self.sort.currentIndexChanged.connect(lambda _: self.fill())
        self.no_g.toggled.connect(lambda _: self.fill())
        self.no_height.toggled.connect(lambda _: self.fill())
        self.resize(820, 600)
        self.fill()

    def fill(self):
        rows, _ = filter_rows(
            self.rows, self.sort.currentIndex() == 0, self.no_g.isChecked(), self.no_height.isChecked(), None
        )
        self.table.setRowCount(len(rows))
        for k, r in enumerate(rows):
            height = f"{r.height:.3f}" if r.has_height else ""
            texts = (r.station, f"{r.lat:.6f}", f"{r.lon:.6f}", height, f"{r.g:.3f}", f"{r.sigma:.3f}")
            for column, text in enumerate(texts):
                item = QTableWidgetItem(text)
                if column:
                    item.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                self.table.setItem(k, column, item)


class SaveDialog(QDialog):
    """Output file of the adjusted gravity, with the options to leave stations out."""

    def __init__(self, result, parent=None):
        super().__init__(parent)
        self.result_to_save = result
        self.setWindowTitle("Output result")
        self.path = QLineEdit()
        self.path.setObjectName("txtPath")
        self.by_sigma = QCheckBox("Remove if uncertainty >= (mGal)")
        self.by_sigma.setObjectName("chkSigmaRemove")
        self.by_sigma.setChecked(True)
        self.sigma = QLineEdit("1")
        self.sigma.setObjectName("txtSigmaMax")
        self.sigma.setMaximumWidth(80)
        group = QGroupBox("Save options")
        self.alphabetical = QRadioButton("Sort output alphabetically")
        self.alphabetical.setObjectName("optAlphabetically")
        self.alphabetical.setChecked(True)
        self.uncertainty = QRadioButton("Sort output by decreasing uncertainty")
        self.uncertainty.setObjectName("optUncertainty")
        self.no_g = QCheckBox("Remove benchmarks with no adjusted gravity")
        self.no_g.setObjectName("chkNoGRemove")
        self.no_g.setChecked(True)
        self.no_height = QCheckBox("Remove benchmarks with no ellipsoidal height")
        self.no_height.setObjectName("chkZeroHRemove")
        self.no_height.setChecked(True)
        column = QVBoxLayout(group)
        for widget in (self.alphabetical, self.uncertainty, self.no_g, self.no_height):
            column.addWidget(widget)
        layout = QGridLayout(self)
        layout.addWidget(QLabel("Output file"), 0, 0)
        layout.addWidget(self.path, 0, 1, 1, 2)
        layout.addWidget(button("...", "cmdSelect", self.choose), 0, 3)
        layout.addWidget(self.by_sigma, 1, 0, 1, 2)
        layout.addWidget(self.sigma, 1, 2)
        layout.addWidget(group, 2, 0, 1, 4)
        layout.addWidget(button("Save KML", "pushbutton3", self.save_kml), 3, 1)
        layout.addWidget(button("Save", "cmdSave", self.save, primary=True), 3, 2)
        self.resize(560, 260)

    def choose(self):
        path = dialogs.save_file(self, "Save Gravity Results", "gravity_solution.txt", "GRAVITAS solution (*.txt)")
        if path:
            self.path.setText(path)

    def save(self):
        path = self.path.text().strip()
        if not path:
            dialogs.warning(self, "Output not saved", "Select a file before saving!")
            return
        sigma_max = None
        if self.by_sigma.isChecked():
            sigma_max = number(self.sigma.text())
            if not 0 < sigma_max < math.inf:
                dialogs.error(self, "Output not saved", "The uncertainty threshold must be a positive number (mGal).")
                return
        grid = find_geoid(self)
        if grid is None:
            return
        try:
            rows = background.run(
                self, "Output", "Computing the anomalies...",
                lambda progress: solution_rows(self.result_to_save, Geoid(grid)),
            )
            kept, removed = filter_rows(
                rows, self.alphabetical.isChecked(), self.no_g.isChecked(), self.no_height.isChecked(), sigma_max
            )
            if kept:
                write_solution(path, kept)
        except GravitasError as problem:
            dialogs.error(self, "Output not saved", problem.message)
            return
        if not kept:
            dialogs.error(
                self, "Output not saved",
                f"No station is left for the output file: the options removed all {len(rows)} stations ({removed}). "
                "Untick the options that remove them, or enter the station heights (Lines > Benchmarks > "
                "Add/Edit/Remove benchmarks, or Tools > Update station coordinates from a text file (X, Y, Z)). "
                "Nothing was written.",
            )
            return
        self.accept()
        dialogs.tell(
            self, "Output saved",
            f"The adjusted gravity of {len(kept)} stations was written to {path}. Left out by the options: {removed}.",
        )

    def save_kml(self):
        path = self.path.text().strip()
        if not path:
            dialogs.warning(self, "Output not saved", "Select a file before saving!")
            return
        try:
            write_kml(path + ".kml", self.result_to_save.stations, self.result_to_save.gravity)
        except OSError as problem:
            dialogs.error(self, "KML not saved", f"The file {path}.kml cannot be written: {problem.strerror}.")
            return
        dialogs.tell(self, "KML saved", f"The stations were written to {path}.kml.")
