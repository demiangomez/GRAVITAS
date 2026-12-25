"""Main window of GRAVITAS: the project and the menus (MATLAB fg_main and fg_project)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from PySide6.QtCore import QEvent, QSize, Qt
from PySide6.QtGui import QAction
from PySide6.QtWidgets import (
    QApplication,
    QDialog,
    QDialogButtonBox,
    QFrame,
    QGridLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMainWindow,
    QProgressDialog,
    QSizePolicy,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from .. import __version__
from ..core.coordinates import update_coordinates
from ..core.errors import GravitasError
from ..io.exports import export_tablet_database, write_rejected_and_good, write_zero_height
from ..io.project import Project
from . import theme
from .absolute import AbsoluteWindow
from .adjust import AdjustWindow, std
from .common import busy, button, dialogs
from .compare import CompareWindow
from .instruments import InstrumentsWindow
from .line_window import LineWindow
from .plots import PlotWindow, histogram
from .stations import StationsDialog
from .statistics import StatisticsWindow, network_of


class ToolWindow(QMainWindow):
    """Frame of a window of the program: title, status bar and closing."""

    def __init__(self, content, on_close):
        super().__init__()
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self.setWindowTitle(f"GRAVITAS - {content.title}")
        self.content, self._on_close = content, on_close
        size = content.size()
        self.setCentralWidget(content)
        self.statusBar()
        self.resize(size)

    def closeEvent(self, event):
        if hasattr(self.content, "closing"):
            self.content.closing()
        self._on_close(self)
        super().closeEvent(event)


class ProjectDialog(QDialog):
    """Description of a new project."""

    def __init__(self, folder, parent=None):
        super().__init__(parent)
        self.setWindowTitle("New project")
        self.description = QLineEdit()
        self.description.setObjectName("txtProjectDesc")
        buttons = QDialogButtonBox()
        save = buttons.addButton("Save", QDialogButtonBox.ButtonRole.AcceptRole)
        discard = buttons.addButton("Discard", QDialogButtonBox.ButtonRole.RejectRole)
        save.setObjectName("cmdSave")
        save.setProperty("kind", "primary")
        discard.setObjectName("cmdDiscard")
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel(f"Folder: {folder}"))
        layout.addWidget(QLabel("Project description"))
        layout.addWidget(self.description)
        layout.addWidget(buttons)
        self.resize(520, 160)


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("GRAVITAS")
        self.project: Project | None = None
        self.windows: list[ToolWindow] = []
        self.figures: list[PlotWindow] = []
        self._make_menus()
        body = QWidget()
        page = QVBoxLayout(body)
        page.setContentsMargins(0, 0, 0, 0)
        page.setSpacing(0)
        page.addWidget(self._header())
        inside = QVBoxLayout()
        inside.setContentsMargins(24, 18, 24, 12)
        inside.setSpacing(14)
        inside.addWidget(self._project_card())
        self.numbers = {
            "instruments": theme.NumberCard("Gravimeters"),
            "lines": theme.NumberCard("Gravity lines"),
            "stations": theme.NumberCard("Stations"),
            "ag_stations": theme.NumberCard("AG stations"),
        }
        for card in self.numbers.values():
            theme.shadow(card)
        inside.addWidget(theme.number_row(self.numbers.values()))
        title = theme.section("Main tasks")
        title.setFont(theme.ui_font(13))
        title.setIndent(16)  # where the rounded corner of the buttons ends, in line with the card of the project
        inside.addSpacing(4)
        inside.addWidget(title)
        inside.addLayout(self._tasks())
        inside.addStretch(1)
        credit = QLabel("Geodesy and Geodynamics Group | School of Earth Sciences | The Ohio State University")
        credit.setProperty("role", "secondary")
        credit.setAlignment(Qt.AlignmentFlag.AlignCenter)
        inside.addWidget(credit)
        page.addLayout(inside, 1)
        self.setCentralWidget(body)
        self.resize(940, 690)

    def _header(self):
        header = QFrame()
        header.setProperty("role", "banner")
        row = QHBoxLayout(header)
        row.setContentsMargins(24, 12, 24, 12)
        row.setSpacing(20)
        logo = theme.Drawing("logo_banner.svg", 72, "Logo of GRAVITAS")
        logo.setObjectName("logo")
        row.addWidget(logo)
        names = QVBoxLayout()
        names.setSpacing(5)
        name = theme.Drawing("wordmark.svg", 34, "GRAVITAS")
        name.setObjectName("wordmark")
        subtitle = QLabel("Gravity adjustment program")
        subtitle.setProperty("role", "subtitle")
        names.addStretch(1)
        names.addWidget(name)
        names.addWidget(subtitle)
        names.addStretch(1)
        row.addLayout(names, 1)
        version = QLabel(f"Version {__version__}")
        version.setProperty("role", "chip")
        row.addWidget(version, 0, Qt.AlignmentFlag.AlignVCenter)
        return header

    def _project_card(self):
        card = QFrame()
        card.setProperty("role", "card")
        theme.shadow(card)
        row = QHBoxLayout(card)
        row.setContentsMargins(16, 12, 16, 12)
        row.setSpacing(16)
        tile = QFrame()
        tile.setProperty("role", "tile")
        tile.setFixedSize(56, 56)
        drawing = QLabel()
        drawing.setPixmap(theme.icon("folder").pixmap(QSize(32, 32), self.devicePixelRatioF()))
        drawing.setAlignment(Qt.AlignmentFlag.AlignCenter)
        within = QVBoxLayout(tile)
        within.setContentsMargins(0, 0, 0, 0)
        within.addWidget(drawing)
        row.addWidget(tile)
        texts = QVBoxLayout()
        texts.setSpacing(1)
        caption = QLabel("WORKING FOLDER")
        caption.setProperty("role", "caption")
        caption.setFont(theme.ui_font(10))
        self.project_label = theme.PathLabel()
        self.project_label.setProperty("role", "project")
        self.folder_label = theme.PathLabel()
        self.folder_label.setObjectName("lblFolder")
        self.folder_label.setProperty("role", "secondary")
        for label in (caption, self.project_label, self.folder_label):
            texts.addWidget(label)
        row.addLayout(texts, 1)
        self.show_folder("Not set", "Choose the folder of your project to start")
        row.addWidget(button("Set working folder...", "openProject", self.set_working_folder, primary=True))
        return card

    def show_folder(self, name, path):
        """Name of the project in large letters, and its folder below; the whole path is in the tooltip."""
        self.project_label.setText(name)
        self.folder_label.setText(path)
        self.folder_label.setToolTip(path)

    def _tasks(self):
        """Large buttons for the menus used most, in the order of the work. Each one is the same action as its menu."""
        grid = QGridLayout()
        grid.setSpacing(14)
        self.project_tasks = []
        for k, (text, drawing, tag, needs_project) in enumerate(
            (
                ("Gravimeters", "gravimeter", "mnuAddInstrument", True),
                ("Gravity lines", "line", "mnuGravityLine", True),
                ("Station coordinates", "coordinates", "mnuUpdateCoordinates", True),
                ("Absolute gravity", "absolute", "mnuAbsoluteGravity", True),
                ("Network adjustment", "adjust", "mnuAdjust", True),
                ("Line statistics", "statistics", "cmdLineStats", True),
                ("Benchmarks", "station", "mnuAddEditRemoveBenchmark", True),
                ("Compare two solutions", "compare", "mnuCompareSolutions", False),
            )
        ):
            action = self.findChild(QAction, tag)
            task = QToolButton()
            task.setObjectName(f"task_{tag}")
            task.setProperty("role", "task")
            task.setText(text)
            task.setIcon(theme.icon(drawing))
            task.setIconSize(QSize(40, 40))
            task.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextUnderIcon)
            task.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
            task.setFixedHeight(126)
            task.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
            task.clicked.connect(lambda checked=False, action=action: action.trigger())
            theme.shadow(task)
            if needs_project:
                task.setEnabled(False)
                task.setToolTip("Set the working folder first")
                self.project_tasks.append(task)
            grid.addWidget(task, k // 4, k % 4)
        return grid

    def show_numbers(self):
        for name, card in self.numbers.items():
            card.show_value(None if self.project is None else len(getattr(self.project, name)))

    def changeEvent(self, event):
        if event.type() == QEvent.Type.ActivationChange and hasattr(self, "numbers"):
            self.show_numbers()  # another window may have added lines or stations
        super().changeEvent(event)

    def _make_menus(self):
        bar = self.menuBar()
        folders = bar.addMenu("Folders")
        self._add(folders, "Set working folder...", "mnuSetWorkingFolder", self.set_working_folder)
        instruments = bar.addMenu("Instruments")
        self._add(
            instruments, "Add/remove/modify instrument", "mnuAddInstrument", lambda: self.show_window(InstrumentsWindow)
        )
        self._add(instruments, "Statistics...", "mnuInstStatistics", self.instrument_residuals)
        self._add(instruments, "Drifts...", "mnuInstDrifts", self.instrument_drifts)
        lines = bar.addMenu("Lines")
        self._add(lines, "Add/Edit gravity line...", "mnuGravityLine", self.edit_line)
        stations = lines.addMenu("Benchmarks")
        self._add(stations, "Add/Edit/Remove benchmarks...", "mnuAddEditRemoveBenchmark", self.edit_stations)
        self._add(stations, "Output benchmarks with no height", "mnuZeroHeight", self.export_zero_height)
        self._add(lines, "Line Statistics...", "cmdLineStats", self.line_statistics)
        self._add(lines, "View/Export rejected benchmarks", "mnuRejected", self.export_rejected)
        self._add(lines, "Export database for tablet...", "mnuExportDatabase", self.export_database)
        gravity = bar.addMenu("Gravity")
        self._add(
            gravity, "Absolute gravity points", "mnuAbsoluteGravity", lambda: self.show_window(AbsoluteWindow)
        )
        adjustment = gravity.addMenu("Adjustment")
        self._add(adjustment, "Adjust...", "mnuAdjust", self.open_adjustment)
        self.project_menus = [instruments, lines, gravity]
        for menu in self.project_menus:
            menu.setEnabled(False)
        tools = bar.addMenu("Tools")
        self._add(tools, "Compare two solutions...", "mnuCompareSolutions", lambda: self.show_window(CompareWindow))
        self._add(
            tools, "Update station coordinates from a text file (X, Y, Z)...", "mnuUpdateCoordinates",
            self.update_coordinates,
        )

    def _add(self, menu, text, tag, action):
        item = QAction(text, self)
        item.setObjectName(tag)
        item.setMenuRole(QAction.MenuRole.NoRole)  # macOS must not move it to another menu
        item.triggered.connect(lambda checked=False: action())
        menu.addAction(item)

    # ---------------------------------------------------------------- windows
    def show_window(self, kind):
        """Open a window, or bring it to the front when it is already open."""
        for window in self.windows:
            if type(window.content) is kind:
                window.raise_()
                window.activateWindow()
                return window.content
        with busy():
            window = ToolWindow(kind(self), self._closed)
        self.windows.append(window)
        window.show()
        if hasattr(window.content, "opened"):
            window.content.opened()
        return window.content

    def _closed(self, window):
        if window in self.windows:
            self.windows.remove(window)
        self.show_numbers()

    def close_project_windows(self):
        for window in list(self.windows) + self.figures:
            window.close()
        self.figures = []

    def closeEvent(self, event):
        self.close_project_windows()
        super().closeEvent(event)

    # ---------------------------------------------------------------- project
    def set_working_folder(self):
        folder = dialogs.folder(self, "Select the working folder:")
        if folder:
            self.open_folder(folder)

    def open_folder(self, folder) -> bool:
        """Open the project of a folder; offers to import a MATLAB project or to create a new one."""
        project = None
        try:
            if Project.is_project(folder):
                with busy():
                    project = Project.open(folder)
            elif Project.is_matlab_project(folder):
                project = self.import_matlab(Path(folder))
            else:
                project = self.create_project(folder)
        except GravitasError as problem:
            if problem.code == "damaged":
                listed = "\n".join(f"  - {text}" for text in problem.message.splitlines())
                dialogs.error(
                    self, "Damaged project files",
                    "This project cannot be opened, because GRAVITAS cannot read these files of the project folder:\n"
                    f"{listed}\nRestore these files from a backup copy of the project, or move out of the folder a file "
                    "that is not part of the project. Nothing was changed.",
                )
            else:
                dialogs.error(self, "Project not opened", problem.message)
        if project is None:
            return False
        self.close_project_windows()
        self.project = project
        self.show_folder(project.description or Path(project.folder).name, str(project.folder))
        for menu in self.project_menus:
            menu.setEnabled(True)
        for task in self.project_tasks:
            task.setEnabled(True)
            task.setToolTip("")
        self.show_numbers()
        return True

    def create_project(self, folder):
        answer = dialogs.question(
            self, "Folder structure check not passed!",
            "The folder structure of a gravity project was not detected. Would you like to create it?", ["Yes", "No"],
            "No",
        )
        if answer != "Yes":
            return None
        dialog = ProjectDialog(folder, self)
        if not dialog.exec():
            dialogs.warning(
                self, "No project",
                "The project was not created (the project window was closed without pressing Save).",
            )
            return None
        try:
            return Project.create(folder, dialog.description.text().strip())
        except OSError as problem:
            raise GravitasError("write", f"The project cannot be created in {folder}: {problem.strerror}.") from problem

    def import_matlab(self, source: Path):
        """The MATLAB project is only read; the new project goes to a folder next to it."""
        target = source.with_name(source.name + "_python")
        number = 2
        while target.exists():
            target = source.with_name(f"{source.name}_python_{number}")
            number += 1
        answer = dialogs.question(
            self, "Project of the MATLAB version",
            f"{source} is a project of the MATLAB version of GRAVITAS. It will be imported into a new folder:\n\n"
            f"{target}\n\nThe MATLAB project is not changed.",
            ["Import", "Cancel"], "Cancel",
        )
        if answer != "Import":
            return None
        progress = QProgressDialog("Importing the project...", "", 0, 100, self)
        progress.setCancelButton(None)
        progress.setWindowModality(Qt.WindowModality.WindowModal)

        def step(k, total):
            progress.setMaximum(total)
            progress.setValue(k)
            QApplication.processEvents()

        try:
            return Project.import_matlab(source, target, step)
        except OSError as problem:
            raise GravitasError("write", f"The project cannot be written in {target}: {problem.strerror}.") from problem
        finally:
            progress.close()
            progress.deleteLater()

    # ----------------------------------------------------------------- checks
    def has_instruments(self) -> bool:
        if not self.project.instruments:
            dialogs.warning(
                self, "No gravimeter calibrations",
                "There are no gravimeter calibrations in this project. Before you start, load the calibration of every "
                "gravimeter used in your lines.\n\nTo load a calibration, select Instruments > Add/remove/modify "
                "instrument > New and follow the instructions.",
            )
        return bool(self.project.instruments)

    def has_lines(self) -> bool:
        if not self.project.lines:
            dialogs.warning(
                self, "No lines",
                "This project has no gravity lines yet. Load lines first (Lines > Add/Edit gravity line).",
            )
        return bool(self.project.lines)

    def has_stations(self, action) -> bool:
        if not self.project.stations:
            dialogs.info(
                self, "No stations",
                "There are no stations in this project yet. Stations are created when lines are loaded. Load the lines "
                f"first (Lines > Add/Edit gravity line), then {action}.",
            )
        return bool(self.project.stations)

    # ------------------------------------------------------------ instruments
    def instrument_residuals(self):
        self._instrument_histogram(
            "residual", "mGal", "Delta residuals for instrument", "Residual [mGal]", lambda line, i: line.residuals[i]
        )

    def instrument_drifts(self):
        self._instrument_histogram(
            "drift", "mGal/h", "Drifts for instrument", "Drift [mGal/h]", lambda line, i: [line.drifts[i]]
        )

    def _instrument_histogram(self, quantity, unit, title, label, values_of):
        if not self.has_instruments():
            return
        names = sorted(self.project.instruments)
        k = dialogs.choose(self, "Select an instrument", "Select an instrument", names)
        if k is None:
            return
        name = names[k]
        values = [
            v for line in self.project.lines if name in line.instruments
            for v in values_of(line, line.instruments.index(name))
        ]
        values = np.array([v for v in values if np.isfinite(v)])
        if not len(values):
            dialogs.info(
                self, "No lines",
                f"There are no lines measured with gravimeter {name} in this project yet. Load its lines first (Lines "
                "> Add/Edit gravity line), then open this window again.",
            )
            return
        if len(values) < 2:
            reason = " (one drift per line: two or more lines measured with this gravimeter)" * (quantity == "drift")
            dialogs.info(
                self, "One value only",
                f"Gravimeter {name} has only one {quantity} value in this project ({values[0]:.4f} {unit}), so no "
                f"histogram can be drawn. The histogram needs at least two values{reason}.",
            )
            return
        window = PlotWindow(f"{title} {name}")
        ax = window.figure.add_subplot()
        histogram(ax, values, 100)
        ax.set_title(f"Standard deviation: {std(values):5.2f} {unit}", fontsize=11)
        ax.set_xlabel(label)
        window.destroyed.connect(lambda _=None: self.figures.remove(window) if window in self.figures else None)
        self.figures.append(window)
        window.show()

    # ------------------------------------------------------------------ lines
    def edit_line(self):
        if self.has_instruments():
            self.show_window(LineWindow)

    def line_statistics(self):
        if self.has_lines():
            self.show_window(StatisticsWindow)

    def open_adjustment(self):
        if self.has_lines():
            try:
                self.show_window(AdjustWindow)
            except GravitasError as problem:
                dialogs.error(self, "Adjustment not opened", problem.message)

    def edit_stations(self):
        StationsDialog(self.project, parent=self).exec()

    def _export(self, path, action) -> bool:
        try:
            with busy():
                action(path)
            return True
        except (OSError, ValueError) as problem:
            dialogs.error(
                self, "File not written",
                f"The file {path} cannot be written (check the folder and that the file is not open in another "
                f"program). Choose the menu again and save it in another folder. ({problem})",
            )
            return False

    def export_database(self):
        if not self.has_stations("export the database"):
            return
        path = dialogs.save_file(self, "Export database for tablet", "gravitas_database.xls", "Excel 97-2003 (*.xls)")
        if path and self._export(
            path, lambda p: export_tablet_database(p, self.project.stations, self.project.instruments)
        ):
            dialogs.info(self, "Database exported", f"Successfully exported the database to {path}")

    def export_zero_height(self):
        if not self.has_stations("export the stations with zero height"):
            return
        found = [s for s in self.project.stations if abs(s.height) < 0.01]
        if not found:
            dialogs.info(
                self, "No stations with zero height",
                "Every station of this project has a height. No file was written.",
            )
            return
        path = dialogs.save_file(
            self, "Output KML with benchmarks with zero height", "stations_zero_height.kmz", "Google Earth (*.kmz *.kml)"
        )
        if path and self._export(path, lambda p: write_zero_height(p, found)):
            plural = "station" if len(found) == 1 else "stations"
            dialogs.info(self, "KML export", f"KML file written: {path} ({len(found)} {plural} with zero height).")

    def export_rejected(self):
        if not self.has_lines():
            return
        path = dialogs.save_file(
            self, "Save the KML file of the gravity lines", "gravity_lines_rejected_and_good.kml", "Google Earth (*.kml)"
        )
        if not path:
            return
        count = []
        nodes = network_of(self.project.lines, self.project.stations).nodes()
        if self._export(path, lambda p: count.extend(write_rejected_and_good(p, self.project.lines, nodes))):
            dialogs.info(
                self, "KML export", f"KML file written: {path} ({count[0]} rejected and {count[1]} good lines)."
            )

    # ------------------------------------------------------------------ tools
    def update_coordinates(self):
        if self.project is None:
            dialogs.error(
                self, "Update coordinates",
                "Open a project first (Folders > Set working folder): the coordinates are updated in the project "
                "database and lines.",
            )
            return
        path = dialogs.open_file(
            self, "Choose the GNSS coordinate file",
            "GNSS coordinate file (name, ..., X, Y, Z in columns 1, 3, 4, 5) (*)",
        )
        if not path:
            return
        try:
            rows, _ = update_coordinates(self.project, path)
        except GravitasError as problem:
            dialogs.error(self, "Coordinates not updated", problem.message)
            return
        text = coordinate_summary(rows)
        n = sum(r.status == "to update" for r in rows)
        if not n:
            dialogs.warning(self, "Nothing to update", text)
            return
        accept = f"Update {n} stations"
        if dialogs.question(self, "Update coordinates", text, [accept, "Cancel"], "Cancel") != accept:
            return
        try:
            with busy():
                rows, summary = update_coordinates(self.project, path, apply=True)
        except GravitasError as problem:
            dialogs.error(self, "Coordinates not updated", problem.message)
            return
        done = sum(r.status == "updated" for r in rows)
        dialogs.info(
            self, "Coordinates updated", f"{done} stations updated in the database and in their lines. {summary}"
        )


def coordinate_summary(rows, most=12) -> str:
    def count(status):
        return sum(r.status == status for r in rows)

    lines = [
        f"{len(rows)} stations in the file:",
        f"   {count('to update')} to update",
        f"   {count('conflict: has height')} already with a height (not changed)",
        f"   {count('conflict: shift')} more than 2 km from their a priori position (not changed)",
        f"   {count('not found')} not in the project",
        f"   {count('repeated in file')} repeated in the file",
    ]
    problems = [r for r in rows if r.status != "to update"]
    for r in problems[:most]:
        detail = f"      {r.station}: {r.status}"
        if r.status == "conflict: shift":
            detail += f" ({r.shift_m / 1000:.1f} km)"
        elif r.status == "not found" and r.closest:
            detail += f" (closest: {r.closest}, {r.closest_km:.2f} km)"
        lines.append(detail)
    if len(problems) > most:
        lines.append(f"      ... and {len(problems) - most} more")
    return "\n".join(lines)
