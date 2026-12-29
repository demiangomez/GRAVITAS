"""Main window of GRAVITAS: the project and the menus (MATLAB fg_main and fg_project)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from PySide6.QtCore import QEvent, QLockFile, QSize, QSysInfo, Qt, QTimer, QUrl
from PySide6.QtGui import QAction, QDesktopServices
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QFrame,
    QGridLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMainWindow,
    QSizePolicy,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from .. import __version__
from ..core.coordinates import update_coordinates
from ..core.errors import GravitasError
from ..io.exports import export_tablet_database, write_no_height, write_rejected_and_good
from ..io.project import Project, line_from_dict
from ..io.recovery import Recovery
from ..io.session_log import log
from ..io.settings import user_folder
from . import background, theme
from .absolute import AbsoluteWindow
from .adjust import AdjustWindow, std
from .common import busy, button, dialogs, keep_on_screen, save_first, waiting
from .compare import CompareWindow
from .instruments import InstrumentsWindow
from .line_window import LineWindow
from .notices import NoticeButton, notices
from .plots import PlotWindow, histogram
from .stations import CoordinatesDialog, StationsDialog
from .statistics import StatisticsWindow, network_of


LOCK = "in_use.lock"  # in the folder of an open project
DRAFTS_EVERY = 10  # seconds between two copies of the work that was not saved


class ToolWindow(QMainWindow):
    """Frame of a window of the program: title, status bar and closing."""

    def __init__(self, content, on_close):
        super().__init__()
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self.setWindowTitle(f"GRAVITAS - {content.title}")
        self.content, self._on_close = content, on_close
        self.discard = False  # close without asking about the changes
        size = content.size()
        self.setCentralWidget(content)
        self.statusBar()
        self.resize(size)

    def showEvent(self, event):
        super().showEvent(event)
        if not event.spontaneous():  # after the system has put the frame
            QTimer.singleShot(0, self, lambda: keep_on_screen(self))

    def can_close(self) -> bool:
        """Nothing is lost by closing: there are no changes, they were saved now, or the user does not want them."""
        what = "" if self.discard or not hasattr(self.content, "unsaved") else self.content.unsaved()
        if not what:
            return True
        self.raise_()
        self.activateWindow()
        return save_first(self, what, self.content.save_all)

    def closeEvent(self, event):
        if waiting.questions or not self.can_close():
            event.ignore()
            return
        self.discard = True
        if hasattr(self.content, "closing"):
            self.content.closing()
        self._on_close(self)
        for graph in self.findChildren(PlotWindow):  # they are deleted with this window: nobody can use them now
            graph.close()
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
        self.finished = False  # closed: it opens nothing more
        self.windows: list[ToolWindow] = []
        self.figures: list[PlotWindow] = []
        self.lock: QLockFile | None = None
        self.recovery: Recovery | None = None
        self.drafts_timer = QTimer(self, interval=1000 * DRAFTS_EVERY)
        self.drafts_timer.timeout.connect(self.keep_drafts)
        self._make_menus()
        body = QWidget()
        page = QVBoxLayout(body)
        page.setContentsMargins(0, 0, 0, 0)
        page.setSpacing(0)
        page.addWidget(self._header())
        inside = QVBoxLayout()
        inside.setContentsMargins(24, 18, 24, 12)
        inside.setSpacing(14)
        inside.addWidget(self._project_panel())
        inside.addSpacing(8)
        inside.addLayout(self._tasks())
        inside.addStretch(1)
        credit = QLabel("Geodesy and Geodynamics Group | School of Earth Sciences | The Ohio State University")
        credit.setProperty("role", "secondary")
        credit.setAlignment(Qt.AlignmentFlag.AlignCenter)
        inside.addWidget(credit)
        page.addLayout(inside, 1)
        self.setCentralWidget(body)
        body.setFocus()  # no button starts with the frame of the keyboard
        self.resize(940, 640)

    def showEvent(self, event):
        super().showEvent(event)
        if not event.spontaneous():  # after the system has put the frame
            QTimer.singleShot(0, self, lambda: keep_on_screen(self))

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
        row.addWidget(NoticeButton(notices), 0, Qt.AlignmentFlag.AlignVCenter)
        return header

    def _project_panel(self):
        """What the program has open, in one panel: the folder and how much it holds. The buttons are apart, below."""
        panel = QFrame()
        panel.setObjectName("project_panel")
        panel.setProperty("role", "card")
        theme.shadow(panel)
        column = QVBoxLayout(panel)
        column.setContentsMargins(0, 0, 0, 0)
        column.setSpacing(0)
        row = QHBoxLayout()
        row.setContentsMargins(20, 14, 16, 14)
        row.setSpacing(14)
        drawing = QLabel()
        drawing.setPixmap(theme.icon("folder").pixmap(QSize(30, 30), self.devicePixelRatioF()))
        row.addWidget(drawing)
        texts = QVBoxLayout()
        texts.setSpacing(3)
        caption = QLabel("WORKING FOLDER")
        caption.setProperty("role", "caption")
        self.folder_label = theme.PathLabel()
        self.folder_label.setObjectName("lblFolder")
        self.folder_label.setProperty("role", "secondary")
        texts.addWidget(caption)
        texts.addWidget(self.folder_label)
        row.addLayout(texts, 1)
        row.addWidget(button("Set working folder", "openProject", self.set_working_folder, primary=True))
        column.addLayout(row)
        column.addWidget(theme.thin_line(horizontal=True))
        self.numbers = {
            "instruments": theme.NumberCard("Gravimeters", flat=True),
            "lines": theme.NumberCard("Gravity lines", flat=True),
            "stations": theme.NumberCard("Stations", flat=True),
            "ag_stations": theme.NumberCard("AG stations", flat=True),
        }
        counts = QHBoxLayout()
        counts.setContentsMargins(0, 12, 0, 12)
        counts.setSpacing(0)
        for k, number in enumerate(self.numbers.values()):
            if k:
                counts.addWidget(theme.thin_line(horizontal=False))
            counts.addWidget(number, 1)
        column.addLayout(counts)
        self.show_folder("Not set", "")
        return panel

    def show_folder(self, folder, description):
        """Path of the working folder; the whole path and the description of the project are in the tooltip."""
        self.folder_label.setText(folder)
        self.folder_label.setToolTip(f"{folder}\n{description}" if description else folder)

    def _tasks(self):
        """Large buttons for the menus used most, in the order of the work. Each one is the same action as its menu.
        All the texts have one line, so that the drawings and the texts are at the same height."""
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
            grid.setColumnStretch(k % 4, 1)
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
        self._add(tools, "Open the folder of the session logs", "mnuLogs", self.open_logs)

    def _add(self, menu, text, tag, action):
        item = QAction(text, self)
        item.setObjectName(tag)
        item.setMenuRole(QAction.MenuRole.NoRole)  # macOS must not move it to another menu

        def chosen(checked=False):
            # the menu bar of macOS does not go through the filter of the clicks
            if background.running() or self.finished:
                return
            log.write("menu", text, tag)
            action()

        item.triggered.connect(chosen)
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
        if self.finished:  # closed while the window was made
            window.deleteLater()
            return None
        log.write("opened", window.content.title)
        self.windows.append(window)
        window.show()
        if hasattr(window.content, "opened"):
            window.content.opened()
        return window.content

    def _closed(self, window):
        log.write("closed", window.content.title)
        if window in self.windows:
            self.windows.remove(window)
        if not self.finished:
            self.show_numbers()
        self.keep_drafts()

    def keep_drafts(self):
        """Copy of the unsaved work of every window, for the case that the program stops suddenly."""
        if self.recovery is not None:
            drafts = {}
            for window in self.windows:
                if hasattr(window.content, "drafts") and not window.discard:
                    drafts |= window.content.drafts()
            self.recovery.keep(drafts)

    def windows_can_close(self) -> bool:
        return all(window.can_close() for window in list(self.windows))

    def close_project_windows(self):
        """Close them without questions: windows_can_close comes first."""
        for window in list(self.windows):
            window.discard = True
            window.close()
        for window in self.figures:
            window.close()
        self.figures = []

    def leave_project(self):
        self.drafts_timer.stop()
        self.recovery = None
        if self.lock is not None:
            self.lock.unlock()
            self.lock = None

    def closeEvent(self, event):
        if waiting.questions or not self.windows_can_close():
            event.ignore()
            return
        self.finished = True
        self.close_project_windows()
        self.leave_project()
        super().closeEvent(event)

    # ---------------------------------------------------------------- project
    def set_working_folder(self):
        folder = dialogs.folder(self, "Select the working folder:")
        if folder:
            self.open_folder(folder)

    def open_folder(self, folder) -> bool:
        """Open the project of a folder; offers to import a MATLAB project or to create a new one."""
        if not self.windows_can_close():
            return False
        folder = Path(folder)
        same = self.project is not None and self.lock is not None and folder.resolve() == self.project.folder.resolve()
        lock = self.lock if same else None
        project = None
        try:
            if Project.lost_database(folder) and not self.recover_files(folder, [folder / "project.json"]):
                return False
            if Project.is_project(folder):
                if not same:
                    free, lock = self.take(folder)
                    if not free:
                        return False
                project = self.read_project(folder)
            elif Project.is_matlab_project(folder):
                project = self.import_matlab(Path(folder))
            else:
                project = self.create_project(folder)
        except GravitasError as problem:
            project = None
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
            if lock is not None and not same:
                lock.unlock()
            return False
        if lock is None:  # a project that was made now
            lock = self.take(project.folder)[1]
        self.close_project_windows()
        if not same:
            self.leave_project()
        self.lock, self.project = lock, project
        self.show_folder(str(project.folder), project.description)
        for menu in self.project_menus:
            menu.setEnabled(True)
        for task in self.project_tasks:
            task.setEnabled(True)
            task.setToolTip("")
        self.show_numbers()
        self.recover_work()
        self.recovery = self.recovery or Recovery(project.folder)
        self.drafts_timer.start()
        return True

    def take(self, folder) -> tuple[bool, QLockFile | None]:
        """Mark the project as open, so that two programs never write on it. (it can be opened, its mark)."""
        lock = QLockFile(str(Path(folder) / LOCK))
        lock.setStaleLockTime(0)  # a long session is not an abandoned one; one of a program that ended is
        if lock.tryLock(0):
            return True, lock
        if lock.error() != QLockFile.LockError.LockFailedError:
            dialogs.warning(
                self, "Read-only project",
                f"GRAVITAS cannot write in {folder}. You can look at the project and adjust it, but nothing can be saved "
                "in it. To change it, copy the folder to another place and open the copy.",
            )
            return True, None
        _, computer, _ = lock.getLockInfo()
        if not computer or computer == QSysInfo.machineHostName():
            dialogs.error(
                self, "Project already open",
                f"The project {folder} is already open in another window of GRAVITAS on this computer. Use that window, or "
                "close it first.",
            )
            return False, None
        answer = dialogs.question(
            self, "Project open on another computer",
            f"The project {folder} is open in GRAVITAS on the computer {computer}, or GRAVITAS did not close well there. "
            "If both save, the changes of one of them are lost.\n\nOpen it only if nobody is working on it now.",
            ["Open anyway", "Cancel"], "Cancel",
        )
        if answer != "Open anyway":
            return False, None
        (Path(folder) / LOCK).unlink(missing_ok=True)
        return True, lock if lock.tryLock(0) else None

    def read_project(self, folder):
        """The project of a folder; when files are damaged and their previous version is good, it offers that one."""
        def read():
            return background.run(
                self, "Working folder", "Opening the project...", lambda progress: Project.open(folder, progress)
            )

        try:
            return read()
        except GravitasError as problem:
            files = getattr(problem, "files", [])
            if not Project.can_recover(folder, files):
                raise
            if not self.recover_files(folder, files):
                return None
        return read()

    def recover_files(self, folder, files) -> bool:
        listed = "\n".join(f"  - {path.relative_to(folder).as_posix()}" for path in files)
        answer = dialogs.question(
            self, "Damaged project files",
            f"GRAVITAS cannot read these files of the project:\n{listed}\n\nThe previous version of each one, from before "
            "the last time it was saved, is in the folder backup. GRAVITAS can put it back; the last change of these files "
            "is lost, and the damaged files are kept in backup/damaged.",
            ["Use the previous version", "Cancel"], "Cancel",
        )
        if answer == "Cancel":
            return False
        Project.recover(folder, files)
        return True

    def recover_work(self):
        """Offer the work that a session that did not end well left without saving."""
        recovery = Recovery(self.project.folder)
        drafts = recovery.found()
        if not drafts:
            return
        lines, values = {}, None
        for draft in drafts:  # the newest version of each line stays
            try:
                if draft["kind"] == "line":
                    lines[draft["file_name"]] = line_from_dict(draft["line"], draft["file_name"])
                elif draft["kind"] == "ag_values":
                    values = {name: list(pair) for name, pair in draft["values"].items()}
            except (KeyError, TypeError, ValueError, IndexError, AttributeError):
                continue
        listed = [f"  - gravity line {line.line_name}{'' if name else ' (new)'}" for name, line in lines.items()]
        listed += ["  - values of the absolute gravity stations"] * (values is not None)
        if not listed:
            recovery.clear()
            return
        answer = dialogs.question(
            self, "Work that was not saved",
            f"GRAVITAS did not close well the last time. This work was not saved ({drafts[-1]['saved']:%Y-%m-%d %H:%M}):\n"
            + "\n".join(listed) + "\n\nRecover it? It opens in its window, and the project does not change until you press "
            "Save there.",
            ["Recover", "Discard"], "Recover",
        )
        if answer == "Discard":
            recovery.clear()
            return
        if lines:
            self.show_window(LineWindow).recover(lines)
        if values is not None:
            self.show_window(AbsoluteWindow).recover(values)
        self.recovery = recovery
        self.keep_drafts()

    def create_project(self, folder):
        answer = dialogs.question(
            self, "Folder structure check not passed!",
            "The folder structure of a gravity project was not detected. Would you like to create it?", ["Yes", "No"],
            "No",
        )
        if answer != "Yes":
            return None
        dialog = ProjectDialog(folder, self)
        if not dialogs.run(dialog):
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
        try:
            return background.run(
                self, "Project of the MATLAB version", "Importing the project...",
                lambda progress: Project.import_matlab(source, target, progress), can_cancel=True,
            )
        except background.Cancelled:
            return None  # nothing of the new folder is left
        except OSError as problem:
            raise GravitasError("write", f"The project cannot be written in {target}: {problem.strerror}.") from problem

    # ----------------------------------------------------------------- checks
    def has_instruments(self) -> bool:
        if not self.project.instruments:
            dialogs.warning(
                self, "No gravimeter calibrations",
                "There are no gravimeter calibrations in this project. Before you start, load the calibration of every "
                "gravimeter used in your gravity lines.\n\nTo load a calibration, select Instruments > Add/remove/modify "
                "instrument > New and follow the instructions.",
            )
        return bool(self.project.instruments)

    def has_lines(self) -> bool:
        if not self.project.lines:
            dialogs.warning(
                self, "No gravity lines",
                "This project has no gravity lines yet. Load lines first (Lines > Add/Edit gravity line).",
            )
        return bool(self.project.lines)

    def has_stations(self, action) -> bool:
        if not self.project.stations:
            dialogs.info(
                self, "No stations",
                "There are no stations in this project yet. Stations are created when gravity lines are loaded. Load the "
                f"lines first (Lines > Add/Edit gravity line), then {action}.",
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
                self, "No gravity lines",
                f"There are no gravity lines measured with gravimeter {name} in this project yet. Load its lines first "
                "(Lines > Add/Edit gravity line), then open this window again.",
            )
            return
        if len(values) < 2:
            one_drift = " (one drift per gravity line: two or more lines measured with this gravimeter)"
            reason = one_drift * (quantity == "drift")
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
        dialogs.run(StationsDialog(self.project, parent=self))

    def _export(self, path, action) -> bool:
        try:
            with busy():
                action(path)
            return True
        except GravitasError as problem:
            dialogs.error(self, "File not written", problem.message)
            return False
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
            dialogs.tell(self, "Database exported", f"Successfully exported the database to {path}")

    def export_zero_height(self):
        if not self.has_stations("export the stations with no ellipsoidal height"):
            return
        found = [s for s in self.project.stations if not s.has_height]
        if not found:
            dialogs.info(
                self, "No file written",
                "There are 0 stations in this project with no ellipsoidal height.",
            )
            return
        path = dialogs.save_file(
            self, "Output KML with benchmarks with no ellipsoidal height", "stations_no_height.kmz",
            "Google Earth (*.kmz *.kml)",
        )
        if path and self._export(path, lambda p: write_no_height(p, found)):
            plural = "station" if len(found) == 1 else "stations"
            dialogs.tell(
                self, "KML export", f"KML file written: {path} ({len(found)} {plural} with no ellipsoidal height)."
            )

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
            dialogs.tell(
                self, "KML export", f"KML file written: {path} ({count[0]} rejected and {count[1]} good gravity lines)."
            )

    # ------------------------------------------------------------------ tools
    def open_logs(self):
        folder = user_folder() / "logs"
        if not folder.is_dir() or not QDesktopServices.openUrl(QUrl.fromLocalFile(str(folder))):
            dialogs.info(self, "Session logs", f"The logs of the last sessions are in the folder {folder}")

    def update_coordinates(self):
        if self.project is None:
            dialogs.error(
                self, "Update coordinates",
                "Open a project first (Folders > Set working folder): the coordinates are updated in the project "
                "database and gravity lines.",
            )
            return
        if not self.project.stations:
            dialogs.error(
                self, "No stations",
                "This project has no stations yet: they are created when gravity lines are loaded. Load the lines first "
                "(Lines > Add/Edit gravity line), then their coordinates.",
            )
            return
        if not dialogs.run(CoordinatesDialog(self.project, self)):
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
            rows, summary = background.run(
                self, "Update coordinates", "Updating the stations and their gravity lines...",
                lambda progress: update_coordinates(self.project, path, apply=True),
            )
        except GravitasError as problem:
            dialogs.error(self, "Coordinates not updated", problem.message)
            return
        done = sum(r.status == "updated" for r in rows)
        dialogs.tell(
            self, "Coordinates updated", f"{done} stations updated in the database and in their gravity lines. {summary}"
        )


def coordinate_summary(rows, most=12) -> str:
    def count(status):
        return sum(r.status == status for r in rows)

    lines = [
        f"{len(rows)} stations in the file:",
        f"   {count('to update')} to update",
        f"   {count('conflict: has height')} with ellipsoidal height (not changed)",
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
