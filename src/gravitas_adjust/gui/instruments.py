"""Gravimeters and their calibration tables (MATLAB fg_instruments)."""

from __future__ import annotations

import math
import re

import numpy as np
from PySide6.QtWidgets import QComboBox, QHBoxLayout, QLabel, QPlainTextEdit, QVBoxLayout, QWidget

from ..core.errors import GravitasError
from .common import button, dialogs, number, save_first

SCINTREX = (
    "For a Scintrex CG-5 or CG-6, paste the values of the file example/scintrex_unit_calibration.txt (0, 100, 200, "
    "..., 7000)."
)


class InstrumentsWindow(QWidget):
    title = "Gravimeters"

    def __init__(self, main):
        super().__init__()
        self.main, self.project = main, main.project
        self.drop = QComboBox()
        self.drop.setObjectName("dropInstruments")
        self.drop.activated.connect(lambda _: self.selected())
        self.new = button("New", "cmdNew", self.create)
        self.remove = button(
            "Remove", "cmdRemove", self.delete,
            "Remove the selected gravimeter and its calibration file (not allowed while a saved line uses it)",
        )
        self.save = button("Save", "cmdSave", self.store, primary=True)
        row = QHBoxLayout()
        row.addWidget(QLabel("Instrument"))
        row.addWidget(self.drop, 1)
        for widget in (self.new, self.remove, self.save):
            row.addWidget(widget)
        self.table = QPlainTextEdit()
        self.table.setObjectName("txtCalibration")
        layout = QVBoxLayout(self)
        layout.addLayout(row)
        label = QLabel(
            "Calibration curve (mGal at counter readings 0, 100, 200, ...; one value per line, or spaces or commas)"
        )
        label.setWordWrap(True)
        layout.addWidget(label)
        layout.addWidget(self.table, 1)
        self.resize(560, 520)
        self.fill()

    def names(self) -> list[str]:
        return sorted(self.project.instruments)

    def fill(self, current=None):
        for window in self.main.windows:
            if hasattr(window.content, "instruments_changed"):
                window.content.instruments_changed()
        self.drop.clear()
        self.drop.addItems(self.names())
        if current in self.names():
            self.drop.setCurrentText(current)
        for widget in (self.save, self.remove):
            widget.setEnabled(bool(self.names()))
        self.show_calibration()

    def unsaved(self) -> str:
        if not self.table.document().isModified() or not self.shown_name:
            return ""
        return f"The calibration of gravimeter {self.shown_name} was changed and not saved."

    def save_all(self) -> bool:
        self.drop.setCurrentText(self.shown_name)
        self.store()
        return not self.unsaved()

    def selected(self):
        """Another gravimeter was chosen in the list."""
        wanted = self.drop.currentText()
        if wanted != self.shown_name and self.unsaved() and not save_first(self, self.unsaved(), self.save_all):
            self.drop.setCurrentText(self.shown_name)
            return
        self.drop.setCurrentText(wanted)
        self.show_calibration()

    def show_calibration(self):
        """The calibration of the selected gravimeter; a new one has none yet."""
        table = self.project.instruments.get(self.drop.currentText())
        self.shown_name = self.drop.currentText()
        empty = table is None or (len(table) == 1 and table[0] == 0)
        self.table.setPlainText("" if empty else "\n".join(f"{v:.3f}" for v in table))

    def store(self):
        tokens = self.table.toPlainText().replace(",", " ").replace("...", "").split()
        values = np.array([number(t) for t in tokens])
        if not tokens or not np.isfinite(values).all():
            wrong = " ".join(t for t, v in zip(tokens, values) if not math.isfinite(v))
            reason = f"because {wrong} is not a number" if tokens else "because the box is empty"
            dialogs.error(
                self, "Calibration not saved",
                f"The calibration was not saved {reason}. Paste only the column of values in mGal of the calibration "
                "table.",
            )
            return
        falls = np.flatnonzero(np.diff(values) <= 0)
        if len(values) < 3 or len(falls):
            if len(falls):
                k = int(falls[0])
                detail = (
                    f"The calibration was not saved: value {k + 2} ({values[k + 1]:.3f}) is not larger than value "
                    f"{k + 1} ({values[k]:.3f}), and the values must increase."
                )
            else:
                detail = f"The calibration was not saved: it has {len(values)} values and at least 3 are needed."
            dialogs.error(self, "Calibration not saved", f"{detail}\n\n{SCINTREX}")
            return
        name = self.drop.currentText()
        previous = self.project.instruments[name]
        self.project.instruments[name] = values
        try:
            self.project.save_instrument(name)
        except GravitasError as problem:
            self.project.instruments[name] = previous
            dialogs.error(self, "Calibration not saved", problem.message)
            return
        self.table.document().setModified(False)
        self.window().statusBar().showMessage(f"Calibration of {name} saved ({len(values)} values).", 8000)

    def create(self):
        name = dialogs.text(
            self, "New gravimeter", "Name of the gravimeter, as written in the line files (for example g101):"
        )
        if name is None:
            return
        name = name.strip().lower()  # the line files are read in lower case
        if not re.fullmatch(r"[a-z0-9_-]{1,31}", name):
            dialogs.error(
                self, "Instrument not created",
                "The instrument name must use letters, digits, - or _ only (for example g101), and no more than 31, "
                "which is the limit of the sheet names of Excel in the database for the tablet.",
            )
            return
        if name in (n.lower() for n in self.project.instruments):
            dialogs.error(self, "Instrument not created", f"An instrument named {name} already exists in this project.")
            return
        if self.unsaved() and not save_first(self, self.unsaved(), self.save_all):
            return
        self.project.instruments[name] = np.zeros(1)
        try:
            self.project.save_instrument(name)
        except GravitasError as problem:
            del self.project.instruments[name]
            dialogs.error(self, "Instrument not created", problem.message)
            return
        self.fill(name)
        dialogs.info(
            self, "New gravimeter",
            f"Gravimeter {name} was created without calibration values.\n\nPaste its calibration table in the "
            "Calibration curve box (only the column of values in mGal, one value per counter reading 0, 100, 200, ...) "
            "and press Save.",
        )

    def delete(self):
        name = self.drop.currentText()
        if not name:
            dialogs.info(self, "No gravimeters", "There are no gravimeters in this project to remove.")
            return
        users = self.project.lines_using(name)
        opened = [line.line_name for w in self.main.windows if hasattr(w.content, "lines_open")
                  for line in w.content.lines_open() if name in line.instruments]
        if opened and not users:
            dialogs.error(
                self, "Gravimeter in use",
                f"Gravimeter {name} was not removed, because line {opened[0]}, open in the window of the gravity lines, "
                "was measured with it.",
            )
            return
        if users:
            dialogs.error(
                self, "Gravimeter in use",
                f"Gravimeter {name} was not removed, because these saved lines were measured with it:\n"
                f"{', '.join(users)}\n\nTheir adjustment needs its calibration. To change the calibration, paste the "
                "new table and press Save. To remove the gravimeter, first move the files of those lines out of the "
                "lines folder of the project.",
            )
            return
        answer = dialogs.question(
            self, "Remove gravimeter",
            f"Remove gravimeter {name}? Its calibration file instruments/{name}.json will be deleted. This cannot be "
            "undone.",
            ["Remove", "Cancel"], "Cancel",
        )
        if answer != "Remove":
            return
        try:
            self.project.remove_instrument(name)
        except GravitasError as problem:
            dialogs.error(self, "Gravimeter not removed", problem.message)
            return
        self.fill()
        dialogs.tell(self, "Gravimeter removed", f"Gravimeter {name} was removed from this project.")
