"""Gravimeters and their calibration tables (MATLAB fg_instruments)."""

from __future__ import annotations

import math
import re

import numpy as np
from PySide6.QtWidgets import QComboBox, QHBoxLayout, QLabel, QPlainTextEdit, QVBoxLayout, QWidget

from ..core.errors import GravitasError
from . import background
from .common import button, dialogs, number, save_first

SCINTREX = (
    "For a Scintrex CG-5 or CG-6, paste the values of the file example/scintrex_unit_calibration.txt (0, 100, 200, "
    "..., 7000)."
)


MOST = 12  # names of lines in a message


def count_lines(lines) -> str:
    return f"{len(lines)} saved gravity line" + ("s" if len(lines) != 1 else "")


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
            "Remove the selected gravimeter and its calibration file (not allowed while a saved gravity line uses it)",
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
            "Calibration curve (mGal at counter readings 0, 100, 200, ...; one value per row, or spaces or commas)"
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
        self.shown_text = self.table.toPlainText()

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
        if self.table.toPlainText() == self.shown_text:
            values = self.project.instruments[name]  # the box shows three decimals: the table is not rounded by Save
        try:
            lines = background.run(
                self, "Calibration", f"Checking the gravity lines of gravimeter {name}...",
                lambda progress: self.project.lines_to_recalibrate(name, values),
            )
            if lines and not self.may_update(name, lines):
                return
            background.run(
                self, "Calibration", f"Saving the calibration of gravimeter {name}...",
                lambda progress: self.project.save_calibration(name, values, lines),
            )
        except GravitasError as problem:
            dialogs.error(self, "Calibration not saved", problem.message)
            return
        self.shown_text = self.table.toPlainText()
        self.table.document().setModified(False)
        self.window().statusBar().showMessage(f"Calibration of {name} saved ({len(values)} values).", 8000)
        if lines:
            for window in self.main.windows:
                if hasattr(window.content, "lines_updated"):
                    window.content.lines_updated()
            dialogs.tell(
                self, "Gravity lines updated",
                f"The calibration of gravimeter {name} and {count_lines(lines)} were saved. Repeat the network "
                "adjustment to use them.",
            )

    def may_update(self, name, lines) -> bool:
        """Two confirmations before the saved lines are converted with the new calibration."""
        opened = sorted({
            line.line_name or "new gravity line" for w in self.main.windows if hasattr(w.content, "unsaved_lines")
            for line in w.content.unsaved_lines().values() if name in line.instruments
        })
        if opened:
            dialogs.error(
                self, "Calibration not saved",
                f"These gravity lines measured with gravimeter {name} are open with changes that were not saved: "
                f"{', '.join(opened)}.\n\nSave them, or close their window without saving, and then save the "
                "calibration.",
            )
            return False
        names = [line.file_name for line in lines]
        listed = "\n".join(names[:MOST] + ([f"... and {len(names) - MOST} more"] if len(names) > MOST else []))
        update = "Update the gravity lines"
        answer = dialogs.question(
            self, "Update the saved gravity lines?",
            f"The new calibration of gravimeter {name} changes {count_lines(lines)} of this project:\n{listed}\n\n"
            "Do you want to save the calibration and update these gravity lines?\n\nCancel: nothing is saved.",
            [update, "Cancel"], "Cancel",
        )
        if answer != update:
            return False
        sure = "Yes, update"
        answer = dialogs.question(
            self, "Are you sure?",
            f"The readings of gravimeter {name} in {count_lines(lines)} will be converted again with the new calibration, "
            "and the gravity differences and drifts of these gravity lines will change.\n\nThis action cannot be undone.",
            [sure, "Cancel"], "Cancel",
        )
        return answer == sure

    def create(self):
        name = dialogs.text(
            self, "New gravimeter",
            "Name of the gravimeter, as written in the files with the gravity readings (for example g101):"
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
                f"Gravimeter {name} was not removed, because gravity line {opened[0]}, open in the window of the gravity "
                "lines, was measured with it.",
            )
            return
        if users:
            dialogs.error(
                self, "Gravimeter in use",
                f"Gravimeter {name} was not removed, because these saved gravity lines were measured with "
                f"it:\n{', '.join(users)}\n\nTheir adjustment needs its calibration. To change the calibration, paste the "
                "new table and press Save. To remove the gravimeter, first move the files of those gravity lines out of "
                "the lines folder of the project.",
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
