"""Comparison of two solution files (MATLAB fg_compare_solutions). It does not need an open project."""

from __future__ import annotations

import csv
import math
from pathlib import Path

from PySide6.QtWidgets import QGridLayout, QHBoxLayout, QLabel, QLineEdit, QListWidget, QVBoxLayout, QWidget

from ..core.compare import compare_solutions
from ..core.errors import GravitasError
from ..io.whole_file import whole_file
from .common import button, dialogs, fill_list, fixed_font, number
from .plots import PlotWindow, comparison_figures

COLUMNS = (
    "station", "lat", "lon", "g_old", "g_new", "dg", "sigma_old", "sigma_new", "dsigma", "dfree_air", "dbouguer",
)


class CompareWindow(QWidget):
    title = "Compare two solutions"

    def __init__(self, main=None):
        super().__init__()
        self.comparison = None
        self.figures = []
        grid = QGridLayout()
        self.old, self.new = QLineEdit(), QLineEdit()
        for row, (label, box, tag) in enumerate((("Old solution:", self.old, "Old"), ("New solution:", self.new, "New"))):
            box.setObjectName(f"txt{tag}")
            grid.addWidget(QLabel(label), row, 0)
            grid.addWidget(box, row, 1)
            grid.addWidget(button("Browse...", f"cmdBrowse{tag}", lambda box=box: self.browse(box)), row, 2)
        self.threshold = QLineEdit("0.5")
        self.threshold.setObjectName("txtThreshold")
        self.threshold.setMaximumWidth(80)
        self.figures_button = button("Figures", "cmdFigures", self.show_figures)
        self.save_button = button("Save table...", "cmdSave", self.save_table)
        options = QHBoxLayout()
        options.addWidget(QLabel("Large gravity change if |old - new| > (mGal):"))
        options.addWidget(self.threshold)
        options.addWidget(button("Compare", "cmdCompare", self.compare, primary=True))
        for widget in (self.figures_button, self.save_button):
            widget.setEnabled(False)
            options.addWidget(widget)
        options.addStretch(1)
        self.summary = QListWidget()
        self.summary.setObjectName("lstSummary")
        self.summary.setFont(fixed_font())
        fill_list(
            self.summary, ["Choose the old and the new solution files (GRAVITAS Output files) and press Compare."]
        )
        layout = QVBoxLayout(self)
        layout.addLayout(grid)
        layout.addLayout(options)
        layout.addWidget(self.summary, 1)
        self.resize(900, 600)

    def browse(self, box):
        path = dialogs.open_file(
            self, "Choose a GRAVITAS solution file", "GRAVITAS solution (*.txt);;All files (*)"
        )
        if path:
            box.setText(path)

    def compare(self):
        old, new = self.old.text().strip(), self.new.text().strip()
        threshold = number(self.threshold.text())
        if not old or not new:
            dialogs.error(self, "Compare solutions", "Choose both solution files first (Browse...).")
            return
        if Path(old) == Path(new):
            dialogs.error(self, "Compare solutions", "The old and the new solution are the same file.")
            return
        if not 0 < threshold < math.inf:
            dialogs.error(
                self, "Compare solutions", "The threshold must be a positive number in mGal (for example 0.5)."
            )
            return
        try:
            self.comparison = compare_solutions(old, new, threshold)
        except (GravitasError, OSError) as problem:
            dialogs.error(self, "Solutions not compared", str(problem))
            return
        fill_list(self.summary, self.comparison.text())
        for widget in (self.figures_button, self.save_button):
            widget.setEnabled(bool(self.comparison.common))

    def show_figures(self):
        self.figures = []
        for title, size, draw in comparison_figures(self.comparison):
            window = PlotWindow(title, size, self)
            draw(window.figure)
            window.show()
            self.figures.append(window)

    def save_table(self):
        path = dialogs.save_file(
            self, "Save the per-station differences (old minus new)", "solution_differences.csv", "Table (*.csv)"
        )
        if not path:
            return
        try:
            with whole_file(path) as new, open(new, "w", newline="", encoding="utf-8") as stream:
                table = csv.writer(stream)
                table.writerow(COLUMNS)
                table.writerows([getattr(c, name) for name in COLUMNS] for c in self.comparison.common)
        except OSError as problem:
            dialogs.error(self, "Table not saved", f"The table could not be saved: {problem.strerror}")
