"""Choice of the lines of a tablet file (app Log4G) to load (MATLAB fg_load_from_tablet)."""

from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime

from PySide6.QtCore import Qt
from PySide6.QtGui import QColor
from PySide6.QtWidgets import QDialog, QHeaderView, QLabel, QTableWidget, QTableWidgetItem, QVBoxLayout

from ..core.errors import GravitasError
from ..core.observation import matlab_number
from . import theme
from .common import button, dialogs

COLUMNS = ("Line", "Start Station", "End Station", "Gravimeter", "Operator", "Date", "Line Status", "Load")


@dataclass
class TabletLine:
    line: str
    stations: list[str]
    gravimeter: str
    operator: str
    date: str
    status: str

    @property
    def start(self) -> str:
        return self.stations[0]

    @property
    def end(self) -> str:
        """The lines go and come back: the last station is in the middle of the rows."""
        return self.stations[max(1, -(-len(self.stations) // 2)) - 1]


def _text(value) -> str:
    if value is None:
        return ""
    return matlab_number(value) if isinstance(value, (int, float)) else str(value).strip()


def tablet_lines(rows) -> list[TabletLine]:
    """Lines of the table of the sheet LINE-STRUCT."""
    header = [_text(v).lower() for v in rows[0]] if rows else []
    wanted = ("line", "benchmark", "instrument", "user", "timestamp", "line status")
    missing = [name for name in wanted if name not in header]
    if missing:
        raise GravitasError("tablet", f"The sheet LINE-STRUCT has no column(s) {', '.join(missing)}.")
    at = {name: header.index(name) for name in wanted}
    groups: dict[str, list] = {}
    for row in rows[1:]:
        if _text(row[at["line"]]):
            groups.setdefault(_text(row[at["line"]]), []).append(row)
    result = []
    for name in sorted(groups):
        def column(key, rows=groups[name]):
            return [_text(row[at[key]]) for row in rows]

        gravimeters, operators, states = (set(column(k)) for k in ("instrument", "user", "line status"))
        first = groups[name][0][at["timestamp"]]
        result.append(
            TabletLine(
                name,
                column("benchmark"),
                gravimeters.pop() if len(gravimeters) == 1 else "ERROR",
                operators.pop() if len(operators) == 1 else "MULTIPLE",
                f"{first:%Y-%m-%d}" if isinstance(first, datetime) else _text(first)[:10],
                "ERROR" if len(states) > 1 else "CLOSED" if states == {"CERRADA"} else "INCONSISTENT",
            )
        )
    return result


class TabletDialog(QDialog):
    """exec() returns 1 when lines were chosen; they are in self.chosen."""

    def __init__(self, lines, loaded_line, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Load gravity lines from a tablet file")
        self.lines, self.chosen = lines, []
        stations = {s.name for s in loaded_line.stations}
        used = set(loaded_line.instruments)
        self.allowed = [
            not stations or ({s.lower() for s in t.stations} <= stations and t.gravimeter.lower() not in used)
            for t in lines
        ]
        self.table = QTableWidget(len(lines), len(COLUMNS))
        self.table.setObjectName("listOfTabletLines")
        self.table.setHorizontalHeaderLabels(COLUMNS)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        for row, t in enumerate(lines):
            for column, text in enumerate((t.line, t.start, t.end, t.gravimeter, t.operator, t.date, t.status, "")):
                item = QTableWidgetItem(text)
                item.setFlags(Qt.ItemFlag.ItemIsEnabled)
                if column == len(COLUMNS) - 1:
                    item.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsUserCheckable)
                    item.setCheckState(Qt.CheckState.Unchecked)
                item.setBackground(QColor(theme.GOOD if self.allowed[row] else theme.HOVER))
                item.setForeground(QColor(theme.TEXT))
                self.table.setItem(row, column, item)
        layout = QVBoxLayout(self)
        layout.addWidget(
            QLabel("Gravity lines highlighted in green are compatible with previously loaded lines, and can be loaded")
        )
        layout.addWidget(self.table)
        layout.addWidget(button("Load", "LoadButton", self.load, primary=True))
        self.resize(900, 420)

    def load(self):
        rows = [
            r for r in range(len(self.lines))
            if self.table.item(r, len(COLUMNS) - 1).checkState() == Qt.CheckState.Checked
        ]
        chosen = [self.lines[r] for r in rows]
        if not chosen:
            dialogs.error(self, "Empty selection", "No gravity lines selected")
        elif not all(self.allowed[r] for r in rows):
            dialogs.error(
                self, "Invalid Gravity Line Selection",
                "The selected gravity line(s) cannot be loaded due to a conflict with existing line(s). This may be due to "
                "mismatched stations or repeated use of gravimeter(s).",
            )
        elif (
            len({(t.start, t.end) for t in chosen}) > 1 or len({t.gravimeter for t in chosen}) < len(chosen)
        ):
            dialogs.error(
                self, "Invalid gravity line selection",
                "All selected gravity lines must contain the same stations and use different gravimeters",
            )
        else:
            self.chosen = [t.line for t in chosen]
            self.accept()
