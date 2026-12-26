"""Lists and tables used with the mouse, as a person does.

A click marks the row under the mouse and nothing moves. The lists and tables of every window are found and clicked
here; a new one that is not in WINDOWS is a failure (test_no_list_is_forgotten).
"""

import ast
import copy
from pathlib import Path

import pytest
from conftest import EXAMPLE, TABLET, press
from PySide6.QtCore import QEvent, QPoint, QPointF, Qt
from PySide6.QtGui import QMouseEvent
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QAbstractItemView, QApplication, QListWidget, QTableWidget

import gravitas_adjust
from gravitas_adjust.core.line import GravityLine
from gravitas_adjust.gui.absolute import AbsoluteWindow
from gravitas_adjust.gui.adjust import AdjustWindow
from gravitas_adjust.gui.common import fill_list
from gravitas_adjust.gui.compare import CompareWindow
from gravitas_adjust.gui.line_window import FIRST_READING, LineWindow
from gravitas_adjust.gui.stations import CoordinatesDialog, StationsDialog
from gravitas_adjust.gui.statistics import StatisticsWindow
from gravitas_adjust.gui.tablet import TabletDialog, tablet_lines
from gravitas_adjust.io.line_file import tablet_line_table

GUI = Path(gravitas_adjust.__file__).parent / "gui"


# ---------------------------------------------------------------------- the mouse
def settle():
    for _ in range(3):
        QApplication.processEvents()


def rows_of(box) -> int:
    return box.model().rowCount()


def shorten(box):
    """Room for a few rows only, so that the list has to be moved to see the others."""
    rows = max(1, min(4, rows_of(box) - 1))
    head = box.horizontalHeader().height() if isinstance(box, QTableWidget) else 0
    bar = box.horizontalScrollBar().sizeHint().height()
    index = box.model().index(0, 0)
    box.setMinimumHeight(0)
    box.setFixedHeight(head + bar + rows * box.visualRect(index).height() + 8)
    settle()


def in_view(box) -> list[int]:
    """Rows that are seen whole."""
    area = box.viewport().rect()
    places = ((row, box.visualRect(box.model().index(row, 0))) for row in range(rows_of(box)))
    return [row for row, place in places if place.top() >= 0 and place.bottom() <= area.bottom()]


def double_click(viewport, button, keys, point):
    """The four events of a double click. QTest.mouseDClick was not used: only one of six reached the list."""
    kinds = (QEvent.Type.MouseButtonPress, QEvent.Type.MouseButtonRelease,
             QEvent.Type.MouseButtonDblClick, QEvent.Type.MouseButtonRelease)
    for kind in kinds:
        held = Qt.MouseButton.NoButton if kind == QEvent.Type.MouseButtonRelease else button
        place = QPointF(point)
        QApplication.sendEvent(viewport, QMouseEvent(kind, place, viewport.mapToGlobal(place), button, held, keys))


def use_rows(box, click=QTest.mouseClick) -> int:
    """Click the first and the last row in view, with the list at its end, middle and start. Returns the clicks."""
    shorten(box)
    bar, name, clicks = box.verticalScrollBar(), box.objectName(), 0
    for position in (bar.maximum(), bar.maximum() // 2, 0):
        for which in (-1, 0):
            bar.setValue(position)
            settle()
            row, before = in_view(box)[which], bar.value()
            place = box.visualRect(box.model().index(row, 0))
            click(box.viewport(), Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier,
                  QPoint(place.left() + 5, place.center().y()))
            settle()
            clicks += 1
            assert bar.value() == before, f"{name}: a click on row {row} moved the list from {before} to {bar.value()}"
            if box.selectionMode() != QAbstractItemView.SelectionMode.NoSelection:
                marked = {i.row() for i in box.selectedIndexes()}
                assert box.currentRow() == row and marked <= {row}, (
                    f"{name}: a click on row {row} left row {box.currentRow()} in use and {marked} marked"
                )
                selectable = box.model().flags(box.model().index(row, 0)) & Qt.ItemFlag.ItemIsSelectable
                assert marked or not selectable, f"{name}: a click on row {row} did not mark it"
    return clicks


# ------------------------------------------------------ the windows, with data in every list
def adjusted(main, answers):
    window = main.show_window(AdjustWindow)
    press(window, "cmdAdjust")
    return window


def solution(main, answers):
    window = adjusted(main, answers)
    press(window, "cmdView")
    return window.solution_window


def line(main, answers):
    window = main.show_window(LineWindow)
    window.line, window.from_project = main.project.lines[0].deep_copy(), True
    window.instrument_list.setCurrentRow(window.names.index(window.line.instruments[0]))
    window.direction_list.setCurrentRow(0)
    return window


def compared(main, answers):
    window = main.show_window(CompareWindow)
    old = EXAMPLE / "expected_solution.txt"
    new = Path(main.project.folder) / "new_solution.txt"
    new.write_text(old.read_text().replace("980129.022", "980130.022"))
    window.old.setText(str(old))
    window.new.setText(str(new))
    press(window, "cmdCompare")
    return window


def statistics(main, answers):
    window = main.show_window(StatisticsWindow)
    window.line_list.setCurrentRow(0)
    return window


WINDOWS = {  # file of the window: how to open it
    "absolute.py": [lambda main, answers: main.show_window(AbsoluteWindow)],
    "adjust.py": [adjusted, solution],
    "compare.py": [compared],
    "line_window.py": [line],
    "stations.py": [lambda main, answers: StationsDialog(main.project)],
    "statistics.py": [statistics],
    "tablet.py": [
        lambda main, answers: TabletDialog(tablet_lines(tablet_line_table(EXAMPLE / f"{TABLET[0]}.xlsx")), GravityLine())
    ],
}


def boxes(window):
    return window.findChildren(QListWidget) + window.findChildren(QTableWidget)


@pytest.fixture
def many(example):
    """The example project with 40 gravimeters more, 8 of them also in the first line."""
    line = example.project.lines[0]
    name, observations = line.instruments[0], line.select(line.instruments[0])
    for k in range(40):
        example.project.instruments[f"z{k:03d}"] = example.project.instruments[name].copy()
        if k < 8:
            for o in observations:
                line.observations.append(copy.copy(o))
                line.observations[-1].instrument = f"z{k:03d}"
    line.sort_stations()
    line.update_design()
    line.compute_deltas()
    return example


@pytest.mark.parametrize("file", WINDOWS)
def test_click_on_every_list(many, answers, file):
    for make in WINDOWS[file]:
        names = [box.objectName() for box in boxes(make(many, answers))]
        for name in names:
            window = make(many, answers)  # as just opened: a click on one list fills others
            window.show()
            box = next(b for b in boxes(window) if b.objectName() == name)
            if rows_of(box):
                assert use_rows(box) == 6
            else:  # filled only when there is something to say
                assert name in ("lstOutliers", "lstAG"), f"{name} is empty: it was not tested"


@pytest.mark.parametrize("file", ["adjust.py", "statistics.py"])
def test_double_click_on_every_list(many, answers, file):
    """A double click switches a row off and on: it stays marked and in its place."""
    window = WINDOWS[file][0](many, answers)
    for box in boxes(window):
        if rows_of(box):
            received = []
            box.itemDoubleClicked.connect(received.append)
            assert use_rows(box, double_click) == len(received)


def test_gravimeter_in_use_is_the_one_marked(many, answers):
    window = line(many, answers)
    use_rows(window.instrument_list)
    assert window.instrument() == window.instrument_list.selectedItems()[0].text()


@pytest.mark.parametrize("new_row", [0, 3])
def test_click_on_another_row_after_typing_a_reading(many, answers, new_row):
    """The reading typed is kept in its own row, and the row clicked is the one in use."""
    window = line(many, answers)
    window.show()
    window.activateWindow()
    table, observation = window.table, window.observations[1]
    settle()
    value = f"{observation.raw_data[0] + 3:.3f}"
    others = [list(o.raw_data) for o in window.observations if o is not observation]
    cell = table.visualItemRect(table.item(1, FIRST_READING)).center()
    QTest.mouseClick(table.viewport(), Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, cell)
    QTest.mouseDClick(table.viewport(), Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, cell)
    settle()
    editor = QApplication.focusWidget()
    editor.selectAll()
    QTest.keyClicks(editor, value)
    place = table.visualItemRect(table.item(new_row, FIRST_READING)).center()
    editor.clearFocus()  # what the computer does before it gives the click to the table
    QTest.mouseClick(table.viewport(), Qt.MouseButton.LeftButton, Qt.KeyboardModifier.NoModifier, place)
    settle()
    assert f"{observation.raw_data[0]:.3f}" == value
    assert [list(o.raw_data) for o in window.observations if o is not observation] == others
    assert table.currentRow() == new_row and {i.row() for i in table.selectedIndexes()} == {new_row}


# ---------------------------------------------------------------------- nothing is left out
def calls(path, names) -> list[str]:
    tree = ast.walk(ast.parse(path.read_text(encoding="utf-8")))
    found = [node.func for node in tree if isinstance(node, ast.Call)]
    return [n for f in found if (n := getattr(f, "attr", getattr(f, "id", ""))) in names]


def only_to_read(many) -> dict:
    """Tables that are a drawing of a file: nothing in them can be chosen or changed."""
    table = CoordinatesDialog(many.project, many).table
    assert table.selectionMode() == QAbstractItemView.SelectionMode.NoSelection
    assert table.editTriggers() == QAbstractItemView.EditTrigger.NoEditTriggers
    assert table.focusPolicy() == Qt.FocusPolicy.NoFocus
    return {"stations.py": 1}


def test_no_list_is_forgotten(many, answers):
    """Every list and table written in the program is in one of the windows clicked above, or is only to read."""
    kinds = ("QListWidget", "QTableWidget", "QTreeWidget", "QListView", "QTableView", "QTreeView")
    written = {path.name: n for path in GUI.glob("*.py") if (n := len(calls(path, kinds)))}
    clicked = {file: sum(len(boxes(make(many, answers))) for make in makes) for file, makes in WINDOWS.items()}
    for file, n in only_to_read(many).items():
        clicked[file] += n
    assert written == clicked


def test_lists_are_filled_only_by_fill_list():
    """No other function removes or makes rows of a list: that is what moved it in the middle of a click."""
    changes = ("addItem", "takeItem", "insertItem", "insertItems", "QListWidgetItem", "removeRow", "insertRow")
    found = {path.name: names for path in GUI.glob("*.py") if (names := sorted(set(calls(path, changes))))}
    assert found == {"common.py": ["QListWidgetItem", "addItem", "takeItem"]}
    for path in GUI.glob("*.py"):
        text = path.read_text(encoding="utf-8")
        assert not [w for w in ("_list.clear()", "table.clear", "summary.clear()", "setRowCount(0)") if w in text], path


# ---------------------------------------------------------------------- fill_list
@pytest.mark.parametrize("coloured", [False, True])
def test_list_filled_again_during_the_click(qapp, coloured):
    """Any window: a list that is written again when its row changes, also with other colours."""
    box = QListWidget()
    names = [f"row {k}" for k in range(60)]

    def fill():
        row = box.currentRow()
        fill_list(box, names, colours={row: "#123456"} if coloured else None, current=row)

    fill()
    box.currentRowChanged.connect(lambda _: fill())
    box.itemClicked.connect(lambda _: fill())
    box.show()
    use_rows(box)
    marked = [k for k in range(60) if box.item(k).font().bold()]
    assert marked == ([box.currentRow()] if coloured else [])


def test_shorter_and_longer_list(qapp):
    """Fewer or more rows: the texts, the colours and the row selected are the new ones."""
    box = QListWidget()
    fill_list(box, ["a", "b", "c"], colours={0: "#123456"}, backgrounds={1: "#abcdef"}, current=2)
    fill_list(box, ["d", "e"])
    assert [box.item(k).text() for k in range(box.count())] == ["d", "e"]
    assert box.currentRow() == -1 and not box.selectedItems()
    assert not box.item(0).font().bold() and box.item(1).background().style() == Qt.BrushStyle.NoBrush
    fill_list(box, "fghi", current=3)
    assert box.count() == 4 and [i.text() for i in box.selectedItems()] == ["i"]
