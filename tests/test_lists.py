"""Clicks with the mouse on long lists: the row under the mouse is the one selected, and the list does not move."""

import copy

import pytest
from conftest import control
from PySide6.QtCore import QPoint, Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QListWidget

from gravitas_adjust.gui.common import fill_list
from gravitas_adjust.gui.line_window import LineWindow


def click_rows(box):
    """Click rows in view at the middle and at the end of the list; each one must be selected, without moving it."""
    QApplication.processEvents()
    bar = box.verticalScrollBar()
    assert bar.maximum() > 0, "the list must be longer than its box"
    for position in (bar.maximum(), bar.maximum() // 2, bar.maximum()):
        bar.setValue(position)
        for part in (0.5, 0.25, 0.7):
            QApplication.processEvents()
            before = bar.value()
            point = QPoint(20, int(part * box.viewport().height()))
            row = box.row(box.itemAt(point))
            QTest.mouseClick(box.viewport(), Qt.MouseButton.LeftButton, pos=point)
            QApplication.processEvents()
            assert (box.currentRow(), [box.row(i) for i in box.selectedItems()], bar.value()) == (row, [row], before)


def test_gravimeters_of_the_line_window(main, saved_example):
    assert main.open_folder(saved_example)
    first = next(iter(main.project.instruments.values()))
    for k in range(40):
        name = f"z{k:03d}"
        main.project.instruments[name] = copy.copy(first)
    window = main.show_window(LineWindow)
    click_rows(control(window, "dropInstruments"))
    assert window.instrument() == window.instrument_list.selectedItems()[0].text()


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
    box.resize(200, 200)
    box.show()
    click_rows(box)
    marked = [k for k in range(60) if box.item(k).font().bold()]
    assert marked == ([box.currentRow()] if coloured else [])
