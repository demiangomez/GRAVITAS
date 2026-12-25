"""Look of the windows: one place for the colours, nothing cut off, and the large buttons of the main window."""

import re
from pathlib import Path

import pytest
from conftest import control, menu
from PySide6.QtGui import QColor, QFontMetrics
from PySide6.QtWidgets import QApplication, QPushButton, QToolButton

import gravitas_adjust
from gravitas_adjust.gui import theme
from gravitas_adjust.gui.absolute import AbsoluteWindow
from gravitas_adjust.gui.adjust import AdjustWindow
from gravitas_adjust.gui.compare import CompareWindow
from gravitas_adjust.gui.instruments import InstrumentsWindow
from gravitas_adjust.gui.line_window import LineWindow
from gravitas_adjust.gui.statistics import StatisticsWindow

WINDOWS = (AbsoluteWindow, AdjustWindow, CompareWindow, InstrumentsWindow, LineWindow, StatisticsWindow)


def test_colours_only_in_the_theme():
    """The figure of the LOOCV has its own two colours, those of the papers."""
    found = {}
    for path in (Path(gravitas_adjust.__file__).parent / "gui").glob("*.py"):
        if path.name != "theme.py":
            colours = re.findall(r"#[0-9A-Fa-f]{6}\b", path.read_text(encoding="utf-8"))
            if colours:
                found[path.name] = colours
    assert found == {"plots.py": ["#00aeeb", "#facc12"]}


def test_light_also_with_dark_computer(qapp):
    assert qapp.palette().window().color() == QColor(theme.BACKGROUND)
    assert qapp.palette().text().color() == QColor(theme.TEXT)


def contrast(one, other):
    def light(colour):
        parts = [int(colour[k:k + 2], 16) / 255 for k in (1, 3, 5)]
        parts = [v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4 for v in parts]
        return 0.2126 * parts[0] + 0.7152 * parts[1] + 0.0722 * parts[2]

    high, low = sorted((light(one), light(other)), reverse=True)
    return (high + 0.05) / (low + 0.05)


@pytest.mark.parametrize(
    "text, behind",
    [(theme.TEXT, theme.BACKGROUND), (theme.SECONDARY, theme.CARD), (theme.CARD, theme.BLUE), (theme.COBALT, theme.CARD),
     (theme.COBALT, theme.ICE), (theme.ERROR, theme.ALARM), (theme.TEXT, theme.CAUTION), (theme.DEEP, theme.ICE)],
)
def test_text_can_be_read(text, behind):
    assert contrast(text, behind) >= 4.5  # WCAG 2, level AA, normal text


@pytest.mark.parametrize("kind", WINDOWS)
def test_no_button_is_cut_off(example, kind):
    window = example.show_window(kind).window()
    QApplication.processEvents()
    for made in window.findChildren(QPushButton):
        if made.isVisible():
            needed = QFontMetrics(made.font()).horizontalAdvance(made.text())
            assert made.width() >= needed + 16, f"{made.objectName()}: {made.text()}"


@pytest.mark.parametrize("points", [10, 24])  # 24: a computer with much wider letters
def test_line_table_headers_are_complete(example, answers, points):
    from gravitas_adjust.gui.line_window import ACTIVE

    w = example.show_window(LineWindow)
    w.set_line(example.project.lines[0].deep_copy(), True)
    w.instrument_list.setCurrentRow(0)
    w.direction_list.setCurrentRow(0)
    QApplication.processEvents()
    header = w.table.horizontalHeader()
    w.table.setStyleSheet(f"QHeaderView::section {{ font-size: {points}pt; }}")
    header.setFont(theme.ui_font(points))
    QApplication.processEvents()
    for column in range(ACTIVE + 1):
        needed = QFontMetrics(header.font()).horizontalAdvance(w.table.horizontalHeaderItem(column).text())
        assert header.sectionSize(column) >= needed, w.table.horizontalHeaderItem(column).text()


def test_large_buttons(main, saved_example):
    tasks = [t for t in main.findChildren(QToolButton) if t.objectName().startswith("task_")]
    assert len(tasks) == 8
    assert [t.text() for t in tasks if t.isEnabled()] == ["Compare two solutions"]
    assert main.numbers["lines"].value.text() == "–"
    assert main.open_folder(saved_example)
    assert all(t.isEnabled() for t in tasks)
    assert {k: c.value.text() for k, c in main.numbers.items()} == {
        "instruments": "3", "lines": "8", "stations": "31", "ag_stations": "3",
    }
    for tag, kind in (("mnuAdjust", AdjustWindow), ("mnuGravityLine", LineWindow), ("cmdLineStats", StatisticsWindow)):
        control(main, f"task_{tag}").click()
        assert type(main.windows[-1].content) is kind
        opened = len(main.windows)
        menu(main, tag)  # the menu does the same: the window is already open
        assert len(main.windows) == opened


def test_result_cards(example):
    from conftest import press

    w = example.show_window(AdjustWindow)
    assert {c.value.text() for c in w.cards.values()} == {"–"}
    press(w, "cmdAdjust")
    assert w.cards["sigma_0"].value.text() == f"{w.result.sigma_0:.3f}" == "1.128"
    assert w.cards["chi2"].value.text() == "Passed" and w.cards["dof"].value.text() == "68"
    w.result.chi2_pass = False
    w.show_statistics(w.result)
    assert w.cards["chi2"].value.text() == "Not passed" and w.cards["chi2"].property("alarm") is True
    assert "mGal" in w.cards["residuals"].title.text()


def test_logo_on_the_first_window(main, qapp):
    label = control(main, "logo")
    assert label.isVisible() and not label.pixmap().isNull()
    assert label.width() >= 64 and label.height() >= 64  # complete
    image = label.pixmap().toImage()
    seen = {image.pixelColor(x, y).name().upper() for x in range(0, 128, 2) for y in range(0, 128, 2)}
    assert {theme.COBALT, "#FFFFFF", "#7DD3FC"} <= seen
    assert not qapp.windowIcon().isNull() and {s.width() for s in qapp.windowIcon().availableSizes()} >= {16, 32, 256}


def test_main_button_of_a_message_is_blue(qapp):
    from PySide6.QtWidgets import QMessageBox

    from gravitas_adjust.gui.common import dialogs

    box = dialogs._box(QMessageBox.Icon.Information, None, "Title", "Text")
    box.show()
    QApplication.processEvents()
    made = box.button(QMessageBox.StandardButton.Ok)
    assert made.grab().toImage().pixelColor(12, made.height() // 2).name().upper() == theme.BLUE
    box.close()
