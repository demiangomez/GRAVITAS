"""Look of the windows: one place for the colours, nothing cut off, and the large buttons of the main window."""

import re
from pathlib import Path

import pytest
from conftest import control, menu
from PySide6.QtCore import QPoint, QRectF
from PySide6.QtGui import QColor, QFontMetrics, QPainter, QPixmap, QRegion
from PySide6.QtWidgets import QApplication, QLabel, QPushButton, QToolButton, QWidget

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
    [(theme.TEXT, theme.BACKGROUND), (theme.SECONDARY, theme.CARD), (theme.CARD, theme.SCARLET),
     (theme.SCARLET, theme.CARD), (theme.SCARLET_DARK, theme.GREY_LIGHT), (theme.ERROR, theme.ALARM),
     (theme.TEXT, theme.CAUTION), (theme.TEXT, theme.GREY_LIGHT), (theme.GREY_DARK, theme.CARD),
     (theme.CARD, theme.SCARLET_DARK)],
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
    assert [t.text() for t in tasks if t.isEnabled()] == ["Compare\ntwo solutions"]
    assert main.numbers["lines"].value.text() == "–"
    assert main.open_folder(saved_example)
    assert all(t.isEnabled() for t in tasks)
    assert {k: c.value.text() for k, c in main.numbers.items()} == {
        "instruments": "3", "lines": "16", "stations": "60", "ag_stations": "5",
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
    assert w.cards["sigma_0"].value.text() == f"{w.result.sigma_0:.3f}" == "0.962"
    assert w.cards["chi2"].value.text() == "Passed" and w.cards["dof"].value.text() == "134"
    w.result.chi2_pass = False
    w.show_statistics(w.result)
    assert w.cards["chi2"].value.text() == "Not passed" and w.cards["chi2"].property("alarm") is True
    assert "mGal" in w.cards["residuals"].title.text()


def bar_and_arrow(content):
    """Middle of the white stem just above the arrow, and column of the tip of the arrow (the drawing is 128 wide)."""
    image = theme.svg_pixmap(content, 128, scale=8).toImage()
    is_mark = [[image.pixelColor(x, y).name().upper() == theme.GREY for x in range(320, 640)] for y in range(400, 800)]
    rows = [k for k, row in enumerate(is_mark) if sum(row) > 100]
    tip = [x for x, on in enumerate(is_mark[max(k for k, row in enumerate(is_mark) if any(row[100:300]))]) if on]
    above = [x for x in range(320, 640) if image.pixelColor(x, 400 + rows[0] - 6).name().upper() == "#FFFFFF"]
    return (above[0] + above[-1]) / 2 / 8, (320 + (tip[0] + tip[-1]) / 2) / 8


@pytest.mark.parametrize("name", ["logo.svg", "logo_small.svg", "logo_banner.svg"])
def test_bar_of_the_logo_ends_in_the_middle_of_the_arrow(qapp, name):
    stem, tip = bar_and_arrow((Path(gravitas_adjust.__file__).parent / "data" / name).read_bytes())
    assert abs(stem - tip) < 0.5


def test_logo_on_the_first_window(main, qapp):
    """Complete, and drawn again at the resolution of the screen instead of enlarging an image."""
    for name in ("logo", "wordmark"):
        drawing = control(main, name)
        assert drawing.isVisible() and drawing.drawing.isValid()
        size = drawing.size()
        assert drawing.parentWidget().rect().contains(drawing.geometry())
        sharp = QPixmap(4 * size)
        sharp.setDevicePixelRatio(4)
        sharp.fill(QColor(theme.SCARLET))
        drawing.render(sharp, QPoint(), QRegion(), QWidget.RenderFlag(0))
        direct = QPixmap(4 * size)
        direct.fill(QColor(theme.SCARLET))
        painter = QPainter(direct)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        drawing.drawing.render(painter, QRectF(direct.rect()))
        painter.end()
        shown, wanted = sharp.toImage(), direct.toImage()
        points = [(x, y) for x in range(0, shown.width(), 3) for y in range(0, shown.height(), 3)]
        different = sum(shown.pixel(x, y) != wanted.pixel(x, y) for x, y in points)
        assert different < 0.005 * len(points), (name, different, len(points))
    assert not qapp.windowIcon().isNull() and {s.width() for s in qapp.windowIcon().availableSizes()} >= {16, 32, 256}


def test_project_panel(main, saved_example):
    """The folder and the four numbers of the project are in one panel, without buttons of tasks."""
    label, panel = main.folder_label, control(main, "project_panel")
    assert label.text() == "Not set" and control(main, "openProject").text() == "Set working folder"
    assert all(panel.isAncestorOf(w) for w in (label, *main.numbers.values()))
    assert not panel.findChildren(QToolButton)
    assert main.open_folder(saved_example)
    folder = str(main.project.folder)
    assert label.text() == folder and label.toolTip() == f"{folder}\n{main.project.description}"
    captions = [w for w in panel.findChildren(QLabel) if w.property("role") == "caption"]
    assert len(captions) == 5 and len({(w.font().pointSizeF(), w.font().weight()) for w in captions}) == 1
    width = main.width()
    main.show_folder("/home/me/" + 40 * "long_folder/", "")
    for _ in range(5):  # the change goes up one layout at a time
        QApplication.processEvents()
    assert main.width() == width
    assert label.minimumSizeHint().width() > 2 * width  # it would not fit
    assert main.centralWidget().layout().totalMinimumSize().width() <= width


def test_buttons_are_apart_from_the_panel(main):
    """Only space between the panel and the buttons, more than between two rows of buttons; equal buttons."""
    def top(widget):
        return widget.mapTo(main, widget.rect().topLeft()).y()

    panel = control(main, "project_panel")
    first, below = control(main, "task_mnuAddInstrument"), control(main, "task_mnuAdjust")
    end = top(panel) + panel.height()
    assert not [w.text() for w in main.findChildren(QLabel) if w.isVisible() and end <= top(w) < top(first)]
    assert top(first) - end >= 1.5 * (top(below) - top(first) - first.height())


@pytest.mark.parametrize("pixels", [17, 30])  # 30: a computer with much wider letters
def test_buttons_fill_the_width_of_the_panel(main, pixels):
    main.centralWidget().setStyleSheet(f"QToolButton {{ font-size: {pixels}px; }}")
    for _ in range(5):
        QApplication.processEvents()

    def sides(widget):
        left = widget.mapTo(main, widget.rect().topLeft()).x()
        return left, left + widget.width()

    left, right = sides(control(main, "project_panel"))
    assert sides(control(main, "task_mnuAddInstrument"))[0] == left
    assert sides(control(main, "task_mnuAbsoluteGravity"))[1] == right


def test_main_button_of_a_message_is_scarlet(qapp):
    from PySide6.QtWidgets import QMessageBox

    from gravitas_adjust.gui.common import dialogs

    box = dialogs._box(QMessageBox.Icon.Information, None, "Title", "Text")
    box.show()
    QApplication.processEvents()
    made = box.button(QMessageBox.StandardButton.Ok)
    assert made.grab().toImage().pixelColor(12, made.height() // 2).name().upper() == theme.SCARLET
    box.close()


def test_texts_of_the_large_buttons_fit(main):
    """Two lines in every button (otherwise they are at different heights), with room at the sides."""
    from PySide6.QtGui import QFontInfo
    from PySide6.QtWidgets import QToolButton

    tasks = [b for b in main.findChildren(QToolButton) if b.objectName().startswith("task_")]
    assert len(tasks) == 8
    assert all(task.text().count("\n") == 1 for task in tasks)
    if not QFontInfo(tasks[0].font()).family():
        pytest.skip("Windows without a screen has no fonts: the widths are not the real ones (measured on a real screen)")
    for task in tasks:
        lines = task.text().split("\n")
        widest = max(task.fontMetrics().horizontalAdvance(line) for line in lines)
        assert widest + 24 <= task.width(), (task.text(), widest, task.width())
    assert max(t.width() for t in tasks) - min(t.width() for t in tasks) <= 1
