"""Images of the user guide: runs the example network in the windows and saves them. No window is shown.

Usage: python docs/make_guide_images.py [EGM2008 grid]     (from the folder of the repository, with the test packages)
The grid is needed only when GRAVITAS has not stored it on this computer yet.

The red numbers of an image are the numbers of its list in USER_GUIDE.md. Each one is drawn on a control of the window,
found by its name, so it cannot point to another place. marks.json keeps the text of the control of each number, for the
check of the guide (tools/check_user_guide.py).
"""

import json
import os
import shutil
import sys
import tempfile
from pathlib import Path

os.environ["QT_QPA_PLATFORM"] = "offscreen"
os.environ["QT_SCALE_FACTOR"] = "2"  # sharp images: two pixels per point
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tests"))

from conftest import EXAMPLE, LINES, TABLET, Answers, control, press  # noqa: E402
from PySide6.QtCore import QPoint, QRectF, Qt  # noqa: E402
from PySide6.QtGui import QColor, QPainter, QPen  # noqa: E402
from PySide6.QtWidgets import (  # noqa: E402
    QAbstractButton,
    QCheckBox,
    QComboBox,
    QDialog,
    QLineEdit,
    QListWidget,
    QPlainTextEdit,
    QTableWidget,
    QWidget,
)

from gravitas_adjust.app import make_application  # noqa: E402

VERSION = "2.0.0"  # in the picture of the main window; the check of the guide compares it with the cover
OUT = Path(os.environ.get("GUIDE_IMAGES", ROOT / "docs" / "user_guide_images"))
app = make_application()
sys.excepthook = sys.__excepthook__
os.environ.pop("GRAVITAS_NO_DOWNLOAD", None)  # the maps of the guide have relief

from gravitas_adjust.gui import common, main_window, stations, statistics, theme  # noqa: E402
from gravitas_adjust.io import settings  # noqa: E402

answers = Answers()
for name in ("tell", "info", "warning", "error", "question", "open_file", "open_files",
             "save_file", "folder", "text", "choose"):
    setattr(common.dialogs, name, getattr(answers, name))
scripts = []


def run(dialog):
    dialog.show()
    scripts.pop(0)(dialog)
    return dialog.result()


QDialog.exec = run


marks_of = {}


def place(widget, corner):
    """Centre of the number of a control, where it does not cover a text."""
    if isinstance(widget, QCheckBox):
        return corner.x() + widget.sizeHint().width() + 14, corner.y() + widget.height() / 2
    if isinstance(widget, (QListWidget, QTableWidget, QPlainTextEdit)):
        return corner.x() + widget.width() - 34, corner.y() + min(widget.height() / 2, 22)
    if isinstance(widget, QLineEdit):
        return corner.x() + widget.width() - 4, corner.y() + 4
    if isinstance(widget, QComboBox):
        return corner.x() + widget.width() - 44, corner.y() + widget.height() / 2
    return corner.x(), corner.y() - 1  # buttons, cards and graphs: the corner


def words(widget) -> str:
    """Text of a button or a check box; empty for the other controls, which have no text of their own."""
    return widget.text().replace("\n", " ") if isinstance(widget, QAbstractButton) else ""


def picture(window, name, marks=()):
    """marks: names of controls, or widgets, in the order of their numbers."""
    for _ in range(3):
        app.processEvents()
    image = window.grab()
    painter = QPainter(image)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    size = min(max(window.width() / 900, 1), 1.15)  # a wide window is printed smaller
    painter.setFont(theme.ui_font(12 * size))
    for number, mark in enumerate(marks, start=1):
        widget = mark if isinstance(mark, QWidget) else control(window, mark)
        assert widget.isVisible(), f"{name}: {mark} is not visible"
        x, y = place(widget, widget.mapTo(window, QPoint(0, 0)))
        r = 11 * size
        circle = QRectF(max(x, r + 1) - r, max(y, r + 1) - r, 2 * r, 2 * r)
        painter.setPen(QPen(QColor("white"), 2))
        painter.setBrush(QColor(theme.SCARLET_DARK))
        painter.drawEllipse(circle)
        painter.drawText(circle, Qt.AlignmentFlag.AlignCenter, str(number))
    painter.end()
    image.save(str(OUT / name))
    marks_of[name] = [words(mark if isinstance(mark, QWidget) else control(window, mark)) for mark in marks]


def wait_for_relief(view):
    from time import monotonic, sleep

    end = monotonic() + 200  # the first time the elevations come from the internet
    while view.relief_source is None and monotonic() < end:
        app.processEvents()
        sleep(0.05)
    if view.relief_source in (None, "none"):
        raise SystemExit("The map has no relief: check the internet connection and run it again.")


def tick_all(dialog, name=None):
    for row in range(dialog.table.rowCount()):
        dialog.table.item(row, 7).setCheckState(Qt.CheckState.Checked)
    if name:
        dialog.resize(dialog.width(), 260)
        picture(dialog, name)
    press(dialog, "LoadButton")


def main():
    if len(sys.argv) > 1:
        settings.geoid_path = lambda: Path(sys.argv[1])
    if settings.geoid_path() is None:
        raise SystemExit("The EGM2008 grid is not on this computer: give its path.")
    OUT.mkdir(exist_ok=True)
    work = Path(tempfile.mkdtemp())
    folder = work / "example_project"
    folder.mkdir()
    main_window.__version__ = VERSION  # used from the source code the program has no version
    window = main_window.MainWindow()
    window.show()

    def describe(dialog):
        dialog.description.setText("GRAVITAS example network")
        dialog.findChild(main_window.QLabel).setText("Folder: /home/me/example_project")
        picture(dialog, "02_project_window.png")
        dialog.accept()

    scripts.append(describe)
    answers.give("Yes")
    window.open_folder(folder)
    window.show_folder("/home/me/example_project", "GRAVITAS example network")

    instruments = window.show_window(main_window.InstrumentsWindow)
    for path in sorted((EXAMPLE / "instruments").glob("*.txt")):
        answers.give(path.stem)
        press(instruments, "cmdNew")
        control(instruments, "txtCalibration").setPlainText(path.read_text())
        press(instruments, "cmdSave")
    instruments.fill("g101")
    instruments.window().statusBar().clearMessage()
    instruments.window().resize(620, 380)
    picture(
        instruments.window(), "03_gravimeters_window.png",
        ["cmdNew", "dropInstruments", "txtCalibration", "cmdSave"],
    )
    instruments.window().close()

    lines = window.show_window(main_window.LineWindow)
    for number, name in enumerate(LINES + TABLET):
        answers.give(EXAMPLE / f"{name}.xlsx")
        if name in LINES:
            press(lines, "cmdLoad")
        else:
            shot = "05_tablet_lines_window.png" if name.endswith("nd01-nd04-2026-03-08") else None
            scripts.append(lambda dialog, shot=shot: tick_all(dialog, shot))
            press(lines, "cmdLoadFromTablet")
        if number == 0:
            lines.instrument_list.setCurrentRow(0)
            lines.direction_list.setCurrentRow(0)
            lines.table.setCurrentCell(0, 0)
            picture(
                lines.window(), "04_gravity_line_window.png",
                ["cmdLoad", "cmdLoadFromTablet", "dropInstruments", "dropDirections", "tblObs",
                 "axPlot", "cmdSave", "cmdNew"],
            )
        press(lines, "cmdSave")
        press(lines, "cmdNew")
    lines.window().close()

    answers.give(EXAMPLE / "station_coordinates_gnss.txt", "Update 60 stations")
    scripts.append(
        lambda dialog: (picture(dialog, "06_station_coordinates_window.png"), press(dialog, "cmdChooseFile"))
    )
    window.update_coordinates()
    absolute = window.show_window(main_window.AbsoluteWindow)
    wait_for_relief(absolute.map)
    for row in (EXAMPLE / "absolute_gravity_stations.csv").read_text().splitlines()[1:]:
        name, gravity, uncertainty = row.split(",")
        absolute.station_list.setCurrentItem(absolute.station_list.findItems(name, Qt.MatchFlag.MatchExactly)[0])
        press(absolute, "cmdAdd")
        absolute.gravity.setText(f"{float(gravity):.3f}")
        absolute.uncertainty.setText(uncertainty)
        press(absolute, "cmdSaveValue")
    absolute.window().statusBar().clearMessage()
    picture(
        absolute.window(), "07_absolute_gravity_window.png",
        ["lstAllBench", "cmdAdd", "txtAbsGrav", "cmdSaveValue", "cmdSave"],
    )
    press(absolute, "cmdSave")
    absolute.window().close()

    adjust = window.show_window(main_window.AdjustWindow)
    wait_for_relief(adjust.map)
    press(adjust, "cmdAdjust")
    picture(
        adjust.window(), "08_network_adjustment_window.png",
        ["cmdAdjust", adjust.cards["sigma_0"], adjust.map, "lstOutliers", "cmdLoocv", "cmdOutput"],
    )
    answers.give(work / "loocv.csv")
    press(adjust, "cmdLoocv")
    shutil.copy(work / "loocv.png", OUT / "09_loocv_figure.png")
    print((work / "loocv.csv").read_text())
    print(*(adjust.stats_list.item(k).text() for k in range(adjust.stats_list.count())), sep="\n")

    def save(dialog):
        dialog.path.setText("/home/me/example_solution.txt")
        picture(dialog, "10_save_solution_window.png", ["cmdSelect", "chkSigmaRemove", "chkNoGRemove", "cmdSave"])
        dialog.path.setText(str(work / "example_solution.txt"))
        press(dialog, "cmdSave")

    scripts.append(save)
    press(adjust, "cmdOutput")
    shutil.copytree(EXAMPLE, work / "gravitas_example")
    os.chdir(work)  # the window shows the names of the files without the folders of this computer
    compare = window.show_window(main_window.CompareWindow)
    compare.old.setText("gravitas_example/expected_solution.txt")
    compare.new.setText("example_solution.txt")
    press(compare, "cmdCompare")
    compare.window().resize(900, 400)
    print(*(compare.summary.item(k).text() for k in range(compare.summary.count())), sep="\n")
    picture(compare.window(), "13_compare_solutions_window.png", ["txtOld", "txtNew", "cmdCompare", "lstSummary"])
    wrong = [text for kind, title, text in answers.said if kind == "error"]
    if wrong:  # a grid that was not complete gave an empty image 13 (2026-12-28)
        raise SystemExit("THE IMAGES ARE NOT GOOD, the program said: " + " / ".join(wrong))
    compare.window().close()

    lines = window.show_window(statistics.StatisticsWindow)
    wait_for_relief(lines.map)
    picture(
        lines.window(), "11_line_statistics_window.png",
        ["lstLines", "cmdPlot", "lstInstruments", "lstBenchmarks", "cmdSave"],
    )
    lines.window().close()

    benchmarks = stations.StationsDialog(window.project, parent=window)
    benchmarks.show()
    benchmarks.list.setCurrentRow(0)
    picture(benchmarks, "12_benchmarks_window.png", ["txtSearch", "txtLat", "cmdPPP", "cmdSelect"])
    benchmarks.reject()

    window.show_numbers()
    window.show_folder("/home/me/example_project", "GRAVITAS example network")
    window.raise_()
    picture(
        window, "01_main_window.png",
        ["openProject", *("task_" + tag for tag in
                        ("mnuAddInstrument", "mnuGravityLine", "mnuUpdateCoordinates", "mnuAbsoluteGravity", "mnuAdjust"))],
    )
    shown = [w.text() for w in window.findChildren(main_window.QLabel) if w.text().startswith("Version ")]
    marks_of["version"] = shown  # read in the window
    (OUT / "marks.json").write_text(json.dumps(dict(sorted(marks_of.items())), indent=1) + "\n")
    window.close_project_windows()


if __name__ == "__main__":
    main()
