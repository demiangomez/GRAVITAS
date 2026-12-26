"""Images of the user guide: runs the example network in the windows and saves them. No window is shown.

Usage: python docs/make_guide_images.py [EGM2008 grid]     (from the folder of the repository, with the test packages)
The grid is needed only when GRAVITAS has not stored it on this computer yet.
"""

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
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QDialog  # noqa: E402

from gravitas_adjust.app import make_application  # noqa: E402

OUT = ROOT / "docs" / "user_guide_images"
app = make_application()
sys.excepthook = sys.__excepthook__
os.environ.pop("GRAVITAS_NO_DOWNLOAD", None)  # the maps of the guide have relief

from gravitas_adjust.gui import common, main_window, notices  # noqa: E402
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


def picture(window, name):
    for _ in range(3):
        app.processEvents()
    window.grab().save(str(OUT / name))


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
    window = main_window.MainWindow()
    window.show()
    picture(window, "01_main_window_start.png")

    def describe(dialog):
        dialog.description.setText("GRAVITAS example network")
        dialog.findChild(main_window.QLabel).setText("Folder: /home/me/example_project")
        picture(dialog, "02_project_window.png")
        dialog.accept()

    scripts.append(describe)
    answers.give("Yes")
    window.open_folder(folder)
    window.show_folder("/home/me/example_project", "GRAVITAS example network")
    picture(window, "03_main_window_project_open.png")

    instruments = window.show_window(main_window.InstrumentsWindow)
    for path in sorted((EXAMPLE / "instruments").glob("*.txt")):
        answers.give(path.stem)
        press(instruments, "cmdNew")
        control(instruments, "txtCalibration").setPlainText(path.read_text())
        press(instruments, "cmdSave")
    instruments.fill("g101")
    instruments.window().statusBar().clearMessage()
    picture(instruments.window(), "04_instruments_window.png")
    instruments.window().close()

    lines = window.show_window(main_window.LineWindow)
    for number, name in enumerate(LINES + TABLET):
        answers.give(EXAMPLE / f"{name}.xlsx")
        if name in LINES:
            press(lines, "cmdLoad")
        else:
            shot = "06_tablet_line_selection.png" if name.endswith("nd01-nd04-2026-03-08") else None
            scripts.append(lambda dialog, shot=shot: tick_all(dialog, shot))
            press(lines, "cmdLoadFromTablet")
        if number == 0 or name.endswith("nd01-nd04-2026-03-08"):
            lines.instrument_list.setCurrentRow(0)
            lines.direction_list.setCurrentRow(0)
            lines.table.setCurrentCell(0, 0)
            shot = "05_line_window_excel_loaded.png" if number == 0 else "07_line_window_tablet_loaded.png"
            picture(lines.window(), shot)
        press(lines, "cmdSave")
        press(lines, "cmdNew")
    lines.window().close()

    answers.give(EXAMPLE / "station_coordinates_gnss.txt", "Update 60 stations")
    scripts.append(lambda dialog: press(dialog, "cmdChooseFile"))
    window.update_coordinates()
    notices.notices.tell(window, *answers.said[-1][1:])
    picture(window, "08_coordinates_updated.png")
    for toast in window.findChildren(notices.Toast):
        toast.close()
    notices.notices.read()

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
    picture(absolute.window(), "09_absolute_gravity_window.png")
    press(absolute, "cmdSave")
    absolute.window().close()

    adjust = window.show_window(main_window.AdjustWindow)
    wait_for_relief(adjust.map)
    press(adjust, "cmdAdjust")
    picture(adjust.window(), "10_adjust_window_after_adjust.png")
    answers.give(work / "loocv.csv")
    press(adjust, "cmdLoocv")
    shutil.copy(work / "loocv.png", OUT / "11_loocv_figure.png")
    print((work / "loocv.csv").read_text())
    print(*(adjust.stats_list.item(k).text() for k in range(adjust.stats_list.count())), sep="\n")

    def save(dialog):
        dialog.path.setText("/home/me/example_solution.txt")
        picture(dialog, "12_save_solution_window.png")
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
    print(*(compare.summary.item(k).text() for k in range(compare.summary.count())), sep="\n")
    picture(compare.window(), "13_compare_solutions_window.png")
    window.close_project_windows()


if __name__ == "__main__":
    main()
