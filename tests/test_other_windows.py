"""Stations, gravimeters, absolute gravity, statistics, adjustment, comparison and the menus."""

import copy
import shutil
import zipfile

import numpy as np
import pytest
import xlrd
from conftest import EXAMPLE, control, menu, press
from PySide6.QtWidgets import QApplication, QLabel, QTableWidget

from gravitas_adjust.core.station import find_station
from gravitas_adjust.gui import common
from gravitas_adjust.gui.absolute import AbsoluteWindow
from gravitas_adjust.gui.adjust import AdjustWindow
from gravitas_adjust.gui.compare import CompareWindow
from gravitas_adjust.gui.instruments import InstrumentsWindow
from gravitas_adjust.gui.line_window import LineWindow
from gravitas_adjust.gui.map_view import project
from gravitas_adjust.gui.statistics import StatisticsWindow
from gravitas_adjust.io.project import Project


def ppp_file(path, height="249.8920", mode="STATIC"):
    path.write_text(
        f"MKR test\nMOD {mode}\n"
        "POS CRD  SYST        EPOCH          A_PRIORI         ESTIMATED       DIFF SIGMA(95%) CORRELATIONS\n"
        "POS   X IGS20 26:082:55680       559907.0000       559907.0664     0.0664     0.0196  1.0000\n"
        "POS   Y IGS20 26:082:55680     -4839135.0000     -4839135.3761    -0.3761     0.0237 -0.0740  1.0000\n"
        "POS   Z IGS20 26:082:55680      4103608.0000      4103608.9281     0.9281     0.0092  0.3486 -0.5505  1.0000\n"
        "POS LAT IGS20 26:082:55680    40 18  0.00000    40 18  0.00000    -4.8961     0.0072  1.0000\n"
        "POS LON IGS20 26:082:55680   -83 24  0.00000   -83 24  0.00000     0.9753     0.0195  0.2052  1.0000\n"
        f"POS HGT IGS20 26:082:55680          250.0000          {height}    -0.1080     0.0245  0.1743 -0.0319  1.0000\n"
    )
    return path


def test_stations(example, answers, dialog_script, tmp_path):
    def edit(d):
        d.fill("nd02")
        box = control(d, "txtHeight")
        box.selectAll()
        box.insert("300")
        box.editingFinished.emit()
        assert d.station().height == 300
        control(d, "txtLat").selectAll()
        control(d, "txtLat").insert("95")
        control(d, "txtLat").editingFinished.emit()
        assert "Nothing was changed" in answers.last("error", "Coordinates not changed")
        assert abs(d.station().lat - 40.3) < 1e-6
        x = d.station().x
        control(d, "txtX").selectAll()
        control(d, "txtX").insert("60211935")
        control(d, "txtX").editingFinished.emit()
        answers.last("error", "Coordinates not changed")
        assert d.station().x == x
        answers.give("nd02")
        press(d, "cmdNew")
        answers.last("warning", "New Benchmark")
        answers.give("NEW1")
        press(d, "cmdNew")
        assert d.name() == "new1"
        answers.give(ppp_file(tmp_path / "bad.sum", height="260.0000"))
        press(d, "cmdPPP")
        assert "does not agree with its X, Y, Z" in answers.last("error", "Coordinates not changed")
        answers.give(ppp_file(tmp_path / "moving.sum", mode="KINEMATIC"))
        press(d, "cmdPPP")
        assert "kinematic" in answers.last("error", "Coordinates not changed")
        answers.give(ppp_file(tmp_path / "good.sum"), "Use them")
        press(d, "cmdPPP")
        assert abs(d.station().height - 249.892) < 1e-3 and abs(d.station().lat - 40.3) < 1e-7
        d.fill("sy01")
        press(d, "cmdDeleteBenckmark")
        assert "in use in gravity line nd01-nd02" in answers.last("info", "Benchmark in use")
        press(d, "cmdSelect")

    dialog_script.append(edit)
    menu(example, "mnuAddEditRemoveBenchmark")
    project = Project.open(example.project.folder)
    heights = {s.name: s.height for s in project.stations}
    assert heights["nd02"] == pytest.approx(300) and heights["new1"] == pytest.approx(249.892, abs=1e-3)
    in_lines = [s.height for line in project.lines for s in line.stations if s.name == "nd02"]
    assert in_lines and np.allclose(in_lines, 300)

    dialog_script.append(lambda d: (d.fill("new1"), press(d, "cmdDeleteBenckmark"), press(d, "cmdSelect")))
    menu(example, "mnuAddEditRemoveBenchmark")
    assert "new1" not in {s.name for s in Project.open(example.project.folder).stations}


def test_stations_search(example, dialog_script):
    def look(d):
        control(d, "txtSearch").textEdited.emit("sy1")
        assert d.name() == "sy10"
        d.reject()

    dialog_script.append(look)
    menu(example, "mnuAddEditRemoveBenchmark")


def test_instruments(example, answers):
    w = example.show_window(InstrumentsWindow)
    answers.give("G 1")
    press(w, "cmdNew")
    answers.last("error", "Instrument not created")
    answers.give("G101")
    press(w, "cmdNew")
    assert "already exists" in answers.last("error", "Instrument not created")
    answers.give("G200")
    press(w, "cmdNew")
    box = control(w, "txtCalibration")
    assert box.toPlainText() == ""
    for text, reason in (("", "empty"), ("0 1 a", "a is not a number"), ("0 100", "at least 3"), ("0 100 99", "increase")):
        box.setPlainText(text)
        press(w, "cmdSave")
        assert reason in answers.last("error", "Calibration not saved")
    box.setPlainText("0, 100, 200")
    press(w, "cmdSave")
    assert list(Project.open(example.project.folder).instruments["g200"]) == [0, 100, 200]
    answers.give("Remove")
    press(w, "cmdRemove")
    assert "g200" not in Project.open(example.project.folder).instruments
    w.fill("g101")
    press(w, "cmdRemove")
    assert "nd01-nd02" in answers.last("error", "Gravimeter in use")


def test_absolute(example, answers):
    w = example.show_window(AbsoluteWindow)
    w.ag_list.setCurrentRow(0)
    for gravity, uncertainty, reason in (("9.8", "0.01", "Absolute gravity"), ("980000", "0", "Uncertainty")):
        control(w, "txtAbsGrav").setText(gravity)
        control(w, "txtUncert").setText(uncertainty)
        press(w, "cmdSaveValue")
        assert reason in answers.last("warning", "Values not changed")
    w.show_values()
    press(w, "cmdRemove")
    assert sorted(w.values) == ["nd03", "nd05", "nd08", "nd10"]
    w.station_list.setCurrentRow(1)
    press(w, "cmdAdd")
    press(w, "cmdSave")
    assert "no absolute gravity value or uncertainty yet" in answers.last("warning", "Saved")
    assert {s.name for s in Project.open(example.project.folder).ag_stations} == {"nd02", "nd03", "nd05", "nd08", "nd10"}
    press(w, "cmdSelectMap")
    station = find_station(example.project.stations, "nd04")
    x, y = (float(v) for v in project(station.lat, station.lon))
    click(w.map, x, y)
    assert w.station_list.currentItem().text() == "nd04"


def click(view, x, y):
    """A click on the map at map coordinates, through the canvas."""
    from matplotlib.backend_bases import MouseEvent

    view.canvas.draw()
    px, py = view.ax.transData.transform((x, y))
    view.canvas.callbacks.process("button_press_event", MouseEvent("button_press_event", view.canvas, px, py, 1))


def test_statistics(example, answers):
    w = example.show_window(StatisticsWindow)
    answers.give("nope")
    press(w, w_find(w))
    answers.last("warning", "Find benchmark")
    answers.give("sy25")
    press(w, w_find(w))
    assert w.line_list.currentItem().text() == "nd03-sy25"
    w.instrument_list.setCurrentRow(0)
    w.station_list.setCurrentRow(1)
    w.toggle_station()
    row = w.line_list.currentRow()
    assert not w.lines[row].status[0, 1] and example.project.lines[row].status[0, 1]
    w.instrument_list.setCurrentRow(1)
    w.toggle_instrument()
    assert not w.lines[row].status[1].any()
    w.plot(row, True)
    w.plot_network()
    w.zoom()
    w.save()
    status = Project.open(example.project.folder).lines[row].status
    assert not status[0, 1] and not status[1].any() and status[2].all()


def w_find(w):
    from PySide6.QtWidgets import QPushButton

    return next(b.objectName() for b in w.findChildren(QPushButton) if b.text().startswith("Find"))


def test_adjust(example, answers, dialog_script, tmp_path, qtbot):
    w = example.show_window(AdjustWindow)
    for tag, title in (("cmdView", "No solution"), ("cmdOutput", "Nothing to save")):
        press(w, tag)
        answers.last("error", title)
    press(w, "cmdAdjust")
    all_lines = w.result.gravity.copy()
    press(w, "cmdView")
    table = w.solution_window.table
    assert table.rowCount() == 60 and table.item(0, 0).text() == "nd01"
    w.solution_window.sort.setCurrentIndex(1)
    sigmas = [float(table.item(k, 5).text()) for k in range(60)]
    assert sigmas == sorted(sigmas, reverse=True)
    w.toggle_line(5)  # nd03-sy25, a branch: its stations are not tied
    press(w, "cmdAdjust")
    assert "left out" in w.warnings_box.text() or len(w.result.stations) < 60
    w.toggle_line(5)
    press(w, "cmdAdjust")
    assert np.array_equal(w.result.gravity, all_lines)
    qtbot.wait(50)  # the old residuals window is deleted now, and the new one must stay
    assert w.residuals_window is not None and w.residuals_window.isVisible()
    press(w, "cmdToggle")
    press(w, "cmdAdjust")
    answers.last("error", "Adjustment not run")
    assert w.result is None
    press(w, "cmdToggle")
    for row in range(5):
        w.toggle_ag(row)
    press(w, "cmdAdjust")
    answers.last("error", "Adjustment not run")
    for row in range(5):
        w.toggle_ag(row)
    answers.give(tmp_path / "loocv.csv")
    press(w, "cmdLoocv")
    assert len((tmp_path / "loocv.csv").read_text().splitlines()) == 6 and (tmp_path / "loocv.png").stat().st_size > 1e4

    press(w, "cmdAdjust")

    def save(d):
        press(d, "cmdSave")
        assert answers.last("warning") == "Select a file before saving!"
        answers.give(tmp_path / "solution.txt")
        press(d, "cmdSelect")
        control(d, "txtSigmaMax").setText("-1")
        press(d, "cmdSave")
        assert "positive number" in answers.last("error", "Output not saved")
        control(d, "txtSigmaMax").setText("1")
        answers.give("Cancel")
        press(d, "cmdSave")  # the geoid grid is not on this computer
        answers.last("question", "Geoid model needed")
        press(d, "pushbutton3")
        assert (tmp_path / "solution.txt.kml").read_text().count("<Placemark>") == 60
        d.reject()

    dialog_script.append(save)
    press(w, "cmdOutput")


def test_compare(example, answers, tmp_path):
    w = example.show_window(CompareWindow)
    press(w, "cmdCompare")
    answers.last("error", "Compare solutions")
    old = EXAMPLE / "expected_solution.txt"
    new = tmp_path / "new.txt"
    new.write_text(old.read_text().replace("980129.021", "980130.021"))
    answers.give(old)
    press(w, "cmdBrowseOld")
    answers.give(new)
    press(w, "cmdBrowseNew")
    press(w, "cmdCompare")
    differences = {c.station: c for c in w.comparison.common}
    assert len(differences) == 60
    press(w, "cmdFigures")
    assert w.figures
    answers.give(tmp_path / "table.csv")
    press(w, "cmdSave")
    rows = (tmp_path / "table.csv").read_text().splitlines()
    assert len(rows) == 61 and any("nd02" in r and "-1.0" in r for r in rows)


def test_menus(example, answers, tmp_path):
    answers.give("g101")
    menu(example, "mnuInstStatistics")
    assert example.figures[-1].figure.axes[0].get_title().startswith("Standard deviation:")
    answers.give("g101")
    menu(example, "mnuInstDrifts")
    assert example.figures[-1].figure.axes[0].get_title().endswith("mGal/h")
    answers.give(tmp_path / "tablet.xls")
    menu(example, "mnuExportDatabase")
    book = xlrd.open_workbook(tmp_path / "tablet.xls")
    assert book.sheet_names() == ["Sheet1", "g101", "g102", "g103"]
    assert book.sheet_by_index(0).nrows == 61 and book.sheet_by_index(1).nrows == 71
    menu(example, "mnuZeroHeight")
    assert "There are 0 stations" in answers.last("info", "No file written")
    example.project.stations[0].height = 0.0  # a real height of zero is a height
    menu(example, "mnuZeroHeight")
    assert "There are 0 stations" in answers.last("info", "No file written")
    example.project.stations[0].has_height = False
    answers.give(tmp_path / "zero.kmz")
    menu(example, "mnuZeroHeight")
    assert zipfile.ZipFile(tmp_path / "zero.kmz").read("doc.kml").count(b"<Placemark>") == 1
    answers.give(tmp_path / "lines.kml")
    menu(example, "mnuRejected")
    assert "0 rejected and 16 good gravity lines" in answers.last("notice", "KML export")
    answers.give(tmp_path / "no_such_folder" / "x.xls")
    menu(example, "mnuExportDatabase")
    answers.last("error", "File not written")


def test_empty_project(main, answers, dialog_script, tmp_path):
    menu(main, "mnuUpdateCoordinates")
    assert "Open a project first" in answers.last("error", "Update coordinates")
    dialog_script.append(lambda d: d.reject())
    answers.give(tmp_path, "Yes")
    menu(main, "mnuSetWorkingFolder")
    answers.last("warning", "No project")
    assert main.project is None and not list(tmp_path.iterdir())
    dialog_script.append(lambda d: d.accept())
    answers.give("Yes")
    assert main.open_folder(tmp_path)
    for tag, title in (("mnuAdjust", "No gravity lines"), ("cmdLineStats", "No gravity lines"),
                       ("mnuExportDatabase", "No stations"),
                       ("mnuInstDrifts", "No gravimeter calibrations"), ("mnuAbsoluteGravity", "No stations"),
                       ("mnuUpdateCoordinates", "No stations")):
        menu(main, tag)
        assert answers.said[-1][1] == title


def test_damaged_project(main, answers, saved_example, tmp_path):
    folder = tmp_path / "project"
    shutil.copytree(saved_example, folder, ignore=shutil.ignore_patterns("backup"))
    line = sorted((folder / "lines").iterdir())[0]
    line.write_text(line.read_text()[:200])
    assert not main.open_folder(folder)
    assert line.name in answers.last("error", "Damaged project files")
    assert main.project is None


def test_project_change_closes_windows(example, saved_example):
    example.show_window(AdjustWindow)
    first = example.project
    assert example.open_folder(first.folder)
    assert not example.windows and example.project is not first


def test_map_without_relief(example, answers, monkeypatch):
    from gravitas_adjust.gui.map_view import MapView

    w = example.show_window(AbsoluteWindow)
    monkeypatch.setenv("GRAVITAS_NO_DOWNLOAD", "0")
    monkeypatch.setattr(MapView, "no_relief_told", False)
    for _ in range(2):
        w.map._draw_relief((None, None, None, "none"))
    assert [s[1] for s in answers.said] == ["No relief on the map"]


def test_coordinates_out_of_range():
    from gravitas_adjust.core.errors import GravitasError
    from gravitas_adjust.core.geoid import undulations
    from gravitas_adjust.core.station import Station

    bad = Station.from_coordinates("ab01", 0.0, 0.0, 0.0)
    bad.lat = float("nan")
    with pytest.raises(GravitasError, match="out of range for: ab01"):
        undulations(None, [bad])


def test_example_folder(tmp_path, capsys):
    from gravitas_adjust.app import copy_example

    assert copy_example(tmp_path / "new") == 0 and (tmp_path / "new" / "expected_solution.txt").is_file()
    assert copy_example(tmp_path / "new") == 1 and "already exists" in capsys.readouterr().out


def test_initial_states(example, dialog_script):
    """The boxes and buttons start as in the .fig files of MATLAB."""
    from gravitas_adjust.gui.line_window import LineWindow
    from gravitas_adjust.gui.stations import StationsDialog

    def states(window, tags):
        return {tag: control(window, tag).isChecked() for tag in tags}

    removes = {"chkZeroHRemove": True, "chkNoGRemove": True}
    adjust = example.show_window(AdjustWindow)
    press(adjust, "cmdAdjust")
    press(adjust, "cmdView")
    assert states(adjust.solution_window, removes) == removes
    expected = removes | {"optAlphabetically": True, "optUncertainty": False, "chkSigmaRemove": True}

    def look(d):
        assert states(d, expected) == expected and control(d, "txtSigmaMax").text() == "1"
        d.reject()

    dialog_script.append(look)
    press(adjust, "cmdOutput")
    expected_line = {"optDeltas": True, "optRaw": False, "optLineTimes": False, "chkBothDirs": True}
    assert states(example.show_window(LineWindow), expected_line) == expected_line
    expected_statistics = {"optDeltas": True, "optTime": False, "optCompare": False}
    assert states(example.show_window(StatisticsWindow), expected_statistics) == expected_statistics
    chooser = StationsDialog(example.project, near=(40.3, -83.4))
    assert not control(chooser, "chkHide").isChecked() and chooser.name() == "nd01"
    control(chooser, "chkHide").setChecked(True)
    assert chooser.list.item(0).text() == "nd01 (0 km)"


def test_two_maps_one_download(monkeypatch, tmp_path):
    """Two windows opened together share one download, and a slow server is not an error."""
    import threading
    import time

    import numpy as np

    from gravitas_adjust.io import topography as module

    asked = []

    def slow(url, variable, file):
        asked.append(url)
        time.sleep(0.3)
        file.parent.mkdir(parents=True, exist_ok=True)
        np.savez(file, elevation=np.ones((2, 2)), lon=np.arange(2.0), lat=np.arange(2.0))

    monkeypatch.setenv("GRAVITAS_DATA", str(tmp_path))
    monkeypatch.setenv("GRAVITAS_NO_DOWNLOAD", "0")
    monkeypatch.setattr(module, "_download", slow)
    answers = []
    threads = [
        threading.Thread(target=lambda: answers.append(module.topography((-83.7, -82.3), (39.7, 40.4)))) for _ in range(2)
    ]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    assert len(asked) == 1 and [a[3] for a in answers] == ["SRTM15+", "SRTM15+"]
    assert module.PATIENCE >= 120


def test_elevation_bar_fits(example):
    """The numbers and the title of the elevation bar are inside the map window (they were cut off once)."""
    import numpy as np

    w = example.show_window(AbsoluteWindow)
    lon, lat = np.linspace(-83.8, -82.2, 30), np.linspace(39.6, 40.5, 30)
    for size in ((700, 500), (1300, 600), (600, 900)):
        w.window().resize(*size)
        w.map._draw_relief((np.full((30, 30), 300.0), lon, lat, "SRTM15+"))
        w.map.canvas.draw()
        box, page = w.map._bar_axes.get_tightbbox(), w.map.figure.bbox
        assert box.x1 <= page.x1 and box.y0 >= 0 and box.y1 <= page.y1, size


def test_map_moved_far_away(qtbot):
    """Zooming out many times takes the limits of the axes far from the Earth."""
    from gravitas_adjust.gui.map_view import MapView

    view = MapView([])
    qtbot.addWidget(view)
    for limit in (10, 800, 1e6):
        view.ax.set_ylim(-limit, limit)
        view.ax.set_xlim(-limit, limit)
        view._ticks()  # matplotlib only prints the errors of its own calls
        view.canvas.draw()


def test_loocv_without_a_value(example, answers):
    """An AG station without value: a message, as in the adjustment."""
    example.project.ag_stations[1].absolute_g = None
    w = example.show_window(AdjustWindow)
    press(w, "cmdLoocv")
    assert example.project.ag_stations[1].name in answers.last("error", "LOOCV not run")


def test_long_name_of_gravimeter(example, answers, tmp_path):
    w = example.show_window(InstrumentsWindow)
    answers.give("g" * 32)
    press(w, "cmdNew")
    assert "no more than 31" in answers.last("error", "Instrument not created")
    example.project.instruments["g" * 32] = np.zeros(3)  # from an older project
    answers.give(tmp_path / "a.xls")
    menu(example, "mnuExportDatabase")
    assert "at most 31" in answers.last("error") and not (tmp_path / "a.xls").exists()


def test_ag_station_deleted_before_it_is_saved(example, answers):
    """A station added as AG and then deleted from the project, before Save: an error stopped the save."""
    from gravitas_adjust.core.station import Station

    project = example.project
    project.stations.append(Station("zz01", 40.0, -83.0, 100.0))
    w = example.show_window(AbsoluteWindow)
    w.station_list.setCurrentRow(sorted(s.name for s in project.stations).index("zz01"))
    press(w, "cmdAdd")
    w.gravity.setText("980000")
    w.uncertainty.setText("0.002")
    press(w, "cmdSaveValue")
    project.stations = [s for s in project.stations if s.name != "zz01"]
    press(w, "cmdSave")
    assert answers.last("notice", "Saved")
    assert answers.said[-2][1] == "Stations no longer in the project" and "zz01" in answers.said[-2][2]
    assert "zz01" not in w.values and len(project.ag_stations) == 5 and not w.unsaved()


def test_clicks_wait_while_a_window_is_made(example, monkeypatch):
    """A click in the middle of the opening of a window waits; and a closed program opens nothing."""
    from PySide6.QtCore import QEventLoop
    from PySide6.QtWidgets import QApplication

    asked = []
    monkeypatch.setattr(QApplication, "processEvents", lambda *flags: asked.append(flags))
    with common.busy():
        pass
    monkeypatch.undo()
    assert asked == [(QEventLoop.ProcessEventsFlag.ExcludeUserInputEvents,)]
    window = example.show_window(AbsoluteWindow).window()
    example.close()
    assert example.finished and not example.windows
    menu(example, "mnuCompareSolutions")
    assert not example.windows and example.show_window(AbsoluteWindow) is None
    example._closed(window)  # late: the numbers of the main window may not exist any more


@pytest.mark.parametrize("way", ["button", "double click"])
def test_plot_of_the_selected_line(example, way):
    """Plot line and the double click do the same: the graph of the option, for the line that is selected."""
    w = example.show_window(StatisticsWindow)
    w.line_list.setCurrentRow(3)
    titles = {}
    for option in ("optDeltas", "optTime", "optCompare"):
        before = [axes.get_title() for axes in w.plots[3].figure.axes] if w.plots else None
        control(w, option).click()
        if before is not None:  # the option alone changes nothing
            assert [axes.get_title() for axes in w.plots[3].figure.axes] == before
        if way == "button":
            press(w, "cmdPlot")
        else:
            w.line_list.itemDoubleClicked.emit(w.line_list.currentItem())
        assert list(w.plots) == [3] and w.plots[3].isVisible()
        titles[option] = [axes.get_title() for axes in w.plots[3].figure.axes]
    assert titles["optDeltas"][0].startswith("Deltas and Residuals")
    assert all(text.startswith("Observations") for text in titles["optTime"])
    assert titles["optCompare"] == ["Instruments Delta Comparison"]


def test_long_label_does_not_widen_the_adjustment_window(example):
    """The label of the list of gravity lines made the window 48 pixels wider than the screen in Windows (2026-12-28)."""
    from PySide6.QtWidgets import QLabel

    w = example.show_window(AdjustWindow)
    labels = {label.text(): label for label in w.findChildren(QLabel)}
    label = labels["Toggle enable/disable gravity line (double-click)"]
    assert label.minimumSizeHint().width() < QLabel(label.text()).minimumSizeHint().width() / 2


def test_no_plot_without_lines(main, answers, tmp_path):
    main.project = Project.create(tmp_path / "empty", "Empty")
    w = StatisticsWindow(main)
    assert not control(w, "cmdPlot").isEnabled()
    w.plot_line()
    assert not w.plots


@pytest.mark.parametrize(
    "kind", [InstrumentsWindow, LineWindow, AbsoluteWindow, StatisticsWindow, AdjustWindow, CompareWindow]
)
def test_window_larger_than_the_screen(example, kind, monkeypatch):
    """A laptop with the text enlarged (PC with Windows, 1707 x 912 free): the Gravity line
    window went under the taskbar."""
    from PySide6.QtCore import QRect
    from PySide6.QtGui import QFontInfo
    from PySide6.QtWidgets import QApplication

    from gravitas_adjust.gui import main_window, plots

    window = example.show_window(kind).window()
    window.resize(2400, 1300)
    window.move(700, 500)
    # Windows without a screen has no fonts and its texts are much wider: least width of Adjust 2140, really 1231
    room = QRect(0, 30, 1366 if QFontInfo(window.font()).family() else 2200, 738)
    common.keep_on_screen(window, room)
    assert room.contains(window.frameGeometry())
    size = window.size()
    common.keep_on_screen(window, room)  # nothing more to do
    assert window.size() == size

    # every window does it by itself when it is shown
    done = []
    for module in (main_window, plots):
        monkeypatch.setattr(module, "keep_on_screen", done.append)
    others = [example, window, plots.PlotWindow("x")]
    for one in others:
        one.hide()
        one.show()
    QApplication.processEvents()
    assert all(one in done for one in others)


def test_window_of_the_coordinate_file(example, answers, dialog_script):
    """It says how the file must be before the window of the system, and it can be left without choosing a file."""
    seen, enabled = [], []

    def look(dialog):
        QApplication.processEvents()
        enabled.append(control(dialog, "cmdChooseFile").isEnabled())
        table = dialog.findChild(QTableWidget)
        assert table.verticalScrollBar().maximum() == 0 and table.horizontalScrollBar().maximum() == 0
        seen.append(" ".join(label.text() for label in dialog.findChildren(QLabel)))
        press(dialog, "cmdCancel")

    dialog_script.append(look)
    menu(example, "mnuUpdateCoordinates")  # no file is asked: "answers" would fail
    assert "There are 0 stations in this project with no ellipsoidal height. To edit a station" in seen[0]
    assert "The file must have one row for each station" in seen[0]
    for k, text in enumerate(("There is 1 station in", "There are 2 stations in")):
        example.project.stations[k].has_height = False
        dialog_script.append(look)
        control(example, "task_mnuUpdateCoordinates").click()
        assert text in seen[-1] and "can be updated from a file." in seen[-1]
    assert enabled == [False, True, True]


def test_example_row_of_the_coordinate_window_is_a_good_file(tmp_path):
    from gravitas_adjust.core.coordinates import read_coordinate_file
    from gravitas_adjust.gui.stations import FILE_EXAMPLE

    path = tmp_path / "file.txt"
    path.write_text(" ".join(FILE_EXAMPLE))
    assert read_coordinate_file(path)[0][0] == FILE_EXAMPLE[0]


@pytest.mark.parametrize("sigmas", [{}, {"g101": 2e-6, "g102": 1e5}])
def test_uncertainties_that_cannot_be_adjusted(example, sigmas):
    """The numbers of the computer do not have digits for them: a message, not wrong values or an unexpected error."""
    from gravitas_adjust.core.adjustment import Adjustment
    from gravitas_adjust.core.errors import GravitasError

    project = example.project
    adjustment = Adjustment(project.lines, project.stations)
    adjustment.apriori_sigmas |= sigmas
    station = copy.copy(project.ag_stations[0])
    station.uncertainty = 1e5
    with pytest.raises(GravitasError) as problem:
        adjustment.invert([station])
    assert problem.value.code == "notSolvable"
    assert f"{station.name} 100000" in problem.value.message and "g101 " in problem.value.message
    station.uncertainty = 100.0  # large, but the result is good: the only AG station keeps its own uncertainty
    if not sigmas:
        result = adjustment.invert([station])
        row = [s.name for s in result.stations].index(station.name)
        assert result.gravity_sigma[row] == pytest.approx(100 * result.sigma_0, rel=1e-5)
