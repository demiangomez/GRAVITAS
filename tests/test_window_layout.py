"""Every window and every graph of GRAVITAS, at its own size and at the smallest one: no text touches another or is cut,
no control is on another, no legend covers the data, and no graph is squashed."""

import os

import pytest
from conftest import EXAMPLE, press
from layout_check import window_problems
from PySide6.QtWidgets import QApplication

from gravitas_adjust.gui import background, compare, stations, statistics
from gravitas_adjust.gui.absolute import AbsoluteWindow
from gravitas_adjust.gui.adjust import AdjustWindow
from gravitas_adjust.gui.instruments import InstrumentsWindow
from gravitas_adjust.gui.line_window import DateDialog, LineWindow
from gravitas_adjust.gui.main_window import MainWindow, ProjectDialog
from gravitas_adjust.gui.plots import PlotWindow

PICTURES = os.environ.get("LAYOUT_PICTURES")  # folder to look at them


def look(window, name, small=True, allow=()):
    """Problems of a window at its size and at the smallest one."""
    top, found = window.window(), []
    top.show()
    sizes = [(top.width(), top.height())]
    if small:
        least = top.minimumSizeHint().expandedTo(top.minimumSize())
        sizes.append((max(least.width(), min(sizes[0][0], 1100)), max(least.height(), min(sizes[0][1], 640))))
    for width, height in dict.fromkeys(sizes):
        top.resize(width, height)
        QApplication.processEvents()
        found += window_problems(top, f"{name} {width}x{height}", allow=allow)
        if PICTURES:
            top.grab().save(f"{PICTURES}/{name}_{width}x{height}.png")
    return found


def test_main_window(main, example):
    assert look(main, "main") == []


def test_main_window_without_project(main):
    assert look(main, "main_empty") == []


def test_small_dialogs(example, tmp_path):
    from datetime import datetime

    found = look(ProjectDialog(tmp_path, example), "project")
    found += look(DateDialog(datetime(2026, 3, 2, 13, 0), example), "date")
    found += look(stations.CoordinatesDialog(example.project, example), "coordinates")
    dialog = stations.StationsDialog(example.project, parent=example)
    dialog.show()
    dialog.list.setCurrentRow(0)
    assert found + look(dialog, "benchmarks") == []


def test_instruments(example):
    window = example.show_window(InstrumentsWindow)
    window.fill("g101")
    assert look(window, "gravimeters") == []


def test_absolute(example):
    window = example.show_window(AbsoluteWindow)
    assert look(window, "absolute") == []


@pytest.mark.parametrize("kind", ["deltas", "raw", "times"])
def test_line(example, answers, kind):
    window = example.show_window(LineWindow)
    answers.give("nd01-nd02-2026-03-02")
    press(window, "cmdOpenLine")
    window.instrument_list.setCurrentRow(0)
    window.direction_list.setCurrentRow(0)
    window.table.setCurrentCell(0, 0)
    getattr(window, kind).setChecked(True)
    found = look(window, f"line_{kind}")
    press(window, "cmdCompare")
    assert found + look(window.comparison, "comparison_of_gravimeters") == []


def test_adjustment(example, answers, dialog_script, tmp_path):
    window = example.show_window(AdjustWindow)
    press(window, "cmdAdjust")
    found = look(window, "adjustment")
    answers.give(tmp_path / "loocv.csv")
    press(window, "cmdLoocv")
    found += look(window.loocv_window, "loocv")
    press(window, "cmdView")
    dialog_script.append(lambda d: (found.extend(look(d, "save_solution")), d.reject()))
    press(window, "cmdOutput")
    for top in QApplication.topLevelWidgets():
        if isinstance(top, PlotWindow) and top.isVisible() and top is not window.loocv_window:
            found += look(top, "residuals")
        elif top.isVisible() and top.windowTitle() and type(top).__name__ == "SolutionWindow":
            found += look(top, "solution")
    assert found == []


@pytest.mark.parametrize("kind", ["deltas", "time", "compare"])
def test_statistics(example, kind):
    window = example.show_window(statistics.StatisticsWindow)
    found = look(window, "statistics")
    if kind != "deltas":
        getattr(window, kind).setChecked(True)
    press(window, "cmdPlot")
    plots = list(window.plots.values())
    assert plots
    assert found + look(plots[0], f"information_{kind}") == []


def test_network(example):
    window = example.show_window(statistics.StatisticsWindow)
    window.plot_network()
    assert look(window.network_window, "network") == []


def test_compare(example, tmp_path):
    window = example.show_window(compare.CompareWindow)
    window.old.setText(str(EXAMPLE / "expected_solution.txt"))
    new = tmp_path / "new.txt"
    new.write_text((EXAMPLE / "expected_solution.txt").read_text().replace("980129.021", "980129.921"))
    window.new.setText(str(new))
    press(window, "cmdCompare")
    found = look(window, "compare")
    press(window, "cmdFigures")
    figures = [w for w in window.findChildren(PlotWindow)]
    assert figures
    for k, figure in enumerate(figures):
        found += look(figure, f"compare_figure_{k + 1}")
    assert found == []


@pytest.mark.parametrize("where", ["one far station", "along a road", "along a meridian"])
def test_map_is_not_a_strip(example, where):
    """A wrong longitude, or a network in a straight line, made a map of 25 px (robot, 2026-12-28)."""
    for k, station in enumerate(example.project.stations):
        if where == "along a road":
            station.lat = 40.0
        elif where == "along a meridian":
            station.lon = -83.0
        elif k == 0:
            station.lon = 0.0
    assert look(example.show_window(AbsoluteWindow), "map") == []


def test_many_gravimeters_in_the_legend(qapp):
    """The names of ten gravimeters are in rows, not out of the figure."""
    from gravitas_adjust.gui.plots import _legend_above

    plot = PlotWindow("x", (900, 500))
    ax = plot.figure.add_subplot()
    for k in range(10):
        ax.plot([0, 1], [k, k + 1], label=f"cg6_1910021{k}")
    ax.set_title("Instruments Delta Comparison")
    _legend_above(ax)
    assert look(plot, "legend") == []
