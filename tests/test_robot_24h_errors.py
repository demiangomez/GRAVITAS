"""Errors that the long runs of the robot found (2026-12-26)."""

import numpy as np
from conftest import press
from PySide6.QtWidgets import QApplication

from gravitas_adjust.core.observation import Direction
from gravitas_adjust.gui.plots import PlotWindow
from gravitas_adjust.gui.statistics import StatisticsWindow


def test_the_graphs_of_a_window_close_with_it(example):
    """A graph that is still on the screen can be used, but it is deleted a moment later: the program stopped."""
    window = example.show_window(StatisticsWindow)
    press(window, "cmdPlot")
    (graph,) = window.window().findChildren(PlotWindow)
    assert graph.isVisible()
    window.window().close()  # nothing is deleted yet: the program has not waited for the user
    assert not graph.isVisible()
    QApplication.processEvents()


def test_cancel_keeps_a_station_that_was_in_the_line(example):
    """A forward observation in a line with only reverse, at a station of the line, and Cancel."""
    line = example.project.lines[0].deep_copy()
    line.delete_observations(line.select(direction=Direction.FORWARD, include_inactive=True))
    assert line.directions == [Direction.REVERSE]
    before, number = [s.name for s in line.stations], len(line.observations)
    deltas = np.concatenate(line.deltas)
    new = line.observations[0].copy()
    new.switch_direction()
    assert not line.add_observation(new, ask_conversion=lambda: "cancel")
    assert [s.name for s in line.stations] == before and len(line.observations) == number
    line.sort_stations(line.status_by_name())  # it failed here, in the next change of the line
    assert np.array_equal(np.concatenate(line.deltas), deltas, equal_nan=True)
