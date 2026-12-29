"""The graphs of a gravity line are high enough and their texts do not touch (found by a user on 2026-12-28)."""

from itertools import combinations

import pytest
from conftest import press
from matplotlib.text import Annotation
from PySide6.QtWidgets import QApplication

from gravitas_adjust.gui.line_window import LineWindow
from gravitas_adjust.gui.plots import PlotWindow, _spread, draw_line_information

LINE = "nd01-nd02-2026-03-02"


def texts(figure):
    """[(text, box in pixels)] of what is written on a figure."""
    figure.canvas.draw()
    renderer, found = figure.canvas.get_renderer(), []
    for ax in figure.axes:
        items = [ax.xaxis.label, *ax.get_xticklabels()] if ax.xaxis.get_visible() else []  # not of the axis on the right
        items += [ax.title, *(t for t in ax.texts if isinstance(t, Annotation))]
        legend = ax.get_legend()
        items += legend.get_texts() if legend else []
        found += [(t.get_text(), t.get_window_extent(renderer)) for t in items if t.get_text() and t.get_visible()]
    return found


def touching(figure):
    return [(a, b) for (a, box), (b, other) in combinations(texts(figure), 2)
            if min(box.x1, other.x1) - max(box.x0, other.x0) > 1 and min(box.y1, other.y1) - max(box.y0, other.y0) > 1]


@pytest.fixture
def window(example, answers):
    window = example.show_window(LineWindow)
    answers.give(LINE)
    press(window, "cmdOpenLine")
    window.instrument_list.setCurrentRow(0)
    window.direction_list.setCurrentRow(0)
    return window


@pytest.mark.parametrize("kind", ["deltas", "raw", "times"])
@pytest.mark.parametrize("size", [(1340, 838), (1340, 760)])  # a Mac and a small laptop
def test_line_window(window, kind, size):
    window.window().resize(*size)
    getattr(window, kind).setChecked(True)
    QApplication.processEvents()
    assert touching(window.figure) == []
    assert window.figure.axes[0].get_window_extent().height / window.canvas.device_pixel_ratio > 0.15 * size[1]


@pytest.mark.parametrize("kind", ["time", "deltas", "compare"])
def test_all_the_gravimeters(window, kind):
    plot = PlotWindow("Information", (1250, 780))
    draw_line_information(plot.figure, window.line, kind, 0.1)
    plot.show()
    QApplication.processEvents()
    assert touching(plot.figure) == []
    assert min(ax.get_window_extent().height for ax in plot.figure.axes) > 60
    plot.close()


def test_spread():
    assert _spread([0, 5, 9], 1) == [0, 5, 9]
    placed = _spread([0, 8.9, 9], 1)
    assert placed == [0, 8, 9]
