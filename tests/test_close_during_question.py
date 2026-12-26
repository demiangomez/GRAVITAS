"""All the windows are closed (Cmd+Q) while a question of one of them waits for its answer."""

import pytest
from conftest import control
from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QApplication, QPushButton

from gravitas_adjust.gui.instruments import InstrumentsWindow
from gravitas_adjust.gui.main_window import MainWindow


@pytest.mark.parametrize("label", ["Save", "Don't save", None])
def test_window_stays_until_its_question_is_answered(qtbot, saved_example, tmp_path, label):
    """The answer arrives first, and the windows are closed before the program goes on after the question."""
    import shutil

    folder = tmp_path / "project"
    shutil.copytree(saved_example, folder)
    main = MainWindow()
    qtbot.addWidget(main, before_close_func=lambda w: w.close_project_windows())
    main.show()
    assert main.open_folder(folder)
    w = main.show_window(InstrumentsWindow)
    window = w.window()
    w.table.document().setModified(True)
    drop = control(w, "dropInstruments")
    drop.setCurrentIndex(1)
    closed = []

    def quit_now():
        box = QApplication.activeModalWidget()
        if label:
            next(b for b in box.findChildren(QPushButton) if b.text() == label).click()
        else:
            box.close()
        window.discard = True  # "Don't save" to the second question, the one of closing
        closed.append(window.close())
        closed.append(main.close())

    QTimer.singleShot(0, quit_now)
    w.selected()  # without an error: its window is still there
    assert closed == [False, False] and window.isVisible() and main.isVisible()
    assert window.close() and main.close()  # and later they close as always


def test_every_dialog_is_shown_by_dialogs_run():
    """A dialog shown in another way would not stop the closing of the window behind it."""
    from pathlib import Path

    import gravitas_adjust

    found = {p.name: n for p in (Path(gravitas_adjust.__file__).parent / "gui").glob("*.py")
             if (n := p.read_text(encoding="utf-8").count(".exec()"))}
    assert found == {"common.py": 1, "background.py": 1}  # dialogs.run, and the work of the background


def test_graph_stays_while_it_is_saved(qapp, monkeypatch, tmp_path):
    from matplotlib.backends import backend_qt
    from matplotlib.backends.backend_qtagg import NavigationToolbar2QT

    from gravitas_adjust.gui.plots import PlotWindow

    window = PlotWindow("Graph")
    window.show()
    closed, path = [], tmp_path / "graph.png"

    def name_of_the_file(*_):
        closed.append(window.close())
        return str(path), "*.png"

    monkeypatch.setattr(backend_qt.QtWidgets.QFileDialog, "getSaveFileName", name_of_the_file)
    window.findChild(NavigationToolbar2QT).save_figure()
    assert closed == [False] and path.stat().st_size and window.close()


def test_closed_dialogs_leave_the_memory(example, dialog_script):
    """Each dialog that was closed is deleted, also when the window behind it stays open."""
    from datetime import datetime

    from conftest import press
    from PySide6.QtCore import QEvent

    from gravitas_adjust.gui.adjust import AdjustWindow, SaveDialog
    from gravitas_adjust.gui.common import dialogs
    from gravitas_adjust.gui.line_window import DateDialog, LineWindow, ask_station
    from gravitas_adjust.gui.main_window import ProjectDialog
    from gravitas_adjust.gui.stations import CoordinatesDialog, StationsDialog

    adjust = example.show_window(AdjustWindow)
    press(adjust, "cmdAdjust")
    line = example.show_window(LineWindow)
    station = example.project.stations[0]
    ways = {
        "stations": lambda: dialogs.run(StationsDialog(example.project, parent=example)),
        "station of a line": lambda: ask_station(line, example.project, (station.lat, station.lon)),
        "coordinates": lambda: dialogs.run(CoordinatesDialog(example.project, example)),
        "output": lambda: dialogs.run(SaveDialog(adjust.result, adjust)),
        "date": lambda: dialogs.run(DateDialog(datetime(2026, 3, 2), line)),
        "project": lambda: dialogs.run(ProjectDialog("folder", example)),
    }

    def widgets():
        QApplication.processEvents()
        QApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
        return len(QApplication.allWidgets())

    for name, show in ways.items():
        numbers = []
        for _ in range(4):
            dialog_script.append(lambda dialog: dialog.reject())
            show()
            numbers.append(widgets())
        assert numbers[1] == numbers[3], (name, numbers)
