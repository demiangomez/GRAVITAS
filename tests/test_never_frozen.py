"""Long work: the windows keep answering, nothing starts twice, and Cancel and errors leave everything as it was."""

import shutil
import threading
import time
from pathlib import Path

import pytest
from conftest import control, menu, press
from PySide6.QtCore import Qt, QTimer
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QProgressDialog

from gravitas_adjust.core.errors import GravitasError
from gravitas_adjust.gui import adjust, background, main_window
from gravitas_adjust.gui.adjust import AdjustWindow
from gravitas_adjust.io.project import Project


@pytest.fixture
def heart(qapp):
    """Longest time, in seconds, that the windows did not answer."""
    beats = [time.perf_counter()]
    timer = QTimer(interval=5)
    timer.timeout.connect(lambda: beats.append(time.perf_counter()))
    timer.start()
    yield lambda: max(b - a for a, b in zip(beats, beats[1:]))
    timer.stop()


def progress_window():
    found = [w for w in QApplication.topLevelWidgets() if isinstance(w, QProgressDialog) and w.isVisible()]
    return found[0] if found else None


def later(milliseconds, action):
    QTimer.singleShot(milliseconds, action)


def test_windows_answer_while_it_works(qtbot, heart):
    seen = []

    def work(progress):
        assert threading.current_thread() is not threading.main_thread()
        for k in range(20):
            progress(k, 20, f"step {k}")
            time.sleep(0.05)
        return "done"

    later(700, lambda: seen.append((progress_window().labelText(), progress_window().maximum())))
    assert background.run(None, "Work", "Working...", work) == "done"
    assert heart() < 0.3 and seen[0][0].startswith("step") and seen[0][1] == 20
    assert progress_window() is None and QApplication.overrideCursor() is None


def test_short_work_opens_no_window(qtbot):
    seen = []
    later(50, lambda: seen.append(progress_window()))
    background.run(None, "Work", "Working...", lambda progress: time.sleep(0.15))
    assert seen == [None]


def test_error_arrives_and_everything_is_free_again(qtbot):
    def work(progress):
        raise GravitasError("x", "wrong")

    for _ in range(2):
        with pytest.raises(GravitasError, match="wrong"):
            background.run(None, "Work", "Working...", work)
    assert QApplication.overrideCursor() is None and not background._running


def test_cancel(qtbot):
    steps = []

    def work(progress):
        for k in range(1000):
            progress(k, 1000)
            steps.append(k)
            time.sleep(0.01)

    later(600, lambda: progress_window().canceled.emit())
    with pytest.raises(background.Cancelled):
        background.run(None, "Work", "Working...", work, can_cancel=True)
    count = len(steps)
    time.sleep(0.05)
    assert 10 < count < 200 and len(steps) == count  # the work really stopped


def test_cancel_of_work_that_waits_for_a_disk(qtbot, monkeypatch):
    """A file of the cloud or a server that does not answer cannot hold the window."""
    monkeypatch.setattr(background, "PATIENCE", 0.2)
    ended = []

    def work(progress):
        time.sleep(2.5)
        progress()
        ended.append(1)

    later(600, lambda: progress_window().canceled.emit())
    start = time.perf_counter()
    with pytest.raises(background.Cancelled):
        background.run(None, "Work", "Working...", work, can_cancel=True)
    assert time.perf_counter() - start < 1.5 and progress_window() is None
    assert background.run(None, "Work", "Working...", lambda progress: 7) == 7
    time.sleep(2)
    assert not ended  # and later it did not go on


def test_escape_does_not_stop_work_without_cancel(qtbot):
    later(600, lambda: QTest.keyClick(progress_window(), Qt.Key.Key_Escape))
    assert background.run(None, "Work", "Working...", lambda progress: time.sleep(1) or 5) == 5


def test_double_click_runs_once_and_window_stays(example, monkeypatch, heart):
    w = example.show_window(AdjustWindow)
    runs, real = [], AdjustWindow.solve

    def slow(self):
        runs.append(1)
        time.sleep(1)
        return real(self)

    monkeypatch.setattr(AdjustWindow, "solve", slow)
    adjust_button = control(w, "cmdAdjust")

    def impatient():
        QTest.mouseClick(adjust_button, Qt.MouseButton.LeftButton)
        QTest.keyClick(adjust_button, Qt.Key.Key_Space)
        w.window().close()
        example.close()

    for moment in (100, 500, 800):
        later(moment, impatient)
    QTest.mouseClick(adjust_button, Qt.MouseButton.LeftButton)
    QTest.qWait(200)
    assert len(runs) == 1 and w.result is not None and w.window().isVisible() and example.isVisible()
    assert heart() < 0.6


def test_message_during_the_work_can_be_answered(main):
    """A message that nobody expected, while something runs: without its answer the program would stay stuck."""
    from PySide6.QtWidgets import QMessageBox

    answered = []

    def message():
        box = QMessageBox(QMessageBox.Icon.Critical, "Error", "x", QMessageBox.StandardButton.Ok, main)
        later(50, lambda: QTest.mouseClick(box.button(QMessageBox.StandardButton.Ok), Qt.MouseButton.LeftButton))
        # so that the failure does not stop the tests (close would be ignored); the timer goes away with the message
        QTimer(box, singleShot=True, interval=3000, timeout=lambda: box.done(0)).start()
        start = time.perf_counter()
        box.exec()
        answered.append(time.perf_counter() - start)

    later(100, message)
    background.run(main, "Work", "Working...", lambda progress: time.sleep(1))
    assert answered[0] < 1


def test_menu_during_the_work_does_nothing(main):
    later(100, lambda: menu(main, "mnuCompareSolutions"))
    background.run(main, "Work", "Working...", lambda progress: time.sleep(0.3))
    assert not main.windows
    menu(main, "mnuCompareSolutions")
    assert len(main.windows) == 1


def test_loocv_cancelled(example, answers, monkeypatch):
    w = example.show_window(AdjustWindow)
    real = adjust.loocv

    def slow(lines, stations, constraints, progress):
        def step(text):
            time.sleep(0.4)
            progress(text)
        return real(lines, stations, constraints, progress=step)

    monkeypatch.setattr(adjust, "loocv", slow)
    later(700, lambda: progress_window().canceled.emit())
    press(w, "cmdLoocv")  # no question about the file: there are no results
    assert not hasattr(w, "loocv_results") and "cancelled" in w.window().statusBar().currentMessage()
    monkeypatch.setattr(adjust, "loocv", real)
    answers.give("")
    press(w, "cmdLoocv")
    assert len(w.loocv_results) == 5


def test_import_cancelled_leaves_nothing(main, answers, tmp_path, monkeypatch, saved_example):
    source = tmp_path / "matlab"
    source.mkdir()
    (source / "database.mat").touch()

    def slow(source, folder, progress):
        unfinished = folder.with_name(folder.name + "_unfinished")
        shutil.copytree(saved_example, unfinished)
        try:
            for k in range(500):
                progress(k, 500)
                time.sleep(0.01)
        finally:
            shutil.rmtree(unfinished)

    monkeypatch.setattr(Project, "import_matlab", slow)
    later(600, lambda: progress_window().canceled.emit())
    answers.give("Import")
    assert not main.open_folder(source) and main.project is None
    assert [p.name for p in tmp_path.iterdir()] == ["matlab"]


def test_no_window_processes_events_by_hand():
    """Only the wait cursor and the background work do; other loops of that kind let actions start twice."""
    folder = Path(main_window.__file__).parent
    found = {p.name: p.read_text(encoding="utf-8").count("processEvents") for p in folder.glob("*.py")}
    assert {name: n for name, n in found.items() if n} == {"common.py": 1}
