"""Notices that do not stop the work, and the log of the session, which never holds values of the project."""

import re
import sys

import numpy as np
import pytest
from conftest import control, menu, press
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication, QPlainTextEdit

from gravitas_adjust.gui import background, common, map_view, notices
from gravitas_adjust.gui.adjust import AdjustWindow
from gravitas_adjust.gui.compare import CompareWindow
from gravitas_adjust.gui.map_view import MapView
from gravitas_adjust.io import session_log


@pytest.fixture
def told(monkeypatch):
    """A new list of notices, and the real function that shows them."""
    fresh = notices.Notices()
    real = common.Dialogs.tell
    monkeypatch.setattr(common, "notices", fresh)
    monkeypatch.setattr(common.dialogs, "tell", lambda *a, **k: real(common.dialogs, *a, **k))
    return fresh


@pytest.fixture
def log(monkeypatch):
    session_log.log.start("test")
    yield session_log.log
    session_log.log.finish()


def toasts(window):
    QApplication.sendPostedEvents(None, 52)  # deferred deletions
    return [t for t in window.findChildren(notices.Toast) if t.isVisible()]


def test_notice_does_not_stop_the_work(main, told):
    main.activateWindow()
    focus = QApplication.focusWidget()
    common.dialogs.tell(main, "Gravity line saved", "The gravity line was saved.")
    assert len(toasts(main)) == 1 and QApplication.focusWidget() is focus and QApplication.activeModalWidget() is None
    menu(main, "mnuCompareSolutions")  # the window answers
    assert type(main.windows[0].content) is CompareWindow
    common.dialogs.tell(main, "Another", "x " * 300, careful=True)
    (toast,) = toasts(main)  # one at a time
    assert main.rect().contains(toast.geometry()) and toast.body.height() >= toast.body.heightForWidth(toast.body.width())
    main.resize(700, 600)
    QTest.qWait(20)
    assert main.rect().contains(toast.geometry())
    QTest.mouseClick(toast, Qt.MouseButton.LeftButton)
    assert not toasts(main)


def test_notice_goes_away(main, told, monkeypatch):
    monkeypatch.setattr(notices, "SECONDS", 0)
    common.dialogs.tell(main, "A", "b")
    QTest.qWait(150)
    assert not toasts(main) and told.unread == 1


def test_bell_counts_and_shows(main, told):
    main.findChild(notices.NoticeButton).deleteLater()
    bell = notices.NoticeButton(told)
    bell.setParent(main)
    bell.show()
    for k in range(3):
        common.dialogs.tell(main, f"Title {k}", "text", careful=k == 1)
    assert bell.text() == "3" and bell.toolTip() == "Notifications (3 unread)"
    bell.click()
    text = bell.list_window.findChild(QPlainTextEdit, "txtNotices").toPlainText()
    assert text.index("Title 2") < text.index("ATTENTION: Title 1") < text.index("Title 0") and bell.text() == ""
    bell.list_window.close()


def test_notice_of_a_window_that_closes(main, told):
    """The notice of a dialog that is already closed appears on the window behind it."""
    dialog = notices.NoticeList(told, main)
    dialog.show()
    dialog.hide()
    common.dialogs.tell(dialog, "Output saved", "x")
    assert len(toasts(main)) == 1


def test_relief_is_tried_again(qtbot, answers, monkeypatch):
    results = [(None, None, None, "none"), (np.ones((9, 9)), np.linspace(0, 1, 9), np.linspace(0, 1, 9), "SRTM15+")]
    monkeypatch.delenv("GRAVITAS_NO_DOWNLOAD")
    monkeypatch.setattr(map_view, "topography", lambda *_: results.pop(0))
    monkeypatch.setattr(map_view, "RELIEF_AGAIN", 50)
    monkeypatch.setattr(MapView, "no_relief_told", False)
    view = MapView([])
    qtbot.addWidget(view)
    qtbot.waitUntil(lambda: view.relief_source == "SRTM15+", timeout=5000)
    assert [s[:2] for s in answers.said] == [("notice", "No relief on the map")] and not results


# ------------------------------------------------------------------------ log
def test_log_of_a_session(example, log, answers):
    w = example.show_window(AdjustWindow)
    press(w, "cmdAdjust")
    text = log.path.read_text(encoding="utf-8")
    for part in ("start    GRAVITAS test", "opened ", "button   Adjust Network | cmdAdjust", "work     Adjustment | done"):
        assert part in text
    w.window().close()
    log.finish()
    assert log.path.read_text(encoding="utf-8").rstrip().endswith("closed in the normal way | 0 unexpected errors")


def test_log_has_no_values(log):
    from pathlib import Path

    log.write("notice", "Saved", f"g = 978123.456 mGal, -31.4167 in {Path.home()}/project")
    try:
        raise ValueError("reading 3456.789 of station nd01")
    except ValueError:
        log.error(*sys.exc_info())
    body = log.path.read_text(encoding="utf-8").splitlines()[1:]
    assert str(Path.home()) not in "\n".join(body)
    for row in body:
        if ".py:" not in row:
            assert not re.search(r"\d", row[21:]), row
    assert any("test_notices_and_log.py:" in row for row in body)


def test_unexpected_error_is_in_the_log(log, answers):
    try:
        raise KeyError("strange")
    except KeyError:
        common.show_unexpected_error(*sys.exc_info())
    assert "KeyError" in log.path.read_text(encoding="utf-8") and log.errors == 1 and answers.last("error")


def test_log_cannot_be_written(monkeypatch, tmp_path):
    (tmp_path / "file").write_text("x")
    monkeypatch.setenv("GRAVITAS_DATA", str(tmp_path / "file"))
    made = session_log.SessionLog()
    made.start("test")
    made.write("button", "x")
    made.finish()
    assert made.path is None


def test_old_logs_are_removed_and_size_is_limited(monkeypatch):
    folder = session_log.user_folder() / "logs"
    folder.mkdir(parents=True)
    for k in range(40):
        (folder / f"session_2026-01-{k:02}_000000_1.log").write_text("x")
    monkeypatch.setattr(session_log, "LARGEST", 2000)
    made = session_log.SessionLog()
    made.start("test")
    for _ in range(100):
        made.write("button", "x" * 50)
    made.finish()
    assert len(list(folder.iterdir())) == session_log.KEPT and made.path.stat().st_size < 2300


def test_cancelled_work_is_in_the_log(qtbot, log):
    def work(progress):
        raise background.Cancelled

    with pytest.raises(background.Cancelled):
        background.run(None, "LOOCV", "x", work)
    assert "LOOCV | Cancelled" in log.path.read_text(encoding="utf-8")


def test_notice_button_is_in_the_banner(main):
    assert control(main, "cmdNotices").isVisible()


def test_no_button_starts_with_the_frame(main):
    """The bell is the first control of the window: Qt gave it the keyboard, and its frame looked like a warning."""
    from PySide6.QtWidgets import QAbstractButton

    main.activateWindow()
    QApplication.processEvents()
    assert not isinstance(main.focusWidget(), QAbstractButton)
    QTest.keyClick(main.focusWidget() or main, Qt.Key.Key_Tab)
    assert main.focusWidget().objectName() == "cmdNotices"  # the keyboard still gets there
