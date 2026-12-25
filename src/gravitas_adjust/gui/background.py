"""Long work in the background: the windows keep answering, the user sees the progress and can cancel."""

from __future__ import annotations

import sys
import threading

from PySide6.QtCore import QEvent, QEventLoop, QObject, Qt, QTimer
from PySide6.QtWidgets import QApplication, QProgressDialog

SHOW_AFTER = 400  # ms; shorter work ends without opening a window
CHECK_EVERY = 20  # ms


class Cancelled(Exception):
    """The user pressed Cancel."""


class Progress:
    """Given to the work, which calls it with (done, total, text); it stops the work after Cancel."""

    def __init__(self):
        self.done, self.total, self.text, self.cancelled = 0, 0, "", False

    def __call__(self, done=0, total=0, text=""):
        self.done, self.total, self.text = done, total, text
        if self.cancelled:
            raise Cancelled


class _OnlyTheProgressWindow(QObject):
    """While the work runs, clicks and keys for the other windows are discarded: nothing starts twice."""

    BLOCKED = {
        QEvent.Type.MouseButtonPress, QEvent.Type.MouseButtonRelease, QEvent.Type.MouseButtonDblClick,
        QEvent.Type.KeyPress, QEvent.Type.KeyRelease, QEvent.Type.Shortcut, QEvent.Type.ShortcutOverride,
        QEvent.Type.Wheel, QEvent.Type.ContextMenu,
    }

    def __init__(self, box):
        super().__init__()
        self.box = box

    def eventFilter(self, target, event):
        kind = event.type()
        if kind not in self.BLOCKED and kind != QEvent.Type.Close:
            return False
        if not getattr(target, "isWidgetType", lambda: False)():
            return kind in self.BLOCKED and not self.box.isActiveWindow()
        if target is self.box or self.box.isAncestorOf(target):
            return False
        if kind == QEvent.Type.Close:
            event.ignore()
        return True


_running = False


def run(parent, title, text, work, can_cancel=False):
    """Result of work(progress), done in another thread; its errors are raised here. Cancelled when the user stops it.

    The work must not touch the windows.
    """
    global _running
    if _running:
        raise Cancelled  # started by a timer or a signal while another one runs
    progress, state = Progress(), {}

    def act():
        try:
            state["result"] = work(progress)
        except BaseException:
            state["error"] = sys.exc_info()[1]

    box = QProgressDialog(text, "Cancel" if can_cancel else "", 0, 0, parent)
    if not can_cancel:
        box.setCancelButton(None)
    box.setWindowTitle(title)
    box.setObjectName("background_progress")
    box.setWindowModality(Qt.WindowModality.ApplicationModal)
    box.setAutoClose(False)
    box.setAutoReset(False)
    box.setMinimumDuration(2**30)  # it is shown here, not by itself
    box.reset()
    box.setMinimumWidth(420)
    box.canceled.connect(lambda: cancel())

    def cancel():
        if can_cancel and thread.is_alive():
            progress.cancelled = True
            box.setLabelText("Stopping...")
            box.show()

    def look():
        if not thread.is_alive():
            loop.quit()
        elif not progress.cancelled:
            box.setMaximum(progress.total)
            box.setValue(min(progress.done, progress.total))
            box.setLabelText(progress.text or text)

    thread = threading.Thread(target=act, daemon=True)
    loop, timer, late = QEventLoop(), QTimer(interval=CHECK_EVERY), QTimer(interval=SHOW_AFTER, singleShot=True)
    timer.timeout.connect(look)
    late.timeout.connect(box.show)
    keeper = _OnlyTheProgressWindow(box)
    application = QApplication.instance()
    application.installEventFilter(keeper)
    QApplication.setOverrideCursor(Qt.CursorShape.BusyCursor)
    _running = True
    try:
        thread.start()
        timer.start()
        late.start()
        loop.exec()
    finally:
        _running = False
        timer.stop()
        late.stop()
        QApplication.restoreOverrideCursor()
        application.removeEventFilter(keeper)
        box.canceled.disconnect()
        box.close()
        box.deleteLater()
    if "error" in state:
        raise state["error"]
    return state["result"]
