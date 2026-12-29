"""Short notices that do not stop the work: they appear at the bottom of the window for some seconds and stay in a list.

They say what went well (a file that was saved) or something to know (the map has no relief). What needs an answer or
could make the user believe that something was done when it was not is a window (common.dialogs).
"""

from __future__ import annotations

from collections import deque
from datetime import datetime

from PySide6.QtCore import QEvent, QObject, QSize, Qt, QTimer, Signal
from PySide6.QtWidgets import (
    QApplication,
    QDialog,
    QFrame,
    QLabel,
    QPlainTextEdit,
    QToolButton,
    QVBoxLayout,
)

from . import theme

SECONDS, LETTERS = 5, 20  # a notice stays 5 s, and 1 s more for every 20 letters
KEPT = 100  # in the list


class Toast(QFrame):
    """The notice on the window. A click closes it; a newer one takes its place."""

    def __init__(self, window, title, text, careful):
        super().__init__(window)
        self.setObjectName("toast")
        self.setProperty("role", "toast")
        self.setProperty("floating", True)  # it is on the window on purpose, for some seconds
        self.setProperty("careful", careful)
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        heading, body = QLabel(title), QLabel(text)
        heading.setProperty("role", "section")
        for label in (heading, body):
            label.setTextFormat(Qt.TextFormat.PlainText)
            label.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
        body.setWordWrap(True)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(16, 10, 16, 10)
        layout.setSpacing(2)
        layout.addWidget(heading)
        layout.addWidget(body)
        self.body = body
        theme.shadow(self)
        window.installEventFilter(self)
        self.place()
        QTimer.singleShot(1000 * SECONDS + 1000 * len(text) // LETTERS, self, self.close)

    def place(self):
        window = self.parentWidget()
        width = min(560, window.width() - 40)
        self.setFixedWidth(width)
        height = self.layout().heightForWidth(width) + 6  # its borders
        self.setGeometry((window.width() - width) // 2, window.height() - height - 40, width, height)

    def eventFilter(self, target, event):
        if event.type() == QEvent.Type.Resize:
            self.place()
        return False

    def mousePressEvent(self, event):
        self.close()


class Notices(QObject):
    """Every notice of the session goes through here."""

    changed = Signal()

    def __init__(self):
        super().__init__()
        self.kept = deque(maxlen=KEPT)  # (time, title, text, careful), the newest last
        self.unread = 0

    def tell(self, parent, title, text, careful=False) -> None:
        self.kept.append((datetime.now(), title, text, careful))
        self.unread += 1
        window = parent.window() if parent is not None else QApplication.activeWindow()
        if isinstance(window, QDialog) and not window.isVisible():
            window = window.parentWidget().window() if window.parentWidget() else None  # it is closing
        if window is not None and window.isVisible():
            for old in window.findChildren(Toast):
                old.close()
            toast = Toast(window, title, text, careful)
            toast.show()
            toast.raise_()
        self.changed.emit()

    def read(self):
        self.unread = 0
        self.changed.emit()


class NoticeButton(QToolButton):
    """Bell of the main window, with the number of notices that were not read."""

    def __init__(self, notices):
        super().__init__()
        self.notices = notices
        self.setObjectName("cmdNotices")
        self.setProperty("role", "bell")
        self.setIcon(theme.icon("bell", 22, theme.CARD))
        self.setIconSize(QSize(22, 22))
        self.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.setAccessibleName("Notifications")
        self.setFocusPolicy(Qt.FocusPolicy.TabFocus)
        self.clicked.connect(lambda checked=False: self.show_list())
        notices.changed.connect(self.refresh)
        self.list_window = None
        self.refresh()

    def refresh(self):
        n = self.notices.unread
        self.setText(str(n) if n else "")
        self.setToolTip(f"Notifications ({n} unread)" if n else "Notifications")

    def show_list(self):
        if self.list_window is not None:
            self.list_window.close()
        self.list_window = NoticeList(self.notices, self.window())
        self.list_window.destroyed.connect(lambda: setattr(self, "list_window", None))
        self.list_window.show()
        self.notices.read()


class NoticeList(QDialog):
    def __init__(self, notices, parent):
        super().__init__(parent)
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self.setWindowTitle("GRAVITAS - Notifications")
        text = QPlainTextEdit(
            "\n\n".join(
                f"{time:%H:%M}   {'ATTENTION: ' if careful else ''}{title}\n{text}"
                for time, title, text, careful in reversed(notices.kept)
            )
            or "No notifications yet."
        )
        text.setObjectName("txtNotices")
        text.setReadOnly(True)
        layout = QVBoxLayout(self)
        layout.addWidget(text)
        self.resize(560, 420)


notices = Notices()
