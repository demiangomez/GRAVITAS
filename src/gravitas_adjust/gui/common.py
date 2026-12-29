"""Pieces shared by all the windows: messages, file dialogs, fonts, lists and tables."""

from __future__ import annotations

import sys
import traceback
from pathlib import Path

from PySide6.QtCore import QEventLoop, Qt
from PySide6.QtGui import QBrush, QColor, QFont
from PySide6.QtWidgets import (
    QApplication,
    QFileDialog,
    QInputDialog,
    QListWidget,
    QListWidgetItem,
    QMessageBox,
    QPushButton,
    QWidget,
)

from ..core.errors import GravitasError
from ..io.session_log import log
from . import theme
from .notices import notices

OFF = QColor(theme.OFF)  # stations, gravimeters and lines switched off
MARK = QColor(theme.SCARLET)  # what has data, absolute stations
FONTS = ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"]  # of the graphs


class waiting:
    """While a window waits for an answer, no window of the program closes.

    Cmd+Q closes the question and then the windows behind it, before the code that asked goes on: it would go on in a
    window that no longer exists, and the program would stop.
    """

    questions = 0

    def __enter__(self):
        waiting.questions += 1

    def __exit__(self, *_):
        waiting.questions -= 1


class Dialogs:
    """Every question and message of the program goes through here, so the tests can answer without a screen."""

    def __init__(self):
        self.last_folder = str(Path.home())

    def _box(self, icon, parent, title, text):
        log.write(icon.name.lower(), title, text)
        box = QMessageBox(icon, title, text, parent=parent)
        box.setTextFormat(Qt.TextFormat.PlainText)
        if icon != QMessageBox.Icon.Question:
            theme.make_primary(box.addButton(QMessageBox.StandardButton.Ok))
        box.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        return box

    def run(self, dialog) -> int:
        """Show a window that has to be answered; every dialog of the program is shown here.

        Its answer can be read until the program waits for the user again; then it is deleted. A dialog that only closes
        stays in memory as long as the window behind it (0.5 MB for the list of stations, each time it was opened).
        """
        with waiting():
            answer = dialog.exec()
        dialog.deleteLater()
        return answer

    def tell(self, parent, title, text, careful=False):
        """Something that went well, or that is good to know: a notice that does not stop the work."""
        log.write("notice", title, text)
        notices.tell(parent, title, text, careful)

    def info(self, parent, title, text):
        self.run(self._box(QMessageBox.Icon.Information, parent, title, text))

    def warning(self, parent, title, text):
        self.run(self._box(QMessageBox.Icon.Warning, parent, title, text))

    def error(self, parent, title, text):
        self.run(self._box(QMessageBox.Icon.Critical, parent, title, text))

    def question(self, parent, title, text, buttons, default) -> str:
        """Text of the button that was pressed; closing the window is the default answer. The first is the main one."""
        box = self._box(QMessageBox.Icon.Question, parent, title, text)
        roles = dict.fromkeys(("Cancel", "No"), QMessageBox.ButtonRole.RejectRole)
        roles |= dict.fromkeys(("Don't save", "Discard"), QMessageBox.ButtonRole.DestructiveRole)
        made = {label: box.addButton(label, roles.get(label, QMessageBox.ButtonRole.AcceptRole)) for label in buttons}
        theme.make_primary(made[buttons[0]])
        box.setDefaultButton(made[default])
        box.setEscapeButton(made[default])
        self.run(box)
        answer = next((label for label, button in made.items() if button is box.clickedButton()), default)
        log.write("answer", answer)
        return answer

    def _remember(self, path):
        if path:
            self.last_folder = str(Path(path).parent)
        return path

    def open_file(self, parent, title, file_filter) -> str:
        with waiting():
            path = QFileDialog.getOpenFileName(parent, title, self.last_folder, file_filter)[0]
        return self._remember(path)

    def open_files(self, parent, title, file_filter) -> list[str]:
        with waiting():
            paths = QFileDialog.getOpenFileNames(parent, title, self.last_folder, file_filter)[0]
        self._remember(paths[0] if paths else "")
        return paths

    def save_file(self, parent, title, name, file_filter) -> str:
        """Path to write, or ''. The extension of the filter is added when the user leaves it out."""
        start = str(Path(self.last_folder) / name)
        with waiting():
            path = QFileDialog.getSaveFileName(parent, title, start, file_filter)[0]
        if path and not Path(path).suffix and "*." in file_filter:
            path += "." + file_filter.split("*.")[1].split(")")[0].split(" ")[0]
        return self._remember(path)

    def folder(self, parent, title) -> str:
        with waiting():
            path = QFileDialog.getExistingDirectory(parent, title, self.last_folder)
        if path:
            self.last_folder = path
        return path

    def text(self, parent, title, label) -> str | None:
        with waiting():
            value, accepted = QInputDialog.getText(parent, title, label)
        return value if accepted else None

    def choose(self, parent, title, label, items) -> int | None:
        """Position of the chosen item of a list, or None."""
        with waiting():
            value, accepted = QInputDialog.getItem(parent, title, label, items, 0, False)
        return items.index(value) if accepted else None


dialogs = Dialogs()


def save_first(parent, what, save) -> bool:
    """Ask what to do with changes that were not saved. False: stay in the window."""
    answer = dialogs.question(
        parent, "Changes not saved", f"{what}\n\nDo you want to save them before closing?",
        ["Save", "Don't save", "Cancel"], "Cancel",
    )
    return answer == "Don't save" or (answer == "Save" and save())


def save_line(parent, project, line) -> bool:
    """Save a line; when another window saved it meanwhile, the user decides. False: not saved, nothing changed."""
    try:
        with busy():
            project.save_line(line)
        return True
    except GravitasError as problem:
        if problem.code != "changedElsewhere":
            dialogs.error(parent, "Gravity line not saved", problem.message)
            return False
        text = f"{problem.message}\n\nIf you save this one, the changes made in the other window are lost."
    title = "Gravity line changed in another window"
    if dialogs.question(parent, title, text, ["Save this one", "Cancel"], "Cancel") == "Cancel":
        return False
    try:
        with busy():
            project.save_line(line, overwrite=True)
        return True
    except GravitasError as problem:
        dialogs.error(parent, "Gravity line not saved", problem.message)
        return False


def fixed_font() -> QFont:
    return theme.number_font(QApplication.font().pointSizeF())


def button(text, tag, action, tooltip="", primary=False) -> QPushButton:
    """Button whose object name is the tag of the MATLAB control, so that both programs can be compared.

    primary: the main action of the window, in full colour.
    """
    made = QPushButton(text)
    if primary:
        made.setProperty("kind", "primary")
    made.setObjectName(tag)
    made.setToolTip(tooltip)
    made.setAutoDefault(False)

    def pressed(checked=False):
        log.write("button", text, tag)
        action()

    made.clicked.connect(pressed)
    return made


def fill_list(widget: QListWidget, items, colours=None, backgrounds=None, current=None) -> None:
    """Fill a list without calling its selection signal. colours and backgrounds: {row: colour}.

    The rows are changed in place, never removed and made again: a list is also filled while a click on it is being
    processed, and without its rows it would move and mark another one.
    """
    items = list(items)
    widget.blockSignals(True)
    while widget.count() > len(items):
        widget.takeItem(widget.count() - 1)
    while widget.count() < len(items):
        widget.addItem(QListWidgetItem())
    for row, text in enumerate(items):
        item = widget.item(row)
        colour, background = (colours or {}).get(row), (backgrounds or {}).get(row)
        item.setText(text)
        font = QFont()
        if colour:
            font.setBold(True)
        item.setData(Qt.ItemDataRole.FontRole, font if colour else None)
        item.setData(Qt.ItemDataRole.BackgroundRole, QBrush(QColor(background)) if background else None)
        ink = theme.TEXT if background else colour
        item.setData(Qt.ItemDataRole.ForegroundRole, QBrush(QColor(ink)) if ink else None)
    row = current if current is not None and 0 <= current < widget.count() else -1
    if row != widget.currentRow() or row < 0:
        widget.setCurrentRow(row)
    widget.blockSignals(False)


def number(text) -> float:
    """Number typed by the user, or NaN; a decimal comma is not a number, so 9,8 is never read as 98."""
    try:
        return float(str(text).strip()) if "_" not in str(text) else float("nan")
    except ValueError:
        return float("nan")


def keep_on_screen(window, room=None):
    """A window that has just been shown fits in the screen, with its title and without going under the taskbar.
    room: free part of the screen (that of the window when it is not given)."""
    if room is None:
        if QApplication.platformName() == "offscreen":  # its screen of 800 x 800 is not real
            return
        room = window.screen().availableGeometry()
    if window.isMaximized() or window.isFullScreen():
        return
    frame, inside = window.frameGeometry(), window.geometry()
    extra_width, extra_height = frame.width() - inside.width(), frame.height() - inside.height()
    if frame.width() > room.width() or frame.height() > room.height():
        window.resize(
            min(inside.width(), room.width() - extra_width), min(inside.height(), room.height() - extra_height)
        )
        frame = window.frameGeometry()
    x = max(room.left(), min(frame.left(), room.left() + room.width() - frame.width()))
    y = max(room.top(), min(frame.top(), room.top() + room.height() - frame.height()))
    if (x, y) != (frame.left(), frame.top()):
        window.move(x, y)


class busy:
    """Wait cursor while something runs; it goes back to normal also after an error."""

    def __enter__(self):
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        # the cursor is drawn; clicks wait until the work ends, so that nothing starts in the middle of it
        QApplication.processEvents(QEventLoop.ProcessEventsFlag.ExcludeUserInputEvents)

    def __exit__(self, *_):
        QApplication.restoreOverrideCursor()


def show_unexpected_error(kind, value, trace) -> None:
    """An error nobody expected: say it with the text that helps to correct it, and keep the program open."""
    text = "".join(traceback.format_exception(kind, value, trace))
    print(text, file=sys.stderr)
    log.error(kind, value, trace)
    while QApplication.overrideCursor() is not None:
        QApplication.restoreOverrideCursor()
    parent = QApplication.activeWindow()
    dialogs.error(
        parent if isinstance(parent, QWidget) else None,
        "Unexpected error",
        "GRAVITAS found an error it does not know. Please send this text to the authors:\n\n" + text[-1800:],
    )
