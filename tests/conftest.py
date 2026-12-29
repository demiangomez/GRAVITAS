import os
import sys

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")  # never a window on the screen of the user
if sys.platform == "win32" and os.environ["QT_QPA_PLATFORM"] == "offscreen":
    # without a screen Qt finds no fonts in Windows and draws boxes: the widths are not the real ones (2026-12-28)
    os.environ.setdefault("QT_QPA_FONTDIR", os.path.join(os.environ.get("SystemRoot", r"C:\Windows"), "Fonts"))
os.environ["GRAVITAS_NO_DOWNLOAD"] = "1"
os.environ.setdefault("QT_API", "pyside6")

import shutil  # noqa: E402
from importlib.resources import files  # noqa: E402
from pathlib import Path  # noqa: E402

import pytest  # noqa: E402
from PySide6.QtWidgets import QDialog, QPushButton, QWidget  # noqa: E402

from gravitas_adjust.gui import common  # noqa: E402

EXAMPLE = Path(str(files("gravitas_adjust"))) / "data" / "example"
LINES = [f"lines_excel/{n}" for n in (
    "nd01-nd02-2026-03-02", "nd02-nd03-2026-03-03", "nd03-nd04-2026-03-04", "nd04-nd05-2026-03-05",
    "nd05-nd07-2026-03-10", "nd07-nd08-2026-03-11", "nd09-nd10-2026-03-14", "nd02-sy47-2026-03-16")]
TABLET = [f"lines_log4g/{n}" for n in (
    "nd05-nd06-2026-03-06", "nd06-nd01-2026-03-07", "nd01-nd04-2026-03-08", "nd03-sy25-2026-03-09",
    "nd08-nd04-2026-03-12", "nd05-nd09-2026-03-13", "nd10-nd01-2026-03-15", "nd08-sy50-2026-03-17")]


class Answers:
    """Answers the messages and file dialogs, and keeps what the program said. A question without answer is a failure."""

    def __init__(self):
        self.said = []  # (kind, title, text)
        self.next = []

    def give(self, *answers):
        self.next += answers

    def _answer(self, kind, title):
        assert self.next, f"nobody answers the {kind} '{title}'"
        return self.next.pop(0)

    def info(self, parent, title, text):
        self.said.append(("info", title, text))

    def tell(self, parent, title, text, careful=False):
        self.said.append(("notice", title, text))

    def warning(self, parent, title, text):
        self.said.append(("warning", title, text))

    def error(self, parent, title, text):
        self.said.append(("error", title, text))

    def question(self, parent, title, text, buttons, default):
        self.said.append(("question", title, text))
        answer = self._answer("question", title)
        assert answer in buttons and default in buttons
        return answer

    def open_file(self, parent, title, file_filter):
        return str(self._answer("file dialog", title))

    def open_files(self, parent, title, file_filter):
        answer = self._answer("file dialog", title)
        return [str(p) for p in (answer if isinstance(answer, list) else [answer] if answer else [])]

    def save_file(self, parent, title, name, file_filter):
        return str(self._answer("file dialog", title))

    def folder(self, parent, title):
        return str(self._answer("folder dialog", title))

    def text(self, parent, title, label):
        return self._answer("text box", title)

    def choose(self, parent, title, label, items):
        answer = self._answer("list", title)
        return None if answer is None else items.index(answer)

    def last(self, kind, title=None):
        """Text of the last message, which must be of this kind and title."""
        assert self.said, "nothing was said"
        assert self.said[-1][0] == kind and title in (None, self.said[-1][1]), self.said[-1]
        return self.said[-1][2]


@pytest.fixture
def answers(monkeypatch):
    made = Answers()
    for name in ("tell", "info", "warning", "error", "question", "open_file", "open_files",
                 "save_file", "folder", "text", "choose"):
        monkeypatch.setattr(common.dialogs, name, getattr(made, name))
    yield made
    assert not made.next, f"answers that nobody asked for: {made.next}"


@pytest.fixture
def dialog_script(monkeypatch):
    """Scripts for the dialogs of the program (stations, tablet, save, date): each one runs instead of exec."""
    scripts = []

    def run(self):
        assert scripts, f"nobody answers the dialog {self.windowTitle()}"
        self.show()
        scripts.pop(0)(self)
        return self.result()

    monkeypatch.setattr(QDialog, "exec", run)
    yield scripts
    assert not scripts, "a dialog was expected and did not open"


@pytest.fixture(autouse=True)
def own_folder(tmp_path_factory, monkeypatch):
    monkeypatch.setenv("GRAVITAS_DATA", str(tmp_path_factory.mktemp("user")))


@pytest.fixture(scope="session")
def qapp():
    """The application as the program makes it, with its fonts and colours."""
    import sys

    from gravitas_adjust.app import make_application

    made = make_application()
    sys.excepthook = sys.__excepthook__
    return made


@pytest.fixture
def main(qtbot, answers):
    from gravitas_adjust.gui.main_window import MainWindow

    window = MainWindow()
    qtbot.addWidget(window, before_close_func=lambda w: w.close_project_windows())  # without questions
    window.show()
    yield window


def press(window, tag):
    found = window.findChildren(QPushButton, tag)
    assert len(found) == 1, f"{len(found)} buttons {tag}"
    assert found[0].isEnabled(), f"{tag} is greyed out"
    found[0].click()


def control(window, tag):
    found = window.findChildren(QWidget, tag)
    assert len(found) == 1, f"{len(found)} controls {tag}"
    return found[0]


def menu(main, tag):
    from PySide6.QtGui import QAction

    found = main.findChildren(QAction, tag)
    assert len(found) == 1 and found[0].isEnabled()
    found[0].trigger()


@pytest.fixture(scope="session")
def saved_example(tmp_path_factory):
    """The example project, made with the functions of the program (the windows have their own test)."""
    import numpy as np

    from gravitas_adjust.core.coordinates import update_coordinates
    from gravitas_adjust.core.import_line import import_sheets
    from gravitas_adjust.core.line import GravityLine
    from gravitas_adjust.core.station import find_station
    from gravitas_adjust.io.line_file import read_line_file

    from gravitas_adjust.io.project import Project

    folder = tmp_path_factory.mktemp("example") / "project"
    folder.mkdir()
    project = Project.create(folder, "Example")
    for path in sorted((EXAMPLE / "instruments").glob("*.txt")):
        project.instruments[path.stem] = np.loadtxt(path)
        project.save_instrument(path.stem)
    for name in LINES + TABLET:
        line = GravityLine()
        kind = "excel" if name in LINES else "log4g"
        import_sheets(line, project, *read_line_file(EXAMPLE / f"{name}.xlsx", kind), name)
        project.save_line(line)
    update_coordinates(project, EXAMPLE / "station_coordinates_gnss.txt", apply=True)
    project.ag_stations = []
    for row in (EXAMPLE / "absolute_gravity_stations.csv").read_text().splitlines()[1:]:
        name, gravity, uncertainty = row.split(",")
        station = find_station(project.stations, name)
        station.absolute_g, station.uncertainty = float(gravity), float(uncertainty)
        project.ag_stations.append(station)
    project.save_database()
    return folder


@pytest.fixture
def example(main, saved_example, tmp_path):
    """Main window with a copy of the example project open."""
    folder = tmp_path / "project"
    shutil.copytree(saved_example, folder)
    assert main.open_folder(folder)
    return main
