#!/usr/bin/env python3
"""Use: robot_of_the_windows.py OUT_FOLDER [--actions N | --hours H] [--seed K] [--look N] [--fault NAME]

Robot of the windows of GRAVITAS, on the example network (synthetic data only), without a screen.

Every step acts on one control of a visible window: a click, a double click, the keyboard, text (good and bad), a file
(good, damaged, of another kind, or none), closing a window, also while something runs. The controls used least go first.
It fails when there is an unexpected error, when the windows do not answer for more than 1 s or
the program is stuck for 120 s, when the project on the disk cannot be opened again, or when closed dialogs stay in memory.
Every N actions (--look) one window, with a size at random, is checked: texts that touch or are cut, squashed graphs.
The memory is written every 500 actions. --seed chooses the actions. Output: robot.log (actions), findings.txt, controls.csv, memory.csv.
"""

import argparse
import csv
import faulthandler
import gc
import os
import random
import shutil
import sys
import threading
import time
import traceback
from collections import Counter
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("out", type=Path)
parser.add_argument("--actions", type=int, default=0)
parser.add_argument("--hours", type=float, default=0)
parser.add_argument("--seed", type=int, default=1)
parser.add_argument("--slow", type=float, default=1, help="how many times slower this computer is (shared machines)")
parser.add_argument("--fault", choices=["error", "freeze", "damage", "idle", "keep", "cover"])
parser.add_argument("--look", type=int, default=0)
options = parser.parse_args()
OUT = options.out.resolve()
shutil.rmtree(OUT / "work", ignore_errors=True)
(OUT / "work").mkdir(parents=True)
os.environ |= {"QT_QPA_PLATFORM": "offscreen", "GRAVITAS_DATA": str(OUT / "work" / "user"), "GRAVITAS_NO_DOWNLOAD": "1"}
HERE = Path(__file__).resolve().parents[1]
if os.environ.get("ROBOT_INSTALLED") != "1":
    sys.path.insert(0, str(HERE / "src"))

import psutil  # noqa: E402
import shiboken6  # noqa: E402
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg  # noqa: E402
from PySide6.QtCore import QEvent, QPoint, Qt, QTimer  # noqa: E402
from PySide6.QtGui import QAction, QDesktopServices  # noqa: E402
from PySide6.QtTest import QTest  # noqa: E402
from PySide6.QtWidgets import (  # noqa: E402
    QAbstractButton,
    QAbstractItemView,
    QApplication,
    QComboBox,
    QDateTimeEdit,
    QDialog,
    QFileDialog,
    QLabel,
    QLineEdit,
    QMenu,
    QPlainTextEdit,
    QWidget,
)

import gravitas_adjust  # noqa: E402
from gravitas_adjust.app import make_application  # noqa: E402
from gravitas_adjust.core.errors import GravitasError  # noqa: E402
from gravitas_adjust.gui import background  # noqa: E402
from gravitas_adjust.io import geoid_download, session_log  # noqa: E402
from gravitas_adjust.io.project import Project  # noqa: E402

chance = random.Random(options.seed)
EXAMPLE = Path(gravitas_adjust.__file__).parent / "data" / "example"
FROZEN = 1.0 * options.slow  # s
MATPLOTLIB = "inside matplotlib"  # its window Customize and its zoom: counted, but they are not of GRAVITAS
work = OUT / "work"
log = open(OUT / "robot.log", "w", encoding="utf-8")
findings, used, seen, memory = [], Counter(), {}, []
WORDS = [
    "",
    " ",
    "0",
    "-1",
    "9.81",
    "9,81",
    "1e400",
    "nan",
    "abc",
    "nd01",
    "ND02",
    "x" * 300,
    "áé漢字",
    "978000.123",
    "0.02",
    "45.5",
    "2026-03-02",
    "../..",
    "%s{}",
    "3000\n3100.5\n3205",
    "1 2 3\n4 5 6",
]


def finding(kind, text):
    findings.append((kind, text))
    with open(OUT / "findings.txt", "a", encoding="utf-8") as stream:
        stream.write(f"=== {kind} after {count} actions\n{text}\n")


# ------------------------------------------------------------------ files that the robot chooses
def make_files():
    folder = work / "files"
    shutil.copytree(EXAMPLE, folder / "good")
    good = [p for p in (folder / "good").rglob("*") if p.is_file()]
    bad = folder / "bad"
    bad.mkdir()
    for k, path in enumerate(good):
        content = bytearray(path.read_bytes())
        (bad / f"cut_{k}{path.suffix}").write_bytes(content[: len(content) // 2])
        for _ in range(20):
            content[chance.randrange(len(content))] = chance.randrange(256)
        (bad / f"changed_{k}{path.suffix}").write_bytes(content)
    for suffix in (".xlsx", ".txt", ".zip", ".sum"):
        (bad / f"empty{suffix}").write_bytes(b"")
    return good, sorted(bad.iterdir())


def some_file(title, filters):
    kind = chance.random()
    if kind < 0.15:
        return ""
    if kind < 0.35:
        return str(chance.choice(BAD))
    fit = [p for p in GOOD if p.suffix in filters] or GOOD
    if "solution" in filters:
        fit = sorted((work / "written").glob("*.txt")) or [EXAMPLE / "expected_solution.txt"]
    if "tablet" in title.lower():
        fit = [p for p in fit if "log4g" in str(p)] or fit
    return str(chance.choice(fit))


def some_target(title, name, filters):
    if chance.random() < 0.15:
        return ""
    folder = chance.choice([work / "written", work / "written", work / "written", work / "no_such_folder", locked])
    return str(folder / f"{chance.randrange(8)}_{Path(name).name or 'file.txt'}")


QFileDialog.getOpenFileName = staticmethod(
    lambda parent, title="", folder="", filters="", *a, **k: (some_file(title, filters), "")
)
QFileDialog.getOpenFileNames = staticmethod(
    lambda parent, title="", folder="", filters="", *a, **k: (
        [p for _ in range(chance.randrange(4)) if (p := some_file(title, filters))],
        "",
    )
)
QFileDialog.getSaveFileName = staticmethod(
    lambda parent, title="", name="", filters="", *a, **k: (some_target(title, name, filters), "")
)
QFileDialog.getExistingDirectory = staticmethod(
    lambda *a, **k: str(
        chance.choice(
            [
                work / "project",
                work / "project",
                work / "project",
                work / "new" / str(chance.randrange(5)),
                work / "files" / "bad",
                "",
            ]
        )
    )
)
QDesktopServices.openUrl = staticmethod(lambda url: False)


def no_internet(progress):
    for k in range(200):
        progress(k, 200, "downloading")
        time.sleep(0.01)
    raise GravitasError("geoidDownload", "no internet")


geoid_download.download_grid = no_internet


# ---------------------------------------------------------------------------- program
def new_project():
    shutil.rmtree(work / "project", ignore_errors=True)
    shutil.copytree(work / "original", work / "project")


def open_program():
    from gravitas_adjust.gui.main_window import MainWindow

    global main
    if main is not None:
        main.deleteLater()
    main = MainWindow()  # before opening the project, which may ask something
    main.show()
    main.open_folder(work / "project")


def unexpected(kind, value, trace):
    finding(
        "UNEXPECTED ERROR", "".join(traceback.format_exception(kind, value, trace)) + "\nlast: " + " <- ".join(last[::-1])
    )
    program_hook(kind, value, trace)


def watch():
    """From another thread: where the program is while the windows do not answer."""
    main_thread = threading.main_thread().ident
    while True:
        time.sleep(0.05)
        if time.perf_counter() - heart[0] > 0.7 * FROZEN and not where:
            frames = traceback.extract_stack(sys._current_frames()[main_thread])
            where.extend(f"{Path(f.filename).name}:{f.lineno} {f.name}\n" for f in frames[-14:])


def beat():
    now = time.perf_counter()
    if now - heart[0] > FROZEN and count > 3:
        finding(
            MATPLOTLIB if "fedit" in "".join(where) or "figure_edit" in "".join(where) else "FROZEN",
            f"{now - heart[0]:.2f} s; " + "".join(where) + "\nlast: " + " <- ".join(last[::-1]),
        )
    heart[0] = now
    where.clear()


# ---------------------------------------------------------------------------- actions
def name_of(widget, window):
    text = widget.text() if isinstance(widget, (QAbstractButton, QAction)) else ""
    title = type(getattr(window, "content", window)).__name__
    return f"{title}:{widget.objectName() or text or type(widget).__name__}"


def controls(window):
    found = []
    kinds = (QAbstractButton, QLineEdit, QComboBox, QAbstractItemView, QPlainTextEdit, QDateTimeEdit)
    # never findChildren(QWidget): dialogs that were closed then stay in memory (0.8 KB per action, 2026-12-28)
    every = [QWidget] if options.fault == "keep" else [*kinds, FigureCanvasQTAgg]
    for widget in [w for kind in every for w in window.findChildren(kind)]:
        inside = isinstance(widget.parent(), (QComboBox, QDateTimeEdit)) or isinstance(widget, QMenu)
        if (
            isinstance(widget, kinds)
            and widget.isVisible()
            and widget.isEnabled()
            and not inside
            and widget.window() is window
        ):
            found.append(widget)
        elif widget.objectName() == "axMap" or type(widget).__name__ == "FigureCanvasQTAgg":
            if widget.isVisible() and widget.window() is window:
                found.append(widget)
    if hasattr(window, "menuBar") and QApplication.activeModalWidget() is None:
        for action in window.findChildren(QAction):
            if (
                action.objectName().startswith(("mnu", "cmd"))
                and action.isEnabled()
                and all(m.isEnabled() for m in getattr(window, "project_menus", []) if action in m.actions())
            ):
                found.append(action)
    return found


def act(widget, how):
    """how: a number from 0 to 1 that chooses between the ways to use this control."""
    left, area = Qt.MouseButton.LeftButton, None if isinstance(widget, QAction) else widget
    if isinstance(widget, QAction):
        widget.trigger()
    elif isinstance(widget, QAbstractButton):
        if how < 0.6:
            QTest.mouseClick(widget, left)
        elif how < 0.75:
            QTest.mouseDClick(widget, left)
        else:
            widget.setFocus()
            QTest.keyClick(widget, Qt.Key.Key_Space)
    elif isinstance(widget, QAbstractItemView):
        area = widget.viewport()
        point = QPoint(chance.randrange(max(area.width(), 1)), chance.randrange(max(min(area.height(), 400), 1)))
        if how < 0.5:
            QTest.mouseClick(area, left, Qt.KeyboardModifier.NoModifier, point)
        elif how < 0.7:
            QTest.mouseDClick(area, left, Qt.KeyboardModifier.NoModifier, point)
        elif how < 0.8:
            QTest.keyClicks(widget, chance.choice(["3205.5", "x", "0", "nd"]))
            QTest.keyClick(widget, Qt.Key.Key_Return)
        else:
            QTest.keyClick(
                widget,
                chance.choice(
                    [Qt.Key.Key_Down, Qt.Key.Key_Up, Qt.Key.Key_End, Qt.Key.Key_Space, Qt.Key.Key_Home, Qt.Key.Key_Delete]
                ),
            )
    elif isinstance(widget, QComboBox):
        if widget.count():
            widget.setFocus()
            QTest.keyClick(widget, chance.choice([Qt.Key.Key_Down, Qt.Key.Key_Up, Qt.Key.Key_Home, Qt.Key.Key_End]))
    elif isinstance(widget, (QLineEdit, QPlainTextEdit)):
        widget.setFocus()
        widget.selectAll()
        text = chance.choice(WORDS)
        if type(widget.window()).__name__ == "FormDialog":  # of matplotlib, which does not check what is written
            text = chance.choice(["0", "1.5", "abc", "name"])
        if isinstance(widget, QLineEdit):
            widget.del_() if not widget.isReadOnly() else None
            text = text.replace("\n", " ")[:40]
            QTest.keyClicks(widget, text) if text.isascii() else widget.insert(text)
            QTest.keyClick(widget, chance.choice([Qt.Key.Key_Return, Qt.Key.Key_Tab]))
        elif not widget.isReadOnly():
            widget.insertPlainText(text)
    elif isinstance(widget, QDateTimeEdit):
        widget.setFocus()
        QTest.keyClick(widget, chance.choice([Qt.Key.Key_Up, Qt.Key.Key_Down, Qt.Key.Key_5]))
    else:  # a map or a graph
        point = QPoint(chance.randrange(max(widget.width(), 1)), chance.randrange(max(widget.height(), 1)))
        QTest.mouseMove(widget, point)
        QTest.mouseClick(widget, chance.choice([left, Qt.MouseButton.RightButton]), Qt.KeyboardModifier.NoModifier, point)


def step():
    if finished() and not background.running():
        application.exit(0)
        return
    # before the action, which may open a window that waits for its answer; slowly while the program works
    QTimer.singleShot(20 if background.running() else 0, step)
    faulthandler.dump_traceback_later(120, exit=True, file=stuck)
    # not while the program saves: the copy of the folder would be of the middle of a change
    if count // 500 != checked[0] and not background.running():
        checked[0] = count // 500
        check()
    modal = QApplication.activeModalWidget()
    cursor = QApplication.overrideCursor()
    if modal is None and cursor is not None and cursor.shape() == Qt.CursorShape.WaitCursor:
        time.sleep(0.002)  # inside common.busy: the clicks of a person wait there until the work ends, so the robot too
        return
    windows = (
        [modal]
        if modal
        else [
            w
            for w in QApplication.topLevelWidgets()
            if w.isVisible() and not isinstance(w, QMenu) and w.windowType() != Qt.WindowType.ToolTip
        ]
    )
    if not windows or (modal is None and not main.isVisible()):
        if modal is None and depth[0] == 0:
            record("open again")
            inside(open_program)
        else:
            time.sleep(0.002)
        return
    if options.look and count // options.look != looked[0] and not background.running():
        looked[0] = count // options.look
        seen_window = chance.choice(windows)
        inside(lambda: look(seen_window))
        return
    window = chance.choice(windows)
    if chance.random() < (0.04 if window is not main else 0.004):
        record(f"close {type(getattr(window, 'content', window)).__name__}")
        inside(window.close)
        return
    if modal and chance.random() < 0.05:
        record("Escape")
        inside(lambda: QTest.keyClick(modal, Qt.Key.Key_Escape))
        return
    found = controls(window)
    if not found:
        time.sleep(0.002)
        return
    names = [name_of(w, window) for w in found]
    seen.update(dict.fromkeys(names, True))
    least = min(used[n] for n in names)
    k = (
        chance.choice([i for i, n in enumerate(names) if used[n] == least])
        if chance.random() < 0.5
        else chance.randrange(len(found))
    )
    used[names[k]] += not background.running() or modal is not None
    how = chance.random()
    record(f"{names[k]} {how:.2f}")
    if options.fault == "error" and count == 300 and not findings:
        raise RuntimeError("fault put on purpose")
    if options.fault == "freeze" and count == 300 and not findings:
        time.sleep(1.5 * options.slow)
    if options.fault != "idle" or count < 300:
        inside(lambda: act(found[k], how))


def look(window):
    """How the window is drawn, with another size (not smaller than the program allows)."""
    if not isinstance(window, QDialog):
        least = window.minimumSizeHint().expandedTo(window.minimumSize())
        window.resize(max(least.width(), chance.randint(900, 1700)), max(least.height(), chance.randint(620, 1050)))
    if options.fault == "cover" and count > 100 and window.findChildren(QAbstractButton):
        label = QLabel("A label put on purpose on the window", window)
        label.setGeometry(0, 0, 5000, 5000)
        label.show()
    title = window.windowTitle() or type(window).__name__
    for problem in window_problems(window, f"{title} {window.width()}x{window.height()}"):
        finding("BADLY DRAWN", f"{problem}\nlast: " + " <- ".join(last[::-1]))
        window.grab().save(str(OUT / f"badly_drawn_{len(findings)}.png"))
    looks[0] += 1
    heart[0] = time.perf_counter()  # the check is of the robot, not of the program


def inside(action):
    """An action may wait inside a message; the program is opened again only when no action is waiting."""
    depth[0] += 1
    try:
        action()
    except RuntimeError as problem:
        if "already deleted" not in str(problem):  # the window was closed by the same action
            raise
    finally:
        depth[0] -= 1


def record(text):
    global count, ignored
    if background.running() and not text.startswith("QProgressDialog"):
        ignored += 1  # the program does nothing with it while it works: it is tried, but it is not an action
        log.write(f"ignored {text}\n")
        return
    count += 1
    last.append(text)
    del last[:-12]
    log.write(f"{count} {text}\n")
    log.flush()


def finished():
    return (options.actions and count >= options.actions) or (options.hours and time.time() - began > 3600 * options.hours)


def files_open():
    process = psutil.Process()
    return process.num_handles() if sys.platform == "win32" else process.num_fds()


def check():
    """The project on the disk opens, and the memory is written."""
    if options.fault == "damage" and count >= 500:
        next((work / "project" / "lines").glob("*.json")).write_text("{")
    copy = work / "copy"
    shutil.rmtree(copy, ignore_errors=True)
    # the changes that are not saved are written from another thread: their .new files can go while the folder is copied
    shutil.copytree(work / "project", copy, ignore=shutil.ignore_patterns("*.new"))
    try:
        found = Project.open(copy)
        known = {s.name: s for s in found.stations}
        for line in found.lines:
            for s in line.stations:
                if s.name in known and abs(s.height - known[s.name].height) + abs(s.lat - known[s.name].lat) > 1e-6:
                    finding(
                        "COORDINATES OF A LINE DIFFER",
                        f"{line.file_name} {s.name} {s.height} {known[s.name].height}\nlast: " + " <- ".join(last[::-1]),
                    )
                    new_project()
                    return
    except GravitasError as problem:
        finding("PROJECT CANNOT BE OPENED", f"{problem.message}\nlast: " + " <- ".join(last[::-1]))
    QApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)
    memory.append(
        (
            count,
            round((time.time() - began) / 60, 1),
            round(psutil.Process().memory_info().rss / 1e6),
            len(QApplication.allWidgets()),
            len(QApplication.topLevelWidgets()),
            files_open(),
        )
    )
    with open(OUT / "memory.csv", "w", newline="") as stream:
        csv.writer(stream).writerows([("actions", "minutes", "MB", "widgets", "windows", "open_files"), *memory])
    with open(OUT / "controls.csv", "w", newline="") as stream:
        csv.writer(stream).writerows(sorted((n, used[n]) for n in seen))
    heart[0] = time.perf_counter()  # the check is of the robot, not of the program


checked, looked, looks, where = [0], [0], [0], []
count, ignored = 0, 0
last, heart, depth, began = [], [time.perf_counter()], [0], time.time()
(OUT / "findings.txt").unlink(missing_ok=True)
stuck = open(OUT / "stuck.txt", "w")
GOOD, BAD = make_files()
(work / "written").mkdir()
locked = work / "read_only"
locked.mkdir()
locked.chmod(0o555)
application = make_application()
program_hook = sys.excepthook
sys.excepthook = unexpected
# matplotlib prints the errors of the mouse on a graph and goes on: here they are findings too
traceback.print_exc = lambda *a, **k: finding(
    "ERROR IN A GRAPH" if "gravitas_adjust" in traceback.format_exc() else MATPLOTLIB,
    traceback.format_exc() + "\nlast: " + " <- ".join(last[::-1]),
)
application.setQuitOnLastWindowClosed(False)
session_log.log.start("robot")
write_in_the_log, done = session_log.log.write, [0]


def count_what_is_done(*values, **options_of_the_log):
    """What the program itself says that it did: an independent count, so that a robot that does nothing is seen."""
    done[0] += 1
    write_in_the_log(*values, **options_of_the_log)


session_log.log.write = count_what_is_done

# the finished project of the example, made by the tests
sys.path.insert(0, str(HERE / "tests"))
import conftest  # noqa: E402
from layout_check import window_problems  # noqa: E402


class Folder:
    def mktemp(self, name):
        return work


made = getattr(conftest.saved_example, "__wrapped__", None) or conftest.saved_example.__pytest_wrapped__.obj
made(Folder()).rename(work / "original")
os.chdir(work)  # the names without a folder that the robot types
new_project()
main = None
open_program()
pulse = QTimer(interval=20)
pulse.timeout.connect(beat)
heart[0] = time.perf_counter()
pulse.start()
threading.Thread(target=watch, daemon=True).start()
QTimer.singleShot(0, step)
application.exec()
faulthandler.cancel_dump_traceback_later()
check()
locked.chmod(0o755)
never = [n for n in seen if not used[n]]
print(
    f"{count} actions, {ignored} more while the program worked, "
    f"{done[0]} in its log, {len(seen)} controls, {len(never)} never used {never[:10]}, "
    f"memory {memory[0][2]} to {memory[-1][2]} MB, "
    f"{looks[0]} windows looked at, {(time.time() - began) / 60:.1f} min"
)
if done[0] < 0.25 * count:  # measured: 0.52 to 0.58
    finding("ROBOT THAT DOES NOTHING", f"{count} actions, but the program wrote only {done[0]} lines in its log")
gc.collect()
stay = Counter(type(o).__name__ for o in gc.get_objects() if isinstance(o, QDialog) and not shiboken6.isValid(o))
if sum(stay.values()) > 10:  # measured in 1500 actions: 0 of 444 dialogs, and 74 of 203 with the fault "keep"
    finding("CLOSED DIALOGS STAY IN MEMORY", str(dict(stay)))
kinds = Counter(kind for kind, _ in findings)
own = [kind for kind, _ in findings if kind != MATPLOTLIB]
print("ROBOT:", f"PASS ({len(findings)} inside matplotlib)" if not own else f"FAIL {dict(kinds)}", flush=True)
os._exit(int(bool(own)))
