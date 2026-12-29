"""Accidents: closing with changes, a program that is stopped, a full disk, damaged files, a project opened twice."""

import contextlib
import errno
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import psutil
import pytest
from conftest import EXAMPLE, control, press
from PySide6.QtWidgets import QDialog

from gravitas_adjust.core.coordinates import update_coordinates
from gravitas_adjust.core.errors import GravitasError
from gravitas_adjust.gui.absolute import AbsoluteWindow
from gravitas_adjust.gui.instruments import InstrumentsWindow
from gravitas_adjust.gui.line_window import FIRST_READING, LineWindow
from gravitas_adjust.gui.main_window import LOCK, MainWindow
from gravitas_adjust.gui.stations import StationsDialog
from gravitas_adjust.gui.statistics import StatisticsWindow
from gravitas_adjust.io import safe_files
from gravitas_adjust.io.project import Project
from gravitas_adjust.io.recovery import Recovery

LINE = "nd01-nd02-2026-03-02"


def contents(folder):
    """Every file of the project, without the copies and marks that the program makes for itself."""
    own = {"backup", "recovery", LOCK}
    return {
        p.relative_to(folder).as_posix(): p.read_bytes()
        for p in sorted(folder.rglob("*")) if p.is_file() and p.relative_to(folder).parts[0] not in own
    }


def change_line(main, answers, name=LINE, value="3530.000"):
    window = main.show_window(LineWindow)
    answers.give(name)
    press(window, "cmdOpenLine")
    window.instrument_list.setCurrentRow(0)
    window.direction_list.setCurrentRow(0)
    window.table.item(0, FIRST_READING).setText(value)
    assert window.changed
    return window


def first_reading(folder, name=LINE):
    line = next(line for line in Project.open(folder).lines if line.file_name == name)
    return line.observations[0].raw_data[0]


# --------------------------------------------------------- closing with changes
def edit_line(main, answers):
    change_line(main, answers)


def edit_statistics(main, answers):
    window = main.show_window(StatisticsWindow)
    window.line_list.setCurrentRow(2)
    window.instrument_list.setCurrentRow(0)
    window.toggle_instrument()


def edit_absolute(main, answers):
    window = main.show_window(AbsoluteWindow)
    window.ag_list.setCurrentRow(0)
    control(window, "txtAbsGrav").setText("980114.5")  # typed, without pressing Save value


UPDATED = ("Update the gravity lines", "Yes, update")


def edit_calibration(main, answers):
    window = main.show_window(InstrumentsWindow)
    table = main.project.instruments["g101"] * 1.01  # its lines are updated too, after two questions
    control(window, "txtCalibration").setPlainText("\n".join(f"{v:.3f}" for v in table))
    control(window, "txtCalibration").document().setModified(True)  # as when it is typed or pasted


@pytest.mark.parametrize("edit", [edit_line, edit_statistics, edit_absolute, edit_calibration])
@pytest.mark.parametrize("how", ["window", "program", "another project"])
def test_closing_with_changes_asks(example, answers, edit, how, tmp_path, saved_example):
    folder = example.project.folder
    before = contents(folder)
    edit(example, answers)
    window = example.windows[-1]
    other = tmp_path / "other"
    shutil.copytree(saved_example, other)
    act = {"window": window.close, "program": example.close, "another project": lambda: example.open_folder(other)}[how]

    answers.give("Cancel")
    act()
    answers.last("question", "Changes not saved")
    assert window in example.windows and window.isVisible() and example.isVisible()
    assert example.project.folder == folder and contents(folder) == before

    answers.give("Save", *(UPDATED if edit is edit_calibration else ()))
    act()
    assert not example.windows and contents(folder) != before


@pytest.mark.parametrize("edit", [edit_line, edit_statistics, edit_absolute, edit_calibration])
def test_dont_save_changes_nothing(example, answers, edit):
    before = contents(example.project.folder)
    edit(example, answers)
    answers.give("Don't save")
    example.windows[-1].close()
    assert not example.windows and contents(example.project.folder) == before


def test_closing_without_changes_does_not_ask(example, answers):
    window = example.show_window(LineWindow)
    answers.give(LINE)
    press(window, "cmdOpenLine")
    for kind in (StatisticsWindow, AbsoluteWindow, InstrumentsWindow):
        example.show_window(kind)
    example.close()
    assert not [s for s in answers.said if s[0] == "question"]


def test_line_kept_in_memory_is_also_asked(example, answers):
    window = change_line(example, answers)
    press(window, "cmdNew")  # the changed line waits in memory
    answers.give("Save")
    window.window().close()
    assert LINE[:9] in answers.last("question", "Changes not saved")
    assert first_reading(example.project.folder) == 3530


def test_new_line_already_saved_does_not_ask(example, answers):
    window = example.show_window(LineWindow)
    answers.give(EXAMPLE / f"lines_excel/{LINE}.xlsx", "Yes")
    press(window, "cmdLoad")
    press(window, "cmdSave")
    press(window, "cmdNew")
    window.window().close()
    assert answers.said[-1][1] == "Gravity line saved"


def test_stations_dialog_asks(example, answers):
    dialog = StationsDialog(example.project)
    dialog.boxes["height"].setText("111")
    dialog.boxes["height"].setModified(True)
    dialog.edited("height")
    answers.give("Cancel")
    dialog.reject()
    assert dialog.modified
    answers.give("Save")
    dialog.reject()
    assert dialog.result() == QDialog.DialogCode.Rejected and not dialog.modified
    assert Project.open(example.project.folder).stations[0].height == pytest.approx(111)


def test_another_gravimeter_with_a_calibration_not_saved(example, answers):
    table = np.round(example.project.instruments["g101"] * 1.01, 3)
    edit_calibration(example, answers)
    window = example.windows[-1].content
    window.drop.setCurrentIndex(1)
    answers.give("Cancel")
    window.selected()
    assert window.drop.currentText() == "g101" and window.unsaved()
    window.drop.setCurrentIndex(1)
    answers.give("Save", *UPDATED)
    window.selected()
    assert window.drop.currentText() == "g102" and not window.unsaved()
    assert list(Project.open(example.project.folder).instruments["g101"]) == list(table)


# ------------------------------------------------- the program stops suddenly
SESSION = """
import os, sys, time
from pathlib import Path
from gravitas_adjust.app import make_application
application = make_application()
from gravitas_adjust.gui import common, main_window
from gravitas_adjust.gui.absolute import AbsoluteWindow
from gravitas_adjust.gui.line_window import FIRST_READING, LineWindow
from gravitas_adjust.gui.statistics import StatisticsWindow
main = main_window.MainWindow()
main.drafts_timer.setInterval(50)
assert main.open_folder(sys.argv[1])
common.dialogs.choose = lambda *a: 0
window = main.show_window(LineWindow)
window.open_line()
window.instrument_list.setCurrentRow(0)
window.direction_list.setCurrentRow(0)
window.table.item(0, FIRST_READING).setText("3530.000")
statistics = main.show_window(StatisticsWindow)
statistics.line_list.setCurrentRow(2)
statistics.instrument_list.setCurrentRow(0)
statistics.toggle_instrument()
absolute = main.show_window(AbsoluteWindow)
absolute.ag_list.setCurrentRow(0)
absolute.gravity.setText("980114.5")
absolute.save_value()
from PySide6.QtCore import QTimer
QTimer.singleShot(1500, lambda: print("READY", flush=True))
application.exec()
"""


def kill(process):
    """Stop the program at once. On Windows python.exe of an environment only starts the real one, which lived some
    moments more with the project open (1 of 60 times on a real computer)."""
    family = [*psutil.Process(process.pid).children(recursive=True), process]
    for one in family:
        with contextlib.suppress(psutil.NoSuchProcess):
            one.kill()
    psutil.wait_procs(family[:-1], timeout=20)
    process.wait()


def test_killed_program_gives_the_work_back(main, answers, saved_example, tmp_path, request):
    folder = tmp_path / "project"
    shutil.copytree(saved_example, folder)
    before = contents(folder)
    process = subprocess.Popen([sys.executable, "-c", SESSION, str(folder)], stdout=subprocess.PIPE, text=True)
    request.addfinalizer(process.kill)  # also when the test fails: it does not stay running
    while process.stdout.readline().strip() != "READY":
        assert process.poll() is None
    assert not main.open_folder(folder)  # it is open in the other program
    answers.last("error", "Project already open")
    kill(process)

    answers.give("Recover")
    assert main.open_folder(folder)
    text = answers.last("question", "Work that was not saved")
    assert "line nd01-nd02" in text and "absolute gravity" in text and text.count("  - gravity line") == 2
    assert contents(folder) == before  # nothing in the project until the user saves
    lines = next(w.content for w in main.windows if isinstance(w.content, LineWindow))
    absolute = next(w.content for w in main.windows if isinstance(w.content, AbsoluteWindow))
    assert set(lines.unsaved_lines()) == {LINE, main.project.lines[2].file_name}
    assert absolute.values["nd01"][0] == 980114.5
    answers.give("Save", "Save")
    main.close()
    saved = Project.open(folder)
    assert first_reading(folder) == 3530 and saved.ag_stations[0].absolute_g == 980114.5
    assert not saved.lines[2].status[0].any()
    assert not (folder / "recovery").exists() and not (folder / LOCK).exists()


def test_new_line_is_recovered(example, answers, qtbot):
    window = example.show_window(LineWindow)
    path = EXAMPLE / f"lines_excel/{LINE}.xlsx"
    answers.give(path)
    press(window, "cmdLoad")
    example.keep_drafts()
    drafts = Recovery(example.project.folder)
    assert [d["file_name"] for d in drafts.found()] == [""]
    kept = {p: p.read_bytes() for p in drafts.folder.iterdir()}
    folder = example.project.folder
    answers.give("Don't save")
    example.close()
    assert not drafts.folder.exists()  # the user did not want it: nothing is offered later

    drafts.folder.mkdir()
    for p, data in kept.items():
        p.write_bytes(data)
    (drafts.folder / "damaged.json").write_text("{")
    second = MainWindow()
    qtbot.addWidget(second, before_close_func=lambda w: w.close_project_windows())
    answers.give("Recover")
    assert second.open_folder(folder)
    window = second.windows[-1].content
    assert len(window.line.observations) == 30 and not window.line.file_name
    answers.give("Don't save")
    second.close()


def test_discarded_work_is_not_offered_again(main, answers, saved_example, tmp_path):
    folder = tmp_path / "project"
    shutil.copytree(saved_example, folder)
    draft = {"format": "gravitas-draft", "kind": "ag_values", "values": {"nd01": [1, 1]}}
    Recovery(folder).keep({"absolute_gravity": draft})
    answers.give("Discard")
    assert main.open_folder(folder)
    assert not (folder / "recovery").exists() and not main.windows
    main.open_folder(folder)


# --------------------------------------------------------- writing the files
STOPPED = """
import os, sys
from gravitas_adjust.core.coordinates import update_coordinates
from gravitas_adjust.io import safe_files
from gravitas_adjust.io.project import Project
count, stop = 0, int(sys.argv[3])
def tick(real):
    def act(*a, **k):
        global count
        count += 1
        if count == stop:
            os._exit(9)
        return real(*a, **k)
    return act
project = Project.open(sys.argv[1])
safe_files._write_new = tick(safe_files._write_new)
safe_files._replace = tick(safe_files._replace)
update_coordinates(project, sys.argv[2], apply=True, overwrite_heights=True)
print(count)
"""


@pytest.fixture
def moved(saved_example, tmp_path):
    """Project, and a coordinate file that raises two stations 1 m: it changes several lines and project.json."""
    folder = tmp_path / "project"
    shutil.copytree(saved_example, folder)
    shutil.rmtree(folder / "backup", ignore_errors=True)
    rows = []
    for row in (EXAMPLE / "station_coordinates_gnss.txt").read_text().splitlines():
        words = row.split()
        if words[0] in ("nd01", "nd08"):
            rows.append(" ".join([*words[:2], *(f"{float(v) * (1 + 1 / 6.37e6):.4f}" for v in words[2:5])]))
    path = tmp_path / "coordinates.txt"
    path.write_text("\n".join(rows))
    return folder, path


def heights(folder):
    """Heights of the two stations in the database and in every line that uses them, relative to the first ones."""
    project = Project.open(folder)
    places = [project.stations, *(line.stations for line in project.lines)]
    return {(s.name, round(s.height)) for stations in places for s in stations if s.name in ("nd01", "nd08")}


def test_stopped_in_the_middle_changes_all_or_nothing(moved, tmp_path):
    folder, path = moved
    old = heights(folder)
    done = tmp_path / "done"
    shutil.copytree(folder, done)
    result = subprocess.run([sys.executable, "-c", STOPPED, str(done), str(path), "0"], capture_output=True, text=True)
    steps, new = int(result.stdout), heights(done)
    assert steps > 20 and new != old and len(old) == len(new) == 2
    seen = set()
    for stop in range(1, steps + 1):
        trial = tmp_path / f"stop{stop}"
        shutil.copytree(folder, trial)
        run = subprocess.run([sys.executable, "-c", STOPPED, str(trial), str(path), str(stop)], capture_output=True)
        assert run.returncode == 9
        found = heights(trial)
        assert found in (old, new), f"stopped at step {stop}: a mixture of old and new heights"
        assert not list(trial.rglob("*.json.new")) or all("backup" in p.parts for p in trial.rglob("*.json.new"))
        assert not (trial / safe_files.PENDING).exists()
        seen.add(found == new)
        shutil.rmtree(trial)
    assert seen == {True, False}


@pytest.mark.parametrize("function", ["_write_new", "_replace", "_keep_previous"])
def test_disk_full_changes_nothing(moved, monkeypatch, function):
    """The disk fills at every possible moment of a change of many files."""
    folder, path = moved
    project, before = Project.open(folder), contents(folder)
    memory = [vars(s).copy() for s in project.stations]
    real, state = getattr(safe_files, function), {"count": 0, "stop": 0}

    def full(*arguments):
        state["count"] += 1
        if state["count"] == state["stop"]:
            raise OSError(errno.ENOSPC, "No space left on device")
        return real(*arguments)

    monkeypatch.setattr(safe_files, function, full)
    for stop in range(1, 200):
        state.update(count=0, stop=stop)
        try:
            update_coordinates(project, path, apply=True, overwrite_heights=True)
            break
        except GravitasError as problem:
            assert "No space left" in problem.message
        assert contents(folder) == before, f"{function} {stop}"
        assert [vars(s) for s in project.stations] == memory
    assert stop > 5 and contents(folder) != before


def test_line_window_after_a_full_disk(example, answers, monkeypatch):
    window = change_line(example, answers)
    before = contents(example.project.folder)

    def full(*_):
        raise OSError(errno.ENOSPC, "No space left on device")

    with monkeypatch.context() as patch:
        patch.setattr(safe_files, "_write_new", full)
        press(window, "cmdSave")
        assert "No space left" in answers.last("error", "Gravity line not saved")
        answers.give("Save")
        window.window().close()  # it could not be saved: the window stays
    assert window.changed and example.windows and contents(example.project.folder) == before
    press(window, "cmdSave")
    assert first_reading(example.project.folder) == 3530


def test_import_stopped_is_not_a_project(tmp_path, monkeypatch, saved_example):
    from gravitas_adjust.io import matlab_project

    source = tmp_path / "matlab"
    (source / "lines").mkdir(parents=True)
    (source / "instruments").mkdir()
    (source / "database.mat").touch()
    (source / "lines" / "a.mat").touch()
    monkeypatch.setattr(matlab_project, "read_database", lambda p: ([], [], "x"))
    line = Project.open(saved_example).lines[0]
    line.file_name = "a"
    monkeypatch.setattr(matlab_project, "read_line", lambda p: line)

    def fail(*_):
        raise GravitasError("write", "disk full")

    with monkeypatch.context() as patch:
        patch.setattr(Project, "_write_line", fail)
        with pytest.raises(GravitasError):
            Project.import_matlab(source, tmp_path / "new")
    assert sorted(p.name for p in tmp_path.iterdir()) == ["matlab"]
    project = Project.import_matlab(source, tmp_path / "new")
    assert project.folder == tmp_path / "new" and Project.open(tmp_path / "new").lines[0].file_name == "a"


# --------------------------------------------------------------- damaged files
def test_previous_version_of_a_damaged_file(main, answers, saved_example, tmp_path):
    folder = tmp_path / "project"
    shutil.copytree(saved_example, folder)
    project = Project.open(folder)
    line = project.lines[0].deep_copy()
    line.comments = "second version"
    project.save_line(line)
    path = project.line_path(line)
    path.write_bytes(path.read_bytes()[:200])
    answers.give("Cancel")
    assert not main.open_folder(folder) and not (folder / LOCK).exists()
    assert path.stat().st_size == 200
    answers.give("Use the previous version")
    assert main.open_folder(folder)
    assert f"lines/{path.name}" in answers.last("question", "Damaged project files")
    assert main.project.lines[0].comments == "" and len(main.project.lines) == 16
    assert [p.stat().st_size for p in (folder / "backup" / "damaged").iterdir()] == [200]


def test_lost_project_file(main, answers, saved_example, tmp_path):
    folder = tmp_path / "project"
    shutil.copytree(saved_example, folder)
    project = Project.open(folder)
    project.description = "Second"
    project.save_database()
    (folder / "project.json").unlink()
    answers.give("Use the previous version")
    assert main.open_folder(folder) and len(main.project.stations) == 60


def test_damaged_without_a_previous_version(main, answers, saved_example, tmp_path):
    folder = tmp_path / "project"
    shutil.copytree(saved_example, folder)
    shutil.rmtree(folder / "backup", ignore_errors=True)
    path = next((folder / "lines").iterdir())
    path.write_text("{}")
    assert not main.open_folder(folder)
    assert path.name in answers.last("error", "Damaged project files")


# ------------------------------------------------------ the same project twice
def test_project_open_twice(example, answers, qtbot):
    second = MainWindow()
    qtbot.addWidget(second)
    folder = example.project.folder
    assert not second.open_folder(folder) and second.project is None
    answers.last("error", "Project already open")
    assert example.open_folder(folder)  # the same window can read it again
    example.close()
    assert second.open_folder(folder)
    second.close()
    assert not (folder / LOCK).exists()


def test_project_open_on_another_computer(main, answers, saved_example, tmp_path):
    folder = tmp_path / "project"
    shutil.copytree(saved_example, folder)
    (folder / LOCK).write_text("99999\npython\nother-computer\n\n\n")
    answers.give("Cancel")
    assert not main.open_folder(folder) and (folder / LOCK).exists()
    answers.give("Open anyway")
    assert main.open_folder(folder)
    assert "other-computer" in answers.last("question", "Project open on another computer")


@pytest.mark.skipif(sys.platform == "win32" or not hasattr(os, "geteuid") or os.geteuid() == 0, reason="permissions")
def test_read_only_folder(main, answers, saved_example, tmp_path):
    folder = tmp_path / "project"
    shutil.copytree(saved_example, folder)
    places = [folder, folder / "lines", folder / "instruments"]
    for place in places:
        place.chmod(0o555)
    try:
        assert main.open_folder(folder)
        answers.last("warning", "Read-only project")
        window = change_line(main, answers)
        press(window, "cmdSave")
        assert "cannot be written" in answers.last("error", "Gravity line not saved")
        main.keep_drafts()  # not possible either, and it is not an error
    finally:
        for place in places:
            place.chmod(0o755)


def test_drafts_are_written_by_the_timer(example, answers, qtbot):
    assert example.drafts_timer.isActive()
    example.drafts_timer.setInterval(30)
    change_line(example, answers)
    folder = Path(example.project.folder) / "recovery"
    qtbot.waitUntil(lambda: (folder / f"line_{LINE}.json").is_file(), timeout=5000)
    first = (folder / f"line_{LINE}.json").stat().st_mtime_ns
    time.sleep(0.1)
    qtbot.wait(200)
    assert (folder / f"line_{LINE}.json").stat().st_mtime_ns == first  # the same work is not written again


# --------------------------------------------------------------- the same line in two windows
def two_windows(example):
    from gravitas_adjust.gui.statistics import StatisticsWindow

    lines, statistics = example.show_window(LineWindow), example.show_window(StatisticsWindow)
    lines.set_line(example.project.lines[0].deep_copy(), True)
    lines.comments.setPlainText("written in the window of the line")
    line = statistics.lines[0].deep_copy()
    line.status[0, 1] = False
    statistics.lines[0] = line
    statistics.changed.add(0)
    return lines, statistics


def test_line_changed_in_two_windows(example, answers):
    lines, statistics = two_windows(example)
    assert lines._write()
    answers.give("Cancel")
    statistics.save()
    assert "changed and saved in another window" in answers.last("question", "Gravity line changed in another window")
    assert Project.open(example.project.folder).lines[0].comments.startswith("written") and statistics.changed == {0}
    answers.give("Save this one")
    statistics.save()
    again = Project.open(example.project.folder).lines[0]
    assert again.comments == "" and not again.status[0, 1] and not statistics.changed
    statistics.changed.add(0)
    statistics.save()  # the same window again: no question
    assert not statistics.changed and len([s for s in answers.said if s[0] == "question"]) == 2


def test_coordinates_updated_while_a_line_is_open(example, answers):
    lines, _ = two_windows(example)
    new = lines.line.stations[0].copy()
    new.update_coordinates(type(new).from_coordinates("", new.lat, new.lon, new.height + 2))
    example.project.update_stations([new])
    assert lines._write()  # no question: the window did not lose anything
    project = Project.open(example.project.folder)
    stations = [*project.stations, *(s for line in project.lines for s in line.stations)]
    heights = {round(s.height, 6) for s in stations if s.name == new.name}
    assert heights == {round(new.height, 6)} and project.lines[0].comments.startswith("written")


def test_gravimeters_change_while_a_line_is_open(example, answers):
    import numpy as np
    from gravitas_adjust.gui.instruments import InstrumentsWindow

    lines, instruments = example.show_window(LineWindow), example.show_window(InstrumentsWindow)
    answers.give("g200")
    instruments.create()
    assert "g200" in lines.names and lines.instrument_list.count() == 4
    example.project.instruments["g200"] = np.arange(80) * 100.0
    line = example.project.lines[0].deep_copy()
    for o in line.observations:
        o.instrument = "g200"
    line.instruments = ["g200"]
    lines.line = line
    instruments.delete()
    assert "open in the window" in answers.last("error", "Gravimeter in use")
    lines.line = type(line)()
    answers.give("Remove")
    instruments.delete()
    assert "g200" not in lines.names and lines.instrument_list.count() == 3


def test_adjustment_says_that_the_project_changed(example, answers):
    from gravitas_adjust.gui.adjust import AdjustWindow

    w = example.show_window(AdjustWindow)
    w.adjust()
    assert not [s for s in answers.said if s[1] == "The project changed"]
    line = example.project.lines[0].deep_copy()
    example.project.save_line(line)
    w.adjust()
    assert [s[0] for s in answers.said if s[1] == "The project changed"] == ["notice"]


def test_half_files_of_a_stopped_write_are_cleaned(saved_example, tmp_path):
    """A program killed while it writes leaves .new files, also in the folder of the previous versions."""
    folder = tmp_path / "project"
    shutil.copytree(saved_example, folder)
    before = contents(folder)
    for place in ("", "lines", "instruments", "backup", "backup/lines", "backup/instruments"):
        (folder / place).mkdir(parents=True, exist_ok=True)
        (folder / place / "half.json.new").write_text("{")
    Project.open(folder)
    assert not list(folder.rglob("*.new"))
    assert contents(folder) == before


@pytest.mark.parametrize("name", ["project.json", "lines/nd01-nd02-2026-03-02.json"])
def test_file_in_use_is_not_a_damaged_file(saved_example, tmp_path, monkeypatch, name):
    """Windows: a file held for a moment by another program is read again; held for longer, its older version is not
    offered as if the file were damaged."""
    folder = tmp_path / "project"
    shutil.copytree(saved_example, folder)
    line = Project.open(folder).lines[0]
    line.comments = "changed"
    Project.open(folder).save_line(line, overwrite=True)  # there is a previous version that could be offered
    before = contents(folder)
    real, tries = Path.read_bytes, []

    def held(path, for_ever):
        if path == folder / name:
            tries.append(path)
            if for_ever or len(tries) < 4:
                raise PermissionError(errno.EACCES, "Permission denied")
        return real(path)

    monkeypatch.setattr(safe_files.sys, "platform", "win32")
    monkeypatch.setattr(safe_files.time, "sleep", lambda seconds: None)
    monkeypatch.setattr(Path, "read_bytes", lambda path: held(path, False))
    assert len(Project.open(folder).lines) == 16 and len(tries) == 4
    monkeypatch.setattr(Path, "read_bytes", lambda path: held(path, True))
    with pytest.raises(GravitasError) as problem:
        Project.open(folder)
    assert problem.value.code == "held" and "damaged" not in problem.value.message
    monkeypatch.undo()
    assert contents(folder) == before


def test_file_of_a_newer_version_is_not_replaced(saved_example, tmp_path):
    folder = tmp_path / "project"
    shutil.copytree(saved_example, folder)
    path = folder / "lines" / "nd01-nd02-2026-03-02.json"
    path.write_text(path.read_text(encoding="utf-8").replace('"version": 1', '"version": 99'), encoding="utf-8")
    with pytest.raises(GravitasError) as problem:
        Project.open(folder)
    assert problem.value.code == "version" and "update the program" in problem.value.message
