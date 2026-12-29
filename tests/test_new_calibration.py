"""A new calibration of a gravimeter reaches the lines that were already saved, after two confirmations."""

import errno

import numpy as np
import pytest
from conftest import EXAMPLE, LINES, TABLET, control, press
from scipy.interpolate import CubicSpline

from gravitas_adjust.core.coordinates import update_coordinates
from gravitas_adjust.core.import_line import import_sheets
from gravitas_adjust.core.line import GravityLine
from gravitas_adjust.gui.adjust import AdjustWindow
from gravitas_adjust.gui.instruments import InstrumentsWindow
from gravitas_adjust.gui.line_window import LineWindow
from gravitas_adjust.gui.statistics import StatisticsWindow
from gravitas_adjust.io.line_file import read_line_file
from gravitas_adjust.io.project import Project

UPDATE, SURE = "Update the gravity lines", "Yes, update"


def contents(folder):
    return {p.name: p.read_bytes() for kind in ("lines", "instruments") for p in (folder / kind).glob("*.json")}


def paste(main, table, name="g101"):
    w = main.show_window(InstrumentsWindow)
    w.fill(name)
    control(w, "txtCalibration").setPlainText("\n".join(f"{v:.3f}" for v in table))
    control(w, "txtCalibration").document().setModified(True)
    return w


def curve(main, factor=1.01, name="g101"):
    return np.round(main.project.instruments[name] * factor, 3)


def values(line, name):
    i = line.instruments.index(name)
    return line.deltas[i], line.residuals[i], line.drifts[i]


def test_the_lines_are_as_if_they_were_imported_with_the_new_calibration(example, answers, tmp_path):
    table = curve(example)
    w = paste(example, table)
    answers.give(UPDATE, SURE)
    press(w, "cmdSave")
    questions = [s for s in answers.said if s[0] == "question"]
    assert [q[1] for q in questions] == ["Update the saved gravity lines?", "Are you sure?"]
    assert "16 saved gravity lines" in questions[0][2] and "cannot be undone" in questions[1][2]

    new = Project.create(tmp_path / "imported_again", "")
    for name, old in example.project.instruments.items():
        new.instruments[name] = table if name == "g101" else old
        new.save_instrument(name)
    for name in LINES + TABLET:
        line = GravityLine()
        import_sheets(line, new, *read_line_file(EXAMPLE / f"{name}.xlsx", "excel" if name in LINES else "log4g"), name)
        new.save_line(line)
    update_coordinates(new, EXAMPLE / "station_coordinates_gnss.txt", apply=True)
    saved = Project.open(example.project.folder)
    assert np.array_equal(saved.instruments["g101"], table) and len(saved.lines) == len(new.lines) == 16
    for a, b in zip(sorted(saved.lines, key=lambda v: v.file_name), sorted(new.lines, key=lambda v: v.file_name)):
        assert a.file_name == b.file_name and a.instruments == b.instruments
        assert [o.reduced_g for o in a.observations] == pytest.approx([o.reduced_g for o in b.observations], abs=1e-9)
        for name in a.instruments:
            for x, y in zip(values(a, name), values(b, name)):
                np.testing.assert_allclose(x, y, atol=1e-8)


def test_only_that_gravimeter_changes_and_what_was_edited_stays(example, answers):
    line = example.project.lines[0].deep_copy()
    o = next(o for o in line.observations if o.instrument == "g101")
    line.set_reading(o, 0, o.raw_data[0] + 0.02, example.project.instruments["g101"])
    line.status[line.instruments.index("g101"), 2] = False
    line.update_design()
    line.comments = "edited"
    example.project.save_line(line)
    before = Project.open(example.project.folder).lines[0]
    w = paste(example, curve(example))
    answers.give(UPDATE, SURE)
    press(w, "cmdSave")
    after = Project.open(example.project.folder).lines[0]
    assert after.comments == "edited" and np.array_equal(after.status, before.status)
    assert [o.raw_data for o in after.observations] == [o.raw_data for o in before.observations]
    for name in before.instruments:
        same = np.allclose(values(after, name)[0], values(before, name)[0], atol=1e-9)
        assert same == (name != "g101")


@pytest.mark.parametrize("given", [("Cancel",), (UPDATE, "Cancel")])
def test_cancel_in_either_question_changes_nothing(example, answers, given):
    before, old = contents(example.project.folder), example.project.instruments["g101"].copy()
    lines = list(example.project.lines)
    w = paste(example, curve(example))
    answers.give(*given)
    press(w, "cmdSave")
    assert contents(example.project.folder) == before
    assert np.array_equal(example.project.instruments["g101"], old) and example.project.lines == lines
    assert w.unsaved()  # what was pasted is still in the window
    answers.give("Don't save")
    w.window().close()


def test_the_tide_and_the_offset_of_the_saved_values_stay(example, answers):
    """Projects of earlier versions: the saved value has another tide. A new calibration must not change that part."""
    table, new = example.project.instruments["g101"], curve(example)
    line = example.project.lines[0]
    found = [o for o in line.observations if o.instrument == "g101"]
    for k, o in enumerate(found):
        o.reduced_g += 0.1 + 0.01 * k
    before = [o.reduced_g for o in found]
    w = paste(example, new)
    answers.give(UPDATE, SURE)
    press(w, "cmdSave")
    after = [o.reduced_g for o in Project.open(example.project.folder).lines[0].observations if o.instrument == "g101"]
    counter = 100.0 * np.arange(len(table))
    expected = [CubicSpline(counter, new)(o.reading) - CubicSpline(counter, table)(o.reading) for o in found]
    assert np.array(after) - np.array(before) == pytest.approx(np.array(expected), abs=1e-9)


def test_an_incomplete_table_can_be_completed(example, answers):
    """A project of MATLAB can have a gravimeter whose table was cut after its lines were saved."""
    table = np.round(example.project.instruments["g101"], 3)  # as the window shows it
    example.project.save_calibration("g101", table, example.project.lines_to_recalibrate("g101", table))
    good = [o.reduced_g for o in example.project.lines[0].observations]
    example.project.instruments["g101"] = table[:5]
    w = paste(example, table)
    answers.give(UPDATE, SURE)
    press(w, "cmdSave")
    saved = Project.open(example.project.folder)
    assert np.array_equal(saved.instruments["g101"], table)
    assert [o.reduced_g for o in saved.lines[0].observations] == pytest.approx(good, abs=1e-9)


def test_no_question_when_no_line_changes(example, answers):
    before = contents(example.project.folder)
    w = example.show_window(InstrumentsWindow)
    w.fill("g101")
    press(w, "cmdSave")  # the same table
    assert contents(example.project.folder) == before
    assert not [s for s in answers.said if s[0] == "question"]


def test_the_table_is_not_rounded_when_it_was_not_changed(example, answers):
    table = example.project.instruments["g101"] + 0.0004 * (np.arange(len(example.project.instruments["g101"])) > 0)
    example.project.save_calibration("g101", table, example.project.lines_to_recalibrate("g101", table))
    w = example.show_window(InstrumentsWindow)
    w.fill("g101")
    press(w, "cmdSave")
    assert np.array_equal(Project.open(example.project.folder).instruments["g101"], table)


def test_readings_outside_the_new_table(example, answers):
    before = contents(example.project.folder)
    w = paste(example, curve(example)[:5])
    press(w, "cmdSave")
    text = answers.last("error", "Calibration not saved")
    assert "from 0 to 400" in text and "station nd01" in text and "Nothing was saved" in text
    assert contents(example.project.folder) == before


@pytest.mark.parametrize("kind", [LineWindow, StatisticsWindow])
def test_lines_open_with_changes_stop_it(example, answers, kind):
    window = example.show_window(kind)
    if kind is LineWindow:
        window.set_line(example.project.lines[0].deep_copy(), True)
        window.changed = True
    else:
        window.line_list.setCurrentRow(0)
        window.instrument_list.setCurrentRow(0)
        window.toggle_instrument()
    before = contents(example.project.folder)
    w = paste(example, curve(example))
    press(w, "cmdSave")
    assert example.project.lines[0].line_name in answers.last("error", "Calibration not saved")
    assert contents(example.project.folder) == before


def test_open_windows_show_the_new_values(example, answers):
    lines, statistics = example.show_window(LineWindow), example.show_window(StatisticsWindow)
    adjust = example.show_window(AdjustWindow)
    lines.set_line(example.project.lines[0].deep_copy(), True)
    statistics.line_list.setCurrentRow(0)
    old = lines.line.deltas[lines.line.instruments.index("g101")].copy()
    w = paste(example, curve(example))
    answers.give(UPDATE, SURE)
    press(w, "cmdSave")
    for line in (lines.line, statistics.lines[0]):
        assert not np.allclose(line.deltas[line.instruments.index("g101")], old, atol=1e-4)
    lines.line.comments = "after"
    assert lines._write()  # the window has the newest version: no question about another window
    adjust.adjust()
    assert [s for s in answers.said if s[1] == "The project changed"]


def test_disk_that_cannot_be_written(example, answers, monkeypatch):
    """All the files change or none does."""
    from gravitas_adjust.io import safe_files

    before, old = contents(example.project.folder), example.project.instruments["g101"].copy()
    real, count = safe_files._replace, [0]

    def full(source, target):
        count[0] += 1
        if count[0] == 6:
            raise OSError(errno.ENOSPC, "No space left on device")
        return real(source, target)

    monkeypatch.setattr(safe_files, "_replace", full)
    w = paste(example, curve(example))
    answers.give(UPDATE, SURE)
    press(w, "cmdSave")
    assert "No space left" in answers.last("error", "Calibration not saved")
    assert contents(example.project.folder) == before and np.array_equal(example.project.instruments["g101"], old)
