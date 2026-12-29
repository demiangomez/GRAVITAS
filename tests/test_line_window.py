"""Every control of the line window, with its messages."""

from datetime import datetime, timedelta

import numpy as np
import pytest
from conftest import EXAMPLE, control, press
from openpyxl import load_workbook
from PySide6.QtCore import Qt

from gravitas_adjust.core.observation import Direction
from gravitas_adjust.gui.line_window import FIRST_READING, OFFSET, STATION, TIME, LineWindow


@pytest.fixture
def window(example, answers):
    window = example.show_window(LineWindow)
    answers.give("nd01-nd02-2026-03-02")
    press(window, "cmdOpenLine")
    select(window, "g101", 0)
    return window


def select(window, instrument, direction):
    window.instrument_list.setCurrentRow(window.names.index(instrument))
    window.direction_list.setCurrentRow(direction)


def test_lists_and_table(window):
    assert window.heading.text() == "Gravity Line - modifying: nd01-nd02"
    assert [window.delta_list.item(k).text() for k in range(window.delta_list.count())] == [
        "sy01-nd01", "sy02-sy01", "sy03-sy02", "nd02-sy03"
    ]
    assert window.table.rowCount() == 5
    for k, o in enumerate(window.observations):
        assert window.table.item(k, STATION).text() == o.station.name
        assert window.table.item(k, FIRST_READING + 3).text() == f"{np.mean(o.raw_data):.3f}"
    window.table.setCurrentCell(2, 0)
    assert "sy02" in window.station_group.title() and window.boxes["lat"].isReadOnly()


def test_reading(window, answers):
    o = window.observations[1]
    before = o.reduced_g
    window.table.item(1, FIRST_READING).setText(f"{o.raw_data[0] + 3:.3f}")
    assert window.observations[1] is o and o.reduced_g == pytest.approx(before + 1, abs=0.02)
    window.table.item(1, FIRST_READING).setText("35x9")
    assert "is not a number" in answers.last("warning", "Reading not changed")
    kept = list(o.raw_data), o.reduced_g
    window.table.item(1, FIRST_READING).setText("999999")
    answers.last("warning", "Reading not changed")
    assert (list(o.raw_data), o.reduced_g) == kept


def test_offset(window, answers):
    o = window.observations[1]
    before = o.reduced_g, o.station.offset
    window.table.item(1, OFFSET).setText(f"{o.station.offset + 1:.3f}")
    assert abs(o.reduced_g - before[0]) == pytest.approx(0.3086, abs=2e-3)
    window.table.item(1, OFFSET).setText("a")
    assert "(offset in m)" in answers.last("warning", "Offset not changed")


def test_time(window, dialog_script):
    from PySide6.QtCore import QDate, QDateTime, QTime

    o = window.observations[1]
    new = o.timestamp + timedelta(minutes=7)
    dialog_script.append(
        lambda d: (d.box.setDateTime(QDateTime(QDate(new.year, new.month, new.day), QTime(new.hour, new.minute))),
                   d.accept())
    )
    window.change_cell(1, TIME)
    assert o.timestamp == new and window.table.item(1, TIME).text() == f"{new:%Y-%m-%d %H:%M}"
    dialog_script.append(lambda d: d.reject())
    window.change_cell(1, TIME)
    assert o.timestamp == new


def test_active_and_residuals(window):
    window.table.item(1, 8).setCheckState(Qt.CheckState.Unchecked)
    line = window.line
    assert not line.status[0, 1] and line.status[1:].all()
    assert window.table.item(1, 8).checkState() == Qt.CheckState.Unchecked
    window.table.item(1, 8).setCheckState(Qt.CheckState.Checked)
    assert line.status.all()


def test_delete_and_insert(window, answers, dialog_script):
    window.table.setCurrentCell(1, 0)
    answers.give("No")
    press(window, "cmdDelete")
    assert window.table.rowCount() == 5
    window.table.setCurrentCell(1, 0)
    answers.give("Yes")
    press(window, "cmdDelete")
    assert [o.station.name for o in window.observations] == ["nd01", "sy02", "sy03", "nd02"]

    def choose(dialog):
        dialog.fill("sy01")
        press(dialog, "cmdSelect")

    dialog_script.append(choose)
    press(window, "cmdInsert")
    new = window.observations[-1]
    assert new.station.name == "sy01" and new.raw_data == [0, 0, 0]
    assert new.timestamp > window.observations[-2].timestamp
    window.table.item(4, FIRST_READING).setText("3539.5")  # the readings that are still 0 take the same value
    assert new.raw_data == [3539.5] * 3
    window.table.item(4, FIRST_READING).setText("3540")
    assert new.raw_data == [3540, 3539.5, 3539.5]
    window.direction_list.setCurrentRow(-1)
    press(window, "cmdInsert")
    assert answers.last("warning") == "Please select an instrument and a direction"


def test_copy_and_flip_of_one_way_line(window, answers, dialog_script):
    line = window.line
    line.delete_observations([o for o in line.observations if o.direction is Direction.REVERSE])
    line.compute_deltas()
    window.refresh()
    answers.give("Yes")
    dialog_script.append(lambda d: d.accept())
    press(window, "cmdCopy")
    forward = line.select("g101", Direction.FORWARD)
    reverse = line.select("g101", Direction.REVERSE)
    assert [o.station.name for o in reverse] == [o.station.name for o in forward][::-1]
    assert reverse[0].timestamp.replace(second=0) == forward[-1].timestamp.replace(second=0)
    steps = [b.timestamp - a.timestamp for a, b in zip(forward, forward[1:])]
    assert [b.timestamp - a.timestamp for a, b in zip(reverse, reverse[1:])] == steps[::-1]


def test_clone(window, answers):
    line = window.line
    line.delete_observations([o for o in line.observations if o.instrument == "g103"])
    line.compute_deltas()
    answers.give("g101", "g103")
    press(window, "cmdClone")
    assert len(line.select("g103", Direction.FORWARD)) == 5 and line.status.shape == (3, 5)
    answers.give("g101", "g102")
    press(window, "cmdClone")
    assert answers.last("error", "Clone not done").startswith("Gravimeter g102 is already in this gravity line")
    window.project.instruments["empty"] = np.zeros(1)
    window.names = sorted(window.project.instruments)
    answers.give("g101", "empty")
    press(window, "cmdClone")
    assert "outside the calibration table of gravimeter empty" in answers.last("error", "Clone not done")
    assert "empty" not in line.instruments


def test_replace_station(window, answers, dialog_script):
    answers.give("Yes")
    dialog_script.append(lambda d: (d.fill("sy02"), press(d, "cmdSelect")))
    window.change_cell(1, STATION)
    assert "already a member of this gravity line" in answers.last("warning", "Benchmark not replaced")
    answers.give("Yes")
    dialog_script.append(lambda d: (d.fill("sy20"), press(d, "cmdSelect")))
    window.change_cell(1, STATION)
    assert "sy01" not in {o.station.name for o in window.line.observations}
    assert sum(o.station.name == "sy20" for o in window.line.observations) == 6


def test_unsaved_changes(window, answers):
    window.comments.setPlainText("windy")
    answers.give("nd02-nd03-2026-03-03")
    press(window, "cmdOpenLine")
    assert "kept in memory until you close" in answers.last("notice", "Gravity line closed")
    answers.give("nd01-nd02-2026-03-02")
    press(window, "cmdOpenLine")
    assert window.line.comments == "windy" and window.changed
    press(window, "cmdSave")
    folder = window.project.folder
    from gravitas_adjust.io.project import Project

    assert Project.open(folder).lines[0].comments == "windy"


def test_new_line_questions(window, answers):
    press(window, "cmdNew")
    press(window, "cmdSave")
    assert "nothing to save" in answers.last("error", "Gravity line not saved")
    path = EXAMPLE / "lines_excel/nd01-nd02-2026-03-02.xlsx"
    answers.give(path)
    press(window, "cmdLoad")
    answers.give("No")
    press(window, "cmdSave")
    assert "already exists. Overwrite?" in answers.last("question", "Save line")
    answers.give("Cancel")
    press(window, "cmdNew")
    assert window.line.line_name == "nd01-nd02"
    answers.give("Yes", "Yes")
    press(window, "cmdNew")
    assert not window.line.observations and len(window.project.lines) == 16


def test_plots(window):
    for tag in ("optRaw", "optLineTimes", "optDeltas"):
        control(window, tag).setChecked(True)
        assert window.figure.axes and window.figure.axes[0].lines
    control(window, "optLineTimes").setChecked(True)
    both = len(window.figure.axes[0].lines)
    control(window, "chkBothDirs").setChecked(False)
    assert window.figure.axes[0].lines and len(window.figure.axes[0].lines) <= both
    press(window, "cmdCompare")
    assert window.comparison.figure.axes


def changed_file(tmp_path, change):
    book = load_workbook(EXAMPLE / "lines_excel/nd01-nd02-2026-03-02.xlsx")
    change(book)
    path = tmp_path / "changed.xlsx"
    book.save(path)
    return path


def cell(sheet, row, column, value):
    sheet.cell(row, column).value = value


@pytest.mark.parametrize(
    "change, title, text",
    [
        (lambda b: setattr(b["g101-F"], "title", "g101"), "Gravity line not imported", "Sheet names that GRAVITAS does not"),
        (lambda b: setattr(b["g101-F"], "title", "g999-F"), "Gravity line not imported", "calibration file for gravimeter g999"),
        (lambda b: cell(b["g101-F"], 2, 1, "abc"), "Gravity line not imported", "not 4 characters long"),
        (lambda b: cell(b["g101-F"], 2, 2, "02/03/2026 13:00"), "Gravity line not imported", "yyyy-mm-dd HH:MM"),
        (lambda b: [cell(b["g101-F"], 2, c, 99999) for c in (5, 6, 7)], "Gravity line not imported", "outside the calibration"),
        (lambda b: cell(b["g101-F"], 2, 8, "x"), "Import warnings", "not numbers (0 m was used)"),
        (lambda b: cell(b["g101-F"], 2, 8, 1.5), "Import warnings", "Offsets in the file you are loading differ"),
        (lambda b: cell(b["g101-F"], 2, 3, 41), "Import warnings", "Coordinates in the file you are loading differ"),
    ],
)
def test_file_problems(window, answers, tmp_path, change, title, text):
    answers.give(changed_file(tmp_path, change))
    window.set_line(type(window.line)(), False)
    press(window, "cmdLoad")
    kind = "error" if title == "Gravity line not imported" else "warning"
    assert text in " ".join(answers.last(kind, title).split())
    assert bool(window.line.observations) == (kind == "warning")
    window.set_line(type(window.line)(), False)


def test_second_file_of_another_date(window, answers):
    answers.give(EXAMPLE / "lines_excel/nd02-nd03-2026-03-03.xlsx")
    press(window, "cmdLoad")
    text = answers.last("warning", "Import warnings")
    assert "different date" in text and "were not added" in text


def test_tablet_refusals(window, answers, dialog_script):
    answers.give(EXAMPLE / "lines_excel/nd02-nd03-2026-03-03.xlsx")
    press(window, "cmdLoadFromTablet")
    assert 'must be "LINE-STRUCT"' in answers.last("error", "Invalid File")

    def refused(dialog):
        texts = [dialog.table.item(0, k).text() for k in range(1, 7)]
        assert texts == ["nd05", "nd06", "g101", "synthetic", "2026-03-06", "CLOSED"]
        press(dialog, "LoadButton")
        assert answers.last("error", "Empty selection") == "No gravity lines selected"
        dialog.table.item(0, 7).setCheckState(Qt.CheckState.Checked)
        press(dialog, "LoadButton")
        answers.last("error", "Invalid Gravity Line Selection")
        dialog.reject()

    dialog_script.append(refused)
    answers.give(EXAMPLE / "lines_log4g/nd05-nd06-2026-03-06.xlsx")
    press(window, "cmdLoadFromTablet")


def test_speed_is_never_zero(window):
    station = window.line.stations[0]
    for o in window.line.observations:
        o.timestamp = datetime(2026, 1, 1)
    assert window._next_time("g101", Direction.FORWARD, station) > datetime(2026, 1, 1)


def test_station_of_another_gravimeter_only(window, answers):
    """A line with one gravimeter: a new benchmark for another one is not inserted (robot, 2026-12-28: the line broke)."""
    line = window.line
    line.delete_observations([o for o in line.observations if o.instrument != "g101"])
    assert line.instruments == ["g101"]
    new = line.observations[0].copy()
    new.instrument, new.station = "g102", next(s for s in window.project.stations if s.name == "sy30").copy()
    said, before = [], [s.name for s in line.stations]
    assert not line.add_observation(new, said.append)
    assert "is not part of the other" in said[0] and line.instruments == ["g101"]
    assert [s.name for s in line.stations] == before
    new.instrument = "g101"  # for the gravimeter of the line it is inserted
    assert line.add_observation(new, said.append) and "sy30" in [s.name for s in line.stations]
