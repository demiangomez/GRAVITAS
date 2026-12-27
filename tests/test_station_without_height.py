"""A station with a height of 0 m has a height; a station without height is another thing."""

import json

from conftest import control, press
from PySide6.QtWidgets import QApplication

from gravitas_adjust.core.coordinates import update_coordinates
from gravitas_adjust.core.station import Station, ellipsoidal_to_xyz, find_station
from gravitas_adjust.gui.stations import StationsDialog
from gravitas_adjust.io.project import Project
from gravitas_adjust.io.solution import SolutionRow, filter_rows


def reopened(project):
    return Project.open(project.folder)


def test_what_is_a_height():
    assert not Station.from_coordinates("a", 40.0, -83.0, 0.0).has_height  # as in the line files
    assert Station.from_coordinates("a", 40.0, -83.0, 0.2).has_height
    assert Station.from_coordinates("a", 40.0, -83.0, 0.0, has_height=True).has_height
    x, y, z = ellipsoidal_to_xyz(0.7, -1.4, 0.0)
    assert Station.from_coordinates("a", x, y, z).has_height
    assert Station.from_coordinates("a", 40.0, -83.0, 0.0, has_height=True).copy().has_height


def test_zero_height_is_saved_and_goes_to_the_lines(example):
    project = example.project
    name = project.lines[0].stations[0].name
    old = find_station(project.stations, name)
    project.update_stations([Station.from_coordinates(name, old.lat, old.lon, 0.0, has_height=True)])
    again = reopened(project)
    assert find_station(again.stations, name).has_height
    assert all(s.has_height for line in again.lines for s in line.stations)
    path = project.folder / "project.json"  # a project of an earlier version: zero is not known
    content = json.loads(path.read_text())
    (record,) = [s for s in content["stations"] if s["name"] == name]
    assert record.pop("has_height") is True
    path.write_text(json.dumps(content))
    assert not find_station(reopened(project).stations, name).has_height


def test_a_file_does_not_replace_a_height_of_zero(example, tmp_path):
    station = example.project.stations[0]
    path = tmp_path / "file.txt"
    path.write_text(f"{station.name} 2026 {station.x} {station.y} {station.z}\n")
    station.height = 0.0
    assert update_coordinates(example.project, path)[0][0].status == "conflict: has height"
    station.has_height = False
    rows, summary = update_coordinates(example.project, path)
    assert rows[0].status == "to update" and f"(1): {station.name}." in summary


def test_the_output_keeps_a_height_near_zero():
    def row(name, height, has_height):
        return SolutionRow(name, 40.0, -83.0, height, 980000.0, 0.01, 0.0, 0.0, -30.0, has_height)

    rows = [row("a", 0.0, True), row("b", 0.3, True), row("c", 0.0, False)]
    kept, text = filter_rows(rows, no_height=True)
    assert [r.station for r in kept] == ["a", "b"] and "1 with no ellipsoidal height" in text


def test_the_box_of_the_height(example, answers):
    station = example.project.stations[0]
    station.height, station.has_height = 0.0, False
    station.update_coordinates(Station.from_coordinates("", station.lat, station.lon, 0.0))
    dialog = StationsDialog(example.project, parent=example)

    def type_in(tag, text):
        box = control(dialog, tag)
        box.setText(text)
        box.setModified(True)
        box.editingFinished.emit()
        QApplication.processEvents()

    dialog.list.setCurrentRow([s.name for s in dialog.stations].index(station.name))
    height = control(dialog, "txtHeight")
    assert height.text() == ""
    press(dialog, "cmdXYZ2LLA")  # nothing was typed in X, Y, Z
    press(dialog, "cmdLLA2XYZ")
    type_in("txtLat", f"{station.lat + 0.001:.8f}")
    assert not dialog.station().has_height and height.text() == ""
    type_in("txtHeight", "0")
    assert dialog.station().has_height and height.text() == "0.000"
    type_in("txtHeight", "abc")
    assert "Nothing was changed" in answers.last("error", "Coordinates not changed")
    assert height.text() == "0.000"
    type_in("txtHeight", "")
    assert not dialog.station().has_height
    dialog.deleteLater()
