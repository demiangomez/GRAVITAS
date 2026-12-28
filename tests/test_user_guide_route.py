"""The example network from an empty folder to the solution, only through the windows, as in the user guide."""

import numpy as np
from conftest import EXAMPLE, LINES, TABLET, control, menu, press
from PySide6.QtCore import Qt

from gravitas_adjust.gui.adjust import AdjustWindow, solution_rows
from gravitas_adjust.gui.line_window import LineWindow
from gravitas_adjust.io.solution import read_solution


def test_route(main, answers, dialog_script, tmp_path, qtbot):
    folder = tmp_path / "example_project"
    folder.mkdir()
    dialog_script.append(lambda d: (d.description.setText("GRAVITAS example network"), d.accept()))
    answers.give(folder, "Yes")
    menu(main, "mnuSetWorkingFolder")
    assert main.project.description == "GRAVITAS example network"
    menu(main, "mnuGravityLine")
    assert "no gravimeter calibrations" in answers.last("warning", "No gravimeter calibrations")

    menu(main, "mnuAddInstrument")
    window = main.windows[-1].content
    for path in sorted((EXAMPLE / "instruments").glob("*.txt")):
        answers.give(path.stem)
        press(window, "cmdNew")
        control(window, "txtCalibration").setPlainText(path.read_text())
        press(window, "cmdSave")
    main.windows[-1].close()

    menu(main, "mnuGravityLine")
    lines = next(w.content for w in main.windows if isinstance(w.content, LineWindow))
    for name in LINES:
        answers.give(EXAMPLE / f"{name}.xlsx")
        press(lines, "cmdLoad")
        press(lines, "cmdSave")
        answers.last("notice", "Gravity line saved")
        press(lines, "cmdNew")

    def load_all(dialog):
        for row in range(dialog.table.rowCount()):
            dialog.table.item(row, 7).setCheckState(Qt.CheckState.Checked)
        press(dialog, "LoadButton")

    for name in TABLET:
        dialog_script.append(load_all)
        answers.give(EXAMPLE / f"{name}.xlsx")
        press(lines, "cmdLoadFromTablet")
        press(lines, "cmdSave")
        answers.last("notice", "Gravity line saved")
        press(lines, "cmdNew")
    lines.window().close()
    assert len(main.project.lines) == 16 and len(main.project.stations) == 60

    answers.give(EXAMPLE / "station_coordinates_gnss.txt", "Update 60 stations")
    dialog_script.append(lambda d: press(d, "cmdChooseFile"))
    menu(main, "mnuUpdateCoordinates")
    assert answers.last("notice", "Coordinates updated").startswith("60 stations updated")

    menu(main, "mnuAbsoluteGravity")
    absolute = main.windows[-1].content
    for row in (EXAMPLE / "absolute_gravity_stations.csv").read_text().splitlines()[1:]:
        name, gravity, uncertainty = row.split(",")
        available = control(absolute, "lstAllBench")
        available.setCurrentItem(available.findItems(name, Qt.MatchFlag.MatchExactly)[0])
        press(absolute, "cmdAdd")
        control(absolute, "txtAbsGrav").setText(f"{float(gravity):.3f}")  # as the guide says
        control(absolute, "txtUncert").setText(uncertainty)
        press(absolute, "cmdSaveValue")
    press(absolute, "cmdSave")
    assert "5 stations" in answers.last("notice", "Saved")
    absolute.window().close()

    menu(main, "mnuAdjust")
    adjust = next(w.content for w in main.windows if isinstance(w.content, AdjustWindow))
    press(adjust, "cmdAdjust")
    rows = {r.station: r for r in solution_rows(adjust.result)}
    expected = read_solution(EXAMPLE / "expected_solution.txt")
    assert len(expected) == len(rows) == 60
    for e in expected:
        r = rows[e.station]
        got = f"{r.lat:.8f} {r.lon:.8f} {r.height:.3f} {r.g:.3f} {r.sigma:.3f}"
        assert got == f"{e.lat:.8f} {e.lon:.8f} {e.height:.3f} {e.g:.3f} {e.sigma:.3f}", e.station

    # a second visit reads the same network from the files
    before = [np.concatenate(line.deltas) for line in main.project.lines]
    assert main.open_folder(folder)
    after = [np.concatenate(line.deltas) for line in main.project.lines]
    assert all(np.array_equal(a, b, equal_nan=True) for a, b in zip(before, after))
    assert not [s for s in answers.said if s[0] == "error"]


def test_guide_shows_the_numbers_of_the_program(saved_example):
    """Section 11 of the user guide: network size, statistics, a priori uncertainties and LOOCV table."""
    from pathlib import Path

    from gravitas_adjust.core.adjustment import Adjustment
    from gravitas_adjust.core.loocv import loocv
    from gravitas_adjust.io.project import Project

    guide = (Path(__file__).parent.parent / "docs" / "USER_GUIDE.md").read_text(encoding="utf-8")
    p = Project.open(saved_example)
    a = Adjustment(p.lines, p.stations).invert(p.ag_stations)
    expected = [
        f"It has {len(p.stations)} stations, {len(p.lines)} lines and {len(p.ag_stations)} AG stations",
        f"variance of unit weight {a.sigma_0:.3f};",
        f"chi-square test: passed ({a.dof} degrees of freedom, {a.iterations} iteration);",
        ", ".join(f"{name} {a.apriori_sigmas[name]:.3f} mGal" for name in a.instruments),
    ]
    for r in loocv(p.lines, p.stations, p.ag_stations):
        expected.append(f"| {r.station} | {r.residual:+.3f} | {2 * r.uncertainty:.3f} |".replace("-", "\u2212"))
    for s in p.ag_stations:
        assert f"{s.name} ({s.absolute_g:.3f} mGal)" in guide or f"({s.absolute_g:.3f} and" in guide, s.name
    assert [text for text in expected if text not in guide] == []


def test_guide_names_the_files_of_a_project(saved_example):
    """The .json files that the guide names are the ones that the program writes, and its table is in one piece."""
    import re
    from pathlib import Path

    guide = (Path(__file__).parent.parent / "docs" / "USER_GUIDE.md").read_text(encoding="utf-8")
    written = {p.name for p in saved_example.rglob("*.json")}
    named = set(re.findall(r"`(?:[\w<>]+/)*([\w-]+\.json)`", guide))
    assert "project.json" in named and named <= written, named - written
    references = guide.index("\n## References")
    assert "\n|" not in guide[references:]
