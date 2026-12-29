"""The user guide agrees with the program, and each control of tools/check_user_guide.py finds its error."""

import csv
import re
import shutil
import sys
from pathlib import Path

import pytest
from conftest import EXAMPLE

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))

from check_user_guide import GUIDE, check, two_meanings  # noqa: E402

TEXT = GUIDE.read_text(encoding="utf-8")


def test_the_guide_passes():
    assert check() == []


def test_windows_has_one_meaning_in_a_sentence():
    for name in ("README.md", "CHANGELOG.md", "docs/USER_GUIDE.md"):
        assert two_meanings((ROOT / name).read_text(encoding="utf-8")) == [], name
    assert two_meanings("It is a program with\nwindows for macOS, Windows and Linux.")  # README of 2.0.0, marked by its reader


ANSWER = re.search(r'(?m)^\| "Work that was not saved" .*$', TEXT)[0]

BAD = {
    "a button that does not exist": ("**Save line**: save", "**Store line**: save", "NUMBERS"),
    "a button with another name": ("**Clone instrument**", "**Clone gravimeter**", "NAME"),
    "a menu that does not exist": ("**Tools > Open the folder", "**Help > Open the folder", "NAME"),
    "a step that is missing": ("8. **New line**: clear the window before you load the file of another gravity line.\n", "", "NUMBERS"),
    "two steps in another order": ("4. **Save value**", "4. **Save**", "NUMBERS"),
    "a message with another text": ('"The network has no redundancy"', '"The network is not redundant"', "MESSAGE"),
    # sentences that the user of the guide did not understand on 2026-12-28
    "an answer without its reason": (
        ANSWER, '| "Work that was not saved" | Press **Recover** and check the changes. |', "CLARITY: a row needs"
    ),
    "an answer that says one": (
        ANSWER, '| "Work that was not saved" | A file is damaged. | Press **Save** to use the new one. |', 'CLARITY: "one"'
    ),
    "an answer that says them": (
        ANSWER, '| "Work that was not saved" | A file is damaged. | Press **Save** to keep them. |', 'CLARITY: "them"'
    ),
    "an answer that says nothing to press": (
        ANSWER, '| "Work that was not saved" | A file is damaged. | Accept the previous version. |', "CLARITY: What to do of"
    ),
    "an answer cut short": (
        ANSWER, '| "Work that was not saved" | Damaged files | Press **Recover**. |', "CLARITY: What happened of"
    ),
    # terms with two meanings, or informal, that the user marked on 2026-12-28
    "a line of text or a gravity line": (
        "Close the window, open a new window,", "Copy the line, open a new window,", 'TERMS: "line" alone in section 1.'
    ),
    "lines that will not change": (
        "the gravity lines will keep the previous calibration", "the lines will not change", 'TERMS: "line" alone in section 4.'
    ),
    "field files": ("the Excel or tablet files with the gravity readings (", "the field files (", 'TERMS: "field files"'),
    "what you did": ("describe the problem, the steps", "write what you did, the steps", 'TERMS: "what you did"'),
    "a new one": ("open a new window, and install", "open a new one, and install", 'TERMS: "new one"'),
    "Python is always installed": ("If `pip` shows an error, install", "If you do not want to install Python, install", "TERMS: "),
    "the LOOCV does not validate the stations": (
        "**: validate the network adjustment (", "**: validate the AG stations (", "TERMS: "
    ),
    "a station does not pass the LOOCV": (
        "The adjustment passes the test at the five stations:", "The five stations pass:", "TERMS: "
    ),
    "a warning without its reason": ("The main window opens the other windows of GRAVITAS.", "GRAVITAS writes them.", 'CLARITY: "GRAVITAS writes them"'),
    "a warning about it": ("The main window opens the other windows of GRAVITAS.", "It replaces all its stations.", 'CLARITY: "It replaces all"'),
    "a link to nowhere": ("(#6-load-the-station-coordinates)", "(#6-load-the-coordinates)", "LINK"),
    "a link to another section": ("[Section 12](#12-benchmarks)", "[Section 12](#11-line-statistics)", "LINK"),
    "a section without a link": ("The same windows are in the menus.", "See Section 5.", "REFERENCE"),
    "a citation without a link": ("([Sobrero et al. 2024](#references))", "(Sobrero et al. 2024)", "CITATION"),
    "a part of a section without a link": (
        "see [Gravity lines from the tablet](#gravity-lines-from-the-tablet)", 'see "Gravity lines from the tablet"', "REFERENCE"
    ),
    "a section that is not in the contents": ("- [12. Benchmarks](#12-benchmarks)\n", "", "CONTENTS"),
    "a section out of order": ("## 7. Enter", "## 8. Enter", "SECTIONS"),
    "a section without a picture": ("![Benchmarks window.](user_guide_images/12_benchmarks_window.png)", "", "IMAGE"),
    "a picture that does not exist": ("/02_project_window.png", "/02_project.png", "IMAGE"),
    "a file that is not in the example": ("gravitas_example/lines_excel", "gravitas_example/lines_xlsx", "FILE"),
    "a mark of pandoc": ("06_station_coordinates_window.png)", "06_station_coordinates_window.png){width=60%}", "FORM"),
    "a long paragraph": ("The main window opens the other windows of GRAVITAS.", "The main window opens the other windows of GRAVITAS. " * 30, "LENGTH: paragraph"),
    "a long guide": ("## References\n", "## References\n" + "word " * 2000, "LENGTH: "),
    "a text newer than the PDF": ("The main window opens the other windows of GRAVITAS.", "All starts here.", "PDF"),
}


@pytest.mark.parametrize("name", BAD)
def test_each_error_is_found(name, tmp_path):
    old, new, expected = BAD[name]
    assert old in TEXT, "the guide changed: write this case again"
    shutil.copytree(GUIDE.parent / "user_guide_images", tmp_path / "user_guide_images")
    guide = tmp_path / GUIDE.name
    guide.write_text(TEXT.replace(old, new), encoding="utf-8")
    problems = check(guide)
    assert any(p.startswith(expected) for p in problems), problems
    if expected != "PDF":  # the control of the PDF sees every change: the other one must be found without it
        assert any(p.startswith(expected) for p in check(guide, pdf=None))


def test_the_version_of_the_picture_is_the_one_of_the_cover(tmp_path):
    folder = tmp_path / "user_guide_images"
    shutil.copytree(GUIDE.parent / "user_guide_images", folder)
    (tmp_path / GUIDE.name).write_text(TEXT, encoding="utf-8")
    marks = (folder / "marks.json").read_text(encoding="utf-8")
    assert "Version 2.0.0" in marks
    (folder / "marks.json").write_text(marks.replace("Version 2.0.0", "Version source code"), encoding="utf-8")
    assert any(problem.startswith("VERSION") for problem in check(tmp_path / GUIDE.name))


def test_the_numbers_are_the_ones_of_the_program(saved_example):
    from gravitas_adjust.core.adjustment import Adjustment
    from gravitas_adjust.core.loocv import loocv
    from gravitas_adjust.gui.statistics import StatisticsWindow, residual_std
    from gravitas_adjust.io.project import Project

    p = Project.open(saved_example)
    a = Adjustment(p.lines, p.stations).invert(p.ag_stations)
    limit = 3 * residual_std(p.lines)

    class Fake:
        sigma = limit / 3

    red = [line.line_name for line in p.lines if StatisticsWindow.state(Fake, line) == "large"]
    assert len(red) == 2
    expected = [
        f"{len(p.stations)} stations, {len(p.lines)} gravity lines, {len(p.ag_stations)} AG stations",
        f"variance of unit weight {a.sigma_0:.3f};",
        f"chi-square test: passed ({a.dof} degrees of freedom, {a.iterations} iteration);",
        ", ".join(f"{name} {a.apriori_sigmas[name]:.3f} mGal" for name in a.instruments),
        f"{red[0]} and {red[1]} are in red: they have residuals larger than the limit, {limit:.3f} mGal.",
    ]
    results = loocv(p.lines, p.stations, p.ag_stations)
    assert all(r.within_95 for r in results)  # "The adjustment passes the test at the five stations"
    for r in results:
        expected.append(f"| {r.station} | {r.residual:+.3f} | {2 * r.uncertainty:.3f} |".replace("-", "\u2212"))
    with open(EXAMPLE / "absolute_gravity_stations.csv", newline="") as stream:
        expected += [f"| {name} | {g} | {u} |" for name, g, u in list(csv.reader(stream))[1:]]
    assert [text for text in expected if text not in TEXT] == []


def test_the_python_of_the_guide_runs(saved_example, tmp_path, monkeypatch):
    shutil.copytree(saved_example, tmp_path / "example_project", dirs_exist_ok=True)
    monkeypatch.chdir(tmp_path)
    changes = re.search(r"```text\n(station,line,instrument,benchmark\n.*?)```", TEXT, re.DOTALL)[1]
    Path("changes.csv").write_text(changes)
    exec(re.search(r"```python\n(.*?)```", TEXT, re.DOTALL)[1], {})
    rows = {r["station"]: r["changes"] for r in csv.DictReader(open("loocv_results.csv", newline=""))}
    assert {name for name, change in rows.items() if change != "none"} == {"nd03", "nd05"}


def test_the_project_folder_is_as_the_guide_says(saved_example):
    table = TEXT.split("**Contents of a project folder.**")[1].split("**Report")[0]
    named = re.findall(r"(?m)^\| `([^`]+)`", table)
    assert "project.json" in named
    assert [name for name in named if name != "backup" and not (saved_example / name).exists()] == []


# ------------------------------------- what Appendix B says that GRAVITAS does
def test_a_file_of_another_date_is_added_to_the_line_of_the_window(saved_example):
    """That is why the guide says not to save: on 2026-12-28 it said to press Save line, and the mixed line was saved."""
    from conftest import LINES
    from gravitas_adjust.core.import_line import import_sheets
    from gravitas_adjust.core.line import GravityLine
    from gravitas_adjust.io.line_file import read_line_file
    from gravitas_adjust.io.project import Project

    project, line, texts, counts = Project.open(saved_example), GravityLine(), [], []
    project.save_database = lambda: None
    for name in LINES[:2]:
        texts.append(import_sheets(line, project, *read_line_file(EXAMPLE / f"{name}.xlsx", "excel"), name))
        counts.append(len(line.observations))
    assert "measured on a different date" in texts[1] and "were not added" in texts[1]
    assert counts[1] > counts[0]
    for message in ("measured on a different date", "of the file you are loading were not added"):
        assert "press **Don't save**" in answer(message)


def test_an_offset_is_corrected_only_in_the_open_line(saved_example):
    from gravitas_adjust.io.project import Project

    project = Project.open(saved_example)
    first, other = [v for v in project.lines if any(s.name == "nd01" for s in v.stations)][:2]
    before = [s.offset for s in other.stations]
    o = next(o for o in first.observations if o.station.name == "nd01")
    first.set_offset(o, o.station.offset + 1, project.instruments[o.instrument])
    assert [s.offset for s in other.stations] == before
    assert "only the open gravity line" in answer("Offsets in the file")


def test_a_gravimeter_without_closure_is_not_used(saved_example):
    from gravitas_adjust.core.adjustment import Adjustment
    from gravitas_adjust.core.observation import Direction
    from gravitas_adjust.io.project import Project

    project = Project.open(saved_example)
    line = project.lines[0]
    name = line.instruments[0]
    n = sum(d.instrument == name for d in Adjustment([line], project.stations).differences)
    line.delete_observations([o for o in line.observations if o.instrument == name and o.direction == Direction.REVERSE])
    assert n and not [d for d in Adjustment([line], project.stations).differences if d.instrument == name]
    assert "does not use the readings" in answer("Instrument without closure!")


def answer(message) -> str:
    rows = [row for row in TEXT.splitlines() if row.startswith('| "') and message in row]
    assert len(rows) == 1
    return rows[0]
