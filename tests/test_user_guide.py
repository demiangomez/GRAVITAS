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

from check_user_guide import GUIDE, check  # noqa: E402

TEXT = GUIDE.read_text(encoding="utf-8")


def test_the_guide_passes():
    assert check() == []


BAD = {
    "a button that does not exist": ("**Save line**: write", "**Store line**: write", "NUMBERS"),
    "a button with another name": ("**Clone instrument**", "**Clone gravimeter**", "NAME"),
    "a menu that does not exist": ("**Tools > Open the folder", "**Help > Open the folder", "NAME"),
    "a step that is missing": ("8. **New line**: empty the window before you load the next file.\n", "", "NUMBERS"),
    "two steps in another order": ("4. **Save value**", "4. **Save**", "NUMBERS"),
    "a message with another text": ('"The network has no redundancy"', '"The network is not redundant"', "MESSAGE"),
    "a link to nowhere": ("(#6-load-the-station-coordinates)", "(#6-load-the-coordinates)", "LINK"),
    "a link to another section": ("[Section 12](#12-benchmarks)", "[Section 12](#11-line-statistics)", "LINK"),
    "a section without a link": ("The same windows are in the menus.", "See Section 5.", "REFERENCE"),
    "a section that is not in the contents": ("- [12. Benchmarks](#12-benchmarks)\n", "", "CONTENTS"),
    "a section out of order": ("## 7. Enter", "## 8. Enter", "SECTIONS"),
    "a section without a picture": ("![Benchmarks window.](user_guide_v2_images/12_benchmarks_window.png)", "", "IMAGE"),
    "a picture that does not exist": ("/02_project_window.png", "/02_project.png", "IMAGE"),
    "a file that is not in the example": ("gravitas_example/lines_excel", "gravitas_example/lines_xlsx", "FILE"),
    "a mark of pandoc": ("06_station_coordinates_window.png)", "06_station_coordinates_window.png){width=60%}", "FORM"),
    "a long paragraph": ("Everything starts here.", "Everything starts here. " * 30, "LENGTH: paragraph"),
    "a long guide": ("## References\n", "## References\n" + "word " * 2000, "LENGTH: "),
    "a text newer than the PDF": ("Everything starts here.", "All starts here.", "PDF"),
}


@pytest.mark.parametrize("name", BAD)
def test_each_error_is_found(name, tmp_path):
    old, new, expected = BAD[name]
    assert old in TEXT, "the guide changed: write this case again"
    shutil.copytree(GUIDE.parent / "user_guide_v2_images", tmp_path / "user_guide_v2_images")
    guide = tmp_path / GUIDE.name
    guide.write_text(TEXT.replace(old, new), encoding="utf-8")
    problems = check(guide)
    assert any(p.startswith(expected) for p in problems), problems
    if expected != "PDF":  # the control of the PDF sees every change: the other one must be found without it
        assert any(p.startswith(expected) for p in check(guide, pdf=None))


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
        f"It has {len(p.stations)} stations, {len(p.lines)} lines and {len(p.ag_stations)} AG stations",
        f"variance of unit weight {a.sigma_0:.3f};",
        f"chi-square test: passed ({a.dof} degrees of freedom, {a.iterations} iteration);",
        ", ".join(f"{name} {a.apriori_sigmas[name]:.3f} mGal" for name in a.instruments),
        f"{red[0]} and {red[1]} are in red: they have residuals larger than the limit, {limit:.3f} mGal.",
    ]
    results = loocv(p.lines, p.stations, p.ag_stations)
    assert all(r.within_95 for r in results)  # "The five stations pass"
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
