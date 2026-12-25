#!/usr/bin/env python3
"""Use: damage_disk_and_kill.py [files|disk|read_only|kill ...]   (all by default; synthetic example only)

What is accepted: a message of GRAVITAS that says what happens, and the project as it was before or after, never between.

files: every kind of input file cut at 40 places and with 200 random changes. disk: a disk image of 12 MB, filled.
read_only: folder and files without permission to write. kill: 150 processes that save, killed at a random moment.
"""

import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
import traceback
from pathlib import Path

import psutil

os.environ |= {"QT_QPA_PLATFORM": "offscreen", "GRAVITAS_NO_DOWNLOAD": "1"}
HERE = Path(__file__).resolve().parents[1]
if os.environ.get("ROBOT_INSTALLED") != "1":
    sys.path.insert(0, str(HERE / "src"))
sys.path.insert(0, str(HERE / "tests"))
TEMPORARY = Path(tempfile.mkdtemp(prefix="gravitas_damage_"))
os.environ["GRAVITAS_DATA"] = str(TEMPORARY / "user")

import conftest  # noqa: E402

from gravitas_adjust.core.adjustment import Adjustment  # noqa: E402
from gravitas_adjust.core.compare import compare_solutions  # noqa: E402
from gravitas_adjust.core.coordinates import read_coordinate_file  # noqa: E402
from gravitas_adjust.core.errors import GravitasError  # noqa: E402
from gravitas_adjust.core.import_line import import_sheets  # noqa: E402
from gravitas_adjust.core.line import GravityLine  # noqa: E402
from gravitas_adjust.core.station import find_station  # noqa: E402
from gravitas_adjust.io.line_file import read_line_file  # noqa: E402
from gravitas_adjust.io.ppp import read_ppp  # noqa: E402
from gravitas_adjust.io.project import Project  # noqa: E402
from gravitas_adjust.io.solution import write_kml  # noqa: E402

EXAMPLE = conftest.EXAMPLE
chance = random.Random(5)
failures = []


def check(good, text):
    if not good:
        failures.append(text)
        print("FAIL", text, flush=True)


class Folder:
    def mktemp(self, name):
        return TEMPORARY


made = getattr(conftest.saved_example, "__wrapped__", None) or conftest.saved_example.__pytest_wrapped__.obj
ORIGINAL = made(Folder())


def fresh(where=None):
    folder = (where or TEMPORARY) / f"p{time.monotonic_ns()}"
    shutil.copytree(ORIGINAL, folder)
    return folder


def state(folder):
    """What the project holds, to compare: heights of the stations in the database and in every line."""
    project = Project.open(folder)
    return sorted(
        [(s.name, round(s.height, 6), s.absolute_g) for s in project.stations]
        + [(line.file_name, s.name, round(s.height, 6)) for line in project.lines for s in line.stations]
    ) + sorted((n, len(v), float(v[-1])) for n, v in project.instruments.items())


# ---------------------------------------------------------------------------- files
def line_reader(kind):
    def read(path):
        project = Project.open(ORIGINAL)
        import_sheets(GravityLine(), project, *read_line_file(path, kind), path.stem)

    return read


def project_reader(part):
    def read(path):
        folder = fresh()
        target = folder / part if "." in part else sorted((folder / part).glob("*.json"))[0]
        shutil.copyfile(path, target)
        shutil.rmtree(folder / "backup", ignore_errors=True)
        try:
            Project.open(folder)
        finally:
            shutil.rmtree(folder)

    return read


def files():
    solution = EXAMPLE / "expected_solution.txt"
    ppp = TEMPORARY / "nd02.sum"
    from test_ppp import package, summary

    ppp.write_text(summary("ND02", 40.3, -83.4, 249.892))
    zipped = package(TEMPORARY / "nd02.zip", {"nd02.pos": "x" * 500, "nd02.sum": ppp.read_text()})
    kinds = {
        "Excel line": (next((EXAMPLE / "lines_excel").iterdir()), line_reader("excel")),
        "tablet line": (next((EXAMPLE / "lines_log4g").iterdir()), line_reader("log4g")),
        "coordinates": (EXAMPLE / "station_coordinates_gnss.txt", read_coordinate_file),
        "solution": (solution, lambda p: compare_solutions(solution, p)),
        "PPP .sum": (ppp, read_ppp),
        "PPP .zip": (zipped, read_ppp),
        "database": (ORIGINAL / "project.json", project_reader("project.json")),
        "saved line": (sorted((ORIGINAL / "lines").glob("*.json"))[0], project_reader("lines")),
        "saved gravimeter": (sorted((ORIGINAL / "instruments").glob("*.json"))[0], project_reader("instruments")),
    }
    for name, (path, read) in kinds.items():
        content, wrong, said, read_well = path.read_bytes(), {}, 0, 0
        cases = [content[: len(content) * k // 40] for k in range(40)]
        for _ in range(200):
            changed = bytearray(content)
            for _ in range(chance.choice((1, 3, 20))):
                changed[chance.randrange(len(changed))] = chance.randrange(256)
            cases.append(bytes(changed))
        if path.suffix in (".json", ".txt", ".sum"):  # changes that keep the file readable: a value of another kind
            text = content.decode()
            for old, new in (("1", "null"), ("0", "-"), (".", ","), ("{", "["), (" ", "  "), ("\n", "\r\n"), ('"', "'")):
                for _ in range(10):
                    where = [k for k, c in enumerate(text) if c == old]
                    if where:
                        k = chance.choice(where)
                        cases.append((text[:k] + new + text[k + 1 :]).encode())
        read(path)  # the good file is accepted
        file = TEMPORARY / f"nd01-nd02-2026-03-02{path.suffix}"
        for case in cases:
            file.write_bytes(case)
            try:
                read(file)
                read_well += 1
            except GravitasError:
                said += 1
            except Exception as problem:
                where = traceback.extract_tb(problem.__traceback__)[-1]
                key = f"{type(problem).__name__}: {str(problem)[:90]} ({Path(where.filename).name}:{where.lineno})"
                wrong[key] = wrong.get(key, 0) + 1
        print(
            f"{name}: {len(cases)} damaged files, {said} with a message, {read_well} read, {sum(wrong.values())} unexpected"
        )
        for key, n in wrong.items():
            check(False, f"{name}: {n} x {key}")


# ----------------------------------------------------------------------------- disk
def change(project):
    """Height of a station that is in several lines: the database and those lines are written."""
    station = find_station(project.stations, "nd01").copy()
    station.height += 1.0
    project.update_stations([station])


def cannot_write(folder, name):
    """Everything that writes, in a place where it is not possible: a message, and all as before."""
    before = state(folder)
    project = Project.open(folder)
    result = Adjustment(project.lines, project.stations).invert(project.ag_stations)
    line = project.lines[0].deep_copy()
    line.comments = "another text"
    gravimeter = next(iter(project.instruments))

    def new_database():
        project.description = "another description"
        project.save_database()

    def new_calibration():
        project.instruments[gravimeter] = project.instruments[gravimeter] + 0.5
        project.save_instrument(gravimeter)

    actions = {
        "stations": lambda: change(project),
        "database": new_database,
        "line": lambda: project.save_line(line),
        "gravimeter": new_calibration,
    }
    for what, action in actions.items():
        try:
            action()
            check(False, f"{name}: {what} did not say that it could not write")
        except GravitasError as problem:
            check(len(problem.message) > 40, f"{name}: {what}: short message {problem.message}")
        except Exception as problem:
            check(False, f"{name}: {what}: {type(problem).__name__} {problem}")
        check(state(folder) == before, f"{name}: {what} changed the project")
    target = folder / "solution.txt"
    old = target.read_bytes() if target.exists() else None
    for what, action in {
        "KML": lambda: write_kml(folder / "a.kml", result.stations, result.gravity),
    }.items():
        try:
            action()
            check(False, f"{name}: {what} did not fail")
        except (GravitasError, OSError):
            pass
        check(
            not (folder / "a.kml").exists() and (target.read_bytes() if target.exists() else None) == old,
            f"{name}: {what} left",
        )
    check(not list(folder.glob("~*")) or name == "read only", f"{name}: temporary files left")


def disk():
    if sys.platform != "darwin":
        print("disk: only on macOS")
        return
    image, place = TEMPORARY / "small.dmg", TEMPORARY / "small"
    place.mkdir()
    subprocess.run(
        ["hdiutil", "create", "-size", "12m", "-fs", "HFS+", "-volname", "gravitas_small", image],
        check=True,
        capture_output=True,
    )
    subprocess.run(["hdiutil", "attach", image, "-mountpoint", place, "-nobrowse"], check=True, capture_output=True)
    try:
        folder = place / "project"
        shutil.copytree(ORIGINAL, folder)
        Project.open(folder)
        for size in (1 << 16, 512):  # first large pieces, then until the last byte
            try:
                with open(place / f"filler{size}", "wb", buffering=0) as stream:
                    while stream.write(b"x" * size) == size:
                        pass
            except OSError:
                pass
        print("disk: free bytes", shutil.disk_usage(place).free)
        cannot_write(folder, "full disk")
        for filler in place.glob("filler*"):
            filler.unlink()
        project = Project.open(folder)
        change(project)
        check(
            abs(
                find_station(Project.open(folder).stations, "nd01").height
                - find_station(Project.open(ORIGINAL).stations, "nd01").height
                - 1
            )
            < 1e-6,
            "disk: it does not save with space",
        )
    finally:
        subprocess.run(["hdiutil", "detach", place, "-force"], capture_output=True)


def read_only():
    if sys.platform == "win32":
        print("read_only: a folder has no such permission on Windows")
        return
    folder = fresh()
    parts = [folder, *[p for p in folder.rglob("*") if p.is_dir()]]
    for p in parts:
        p.chmod(0o555)
    try:
        cannot_write(folder, "read only")
    finally:
        for p in parts:
            p.chmod(0o755)


# ----------------------------------------------------------------------------- kill
SAVER = """
import sys
if sys.argv[1]:
    sys.path.insert(0, sys.argv[1])
from gravitas_adjust.io.project import Project
from gravitas_adjust.core.station import find_station
p = Project.open(sys.argv[2])
print("ready", flush=True)
for k in range(1, 100000):
    s = find_station(p.stations, "nd01").copy()
    s.height = 500.0 + k
    p.update_stations([s])
"""


def kill():
    folder, between, killed_with_work, left = fresh(), 0, 0, set()
    names = {f.name for f in folder.rglob("*")}
    for k in range(150):
        process = subprocess.Popen(
            [
                sys.executable,
                "-c",
                SAVER,
                "" if os.environ.get("ROBOT_INSTALLED") == "1" else str(HERE / "src"),
                str(folder),
            ],
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
        )
        process.stdout.readline()
        time.sleep(chance.uniform(0.0, 0.25))
        # in a virtual environment of Windows the program is a child of the process that was started
        family = [*psutil.Process(process.pid).children(recursive=True), process]
        for member in family:
            member.kill()
        for member in family:
            member.wait()
        pending = list(folder.rglob("pending_changes.json")) + list(folder.rglob("*.new"))
        killed_with_work += bool(pending)
        try:
            project = Project.open(folder)
        except GravitasError as problem:
            check(False, f"kill {k}: the project does not open: {problem.message}")
            return
        heights = {round(find_station(project.stations, "nd01").height, 3)} | {
            round(s.height, 3) for line in project.lines for s in line.stations if s.name == "nd01"
        }
        between += len(heights) != 1
        left |= {f.relative_to(folder).as_posix() for f in folder.rglob("*") if f.name not in names | {"backup"}}
    left = sorted(left)
    print(
        f"kill: 150 times, {killed_with_work} in the middle of a change, {between} projects with two heights, "
        f"left {left[:5]}"
    )
    check(between == 0, "kill: the coordinates are in some files and not in others")
    check(killed_with_work >= 10, "kill: too few were killed in the middle, the test proves nothing")
    check(not [n for n in left if n.endswith((".new", "changes.json"))], f"kill: files left {left}")


parts = {"files": files, "disk": disk, "read_only": read_only, "kill": kill}
for part in sys.argv[1:] or parts:
    start = time.time()
    parts[part]()
    print(f"{part}: {time.time() - start:.0f} s", flush=True)
shutil.rmtree(TEMPORARY, ignore_errors=True)
print("DAMAGE, DISK AND KILL:", "PASS" if not failures else f"FAIL {len(failures)}")
sys.exit(int(bool(failures)))
