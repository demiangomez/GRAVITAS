"""Results of CSRS-PPP: .sum, .zip as the service sends it, several at once, and everything that can be wrong."""

import io
import zipfile

import pytest
from conftest import press

from gravitas_adjust.core.errors import GravitasError
from gravitas_adjust.core.station import Station, find_station
from gravitas_adjust.gui.stations import StationsDialog
from gravitas_adjust.io.ppp import read_ppp
from gravitas_adjust.io.project import Project


def dms(value):
    sign, value = "-" if value < 0 else "", abs(value)
    degrees, minutes = int(value), int(value * 60 % 60)
    return f"{sign}{degrees} {minutes:02d} {value * 3600 % 60:.5f}"


def summary(marker, lat, lon, height, frame="IGS20", epoch="26:082:55680"):
    s = Station.from_coordinates("", lat, lon, height)
    rows = [f"MKR {marker}", "MOD STATIC", "POS CRD SYST EPOCH A_PRIORI ESTIMATED DIFF SIGMA(95%) CORRELATIONS"]
    rows += [f"POS {k} {frame} {epoch} 0.0 {v:.4f} 0.0 0.0196 1.0" for k, v in zip("XYZ", (s.x, s.y, s.z))]
    rows += [f"POS {k} {frame} {epoch} {dms(v)} {dms(v)} 0.0 0.0072 1.0" for k, v in (("LAT", lat), ("LON", lon))]
    return "\n".join([*rows, f"POS HGT {frame} {epoch} 0.0 {height:.4f} 0.0 0.0245 1.0", ""])


def package(path, files):
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as made:
        for name, content in files.items():
            made.writestr(name, content)
    return path


def near(project, name, up=0.5, **more):
    """A result for a station of the example, 0.5 m higher."""
    s = find_station(project.stations, name)
    return summary(name.upper(), s.lat, s.lon, s.height + up, **more)


@pytest.fixture
def window(example, qtbot):
    made = StationsDialog(example.project)
    qtbot.addWidget(made, before_close_func=lambda d: d.modified.clear())  # without the question about changes
    made.show()
    return made


def test_zip_of_the_service(tmp_path):
    text = summary("ND02", 40.3, -83.4, 249.892)
    files = {"nd02.pos": "x", "nd02.sum": text, "nd02.pdf": b"%PDF", "nd02.csv": ""}
    path = package(tmp_path / "nd02_full_output.zip", files)
    (result,) = read_ppp(path)
    assert abs(result.height - 249.892) < 1e-3 and abs(result.lat - 40.3) < 1e-7
    assert result.sigma == (0.0072, 0.0072, 0.0245)
    assert result.names == ["nd02"] and abs(result.year - (2026 + (81 + 55680 / 86400) / 365.25)) < 1e-9
    inside = io.BytesIO(path.read_bytes()).getvalue()
    both = package(tmp_path / "all.zip", {"nd02.zip": inside, "nd03.sum": text, "__MACOSX/._nd03.sum": "x"})
    assert [r.file_name for r in read_ppp(both)] == ["all.zip/nd02.zip/nd02.sum", "all.zip/nd03.sum"]


def test_damaged_results(tmp_path):
    good = package(tmp_path / "good.zip", {"a.sum": summary("A", 40, -83, 100)}).read_bytes()
    text = summary("A", 40, -83, 100)
    cases = {
        "cut.zip": good[: len(good) // 2], "empty.zip": b"", "page.zip": b"<html>", "zeros.sum": bytes(3000),
        "none.zip": package(tmp_path / "x.zip", {"a.pos": "x"}).read_bytes(), "cut.sum": text[:300].encode(),
        "epoch.sum": text.replace("26:082:55680", "2026.22").encode(),
    }
    flipped = bytearray(good)
    flipped[60] ^= 255
    cases["flipped.zip"] = bytes(flipped)
    for name, content in cases.items():
        (tmp_path / name).write_bytes(content)
        with pytest.raises(GravitasError, match=name):
            read_ppp(tmp_path / name)
    with pytest.raises(GravitasError):
        read_ppp(tmp_path / "missing.sum")


def test_one_zip_for_the_selected_station(window, answers, tmp_path):
    window.fill("nd02")
    height = window.station().height
    answers.give(package(tmp_path / "a.zip", {"rover12.sum": near(window.project, "nd02")}), "Use them")
    press(window, "cmdPPP")
    question = answers.last("question", "Coordinates from CSRS-PPP")
    assert "moves 0.0 m" in question and "ATTENTION" not in question
    assert abs(window.station().height - height - 0.5) < 2e-3 and window.station().frame == "IGS20"


def test_one_result_of_another_station_is_said(window, answers, tmp_path):
    window.fill("nd02")
    before = window.station().height
    answers.give(package(tmp_path / "a.zip", {"nd05.sum": near(window.project, "nd05")}), "Cancel")
    press(window, "cmdPPP")
    question = answers.last("question")
    assert "ATTENTION: Station nd02 moves" in question and "those of station nd05, not of nd02" in question
    assert window.station().height == before and not window.modified


def test_several_results(window, answers, tmp_path):
    p = window.project
    s = find_station(p.stations, "nd06")
    files = [
        package(tmp_path / "1.zip", {"nd01.sum": near(p, "nd01")}),
        package(tmp_path / "2.zip", {"013_XX.sum": near(p, "nd02", frame="IGS14", epoch="22:100:43200")}),
        package(tmp_path / "3.zip", {"nd03.sum": near(p, "nd03")}),
        package(tmp_path / "4.zip", {"nd03.sum": near(p, "nd03", up=0.6)}),
        package(tmp_path / "5.zip", {"other.sum": near(p, "nd04").replace("ND04", "WHAT")}),
        package(tmp_path / "6.zip", {"nd06.sum": summary("ND06", s.lat + 0.5, s.lon, s.height)}),
    ]
    (tmp_path / "7.zip").write_bytes(b"PK damaged")
    answers.give([*files, tmp_path / "7.zip"], "Use 2 results")
    press(window, "cmdPPP")
    kind, title, text = answers.said[-2]
    used, left = text.split("NOT USED")
    assert "nd01: 1.zip/nd01.sum, IGS20, 2026.22" in used and "nd02: 2.zip/013_XX.sum, IGS14, 2022.27" in used
    for part in ("7.zip is not a usable", "is of no station", "nd03 has more than one result", "ATTENTION: Station nd06"):
        assert part in left
    assert sorted(window.modified) == ["nd01", "nd02"]
    notice = answers.last("notice", "Coordinates in different frames or epochs")
    assert "IGS14: 1 (nd02); IGS20: 1 (nd01). Epochs 2022.27 to 2026.22" in notice
    press(window, "cmdSelect")
    again = Project.open(p.folder)
    nd02 = find_station(again.stations, "nd02")
    assert (nd02.frame, nd02.epoch) == ("IGS14", 2022.2724) and find_station(again.stations, "nd03").frame == ""
    lines = [k for line in again.lines for k in line.stations if k.name == "nd02"]
    assert lines and all(k.height == nd02.height for k in lines)


def test_typed_coordinates_have_no_frame(window, answers, tmp_path):
    window.fill("nd02")
    answers.give(package(tmp_path / "a.zip", {"nd02.sum": near(window.project, "nd02")}), "Use them")
    press(window, "cmdPPP")
    window.boxes["height"].setText("300")
    window.from_ellipsoidal()
    assert window.station().frame == "" and window.station().epoch is None


def test_same_frame_and_campaign_gives_no_notice(window, answers, tmp_path):
    files = [package(tmp_path / f"{n}.zip", {f"{n}.sum": near(window.project, n, epoch=f"26:{d}:0")})
             for n, d in (("nd01", "010"), ("nd02", "200"))]
    answers.give(files, "Use 2 results")
    press(window, "cmdPPP")
    assert answers.said[-1][0] == "question"
