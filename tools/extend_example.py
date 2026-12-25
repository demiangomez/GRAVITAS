"""Adds the second part of the example network (lines L09 to L16) to the first part (lines L01 to L08).

The first part comes from the MATLAB version of GRAVITAS and is not changed. The second part has a loop to the south, a
loop to the west, a hanging line to the north-east and another to the south, and two more absolute gravity (AG)
stations. Every number is synthetic, made with the same rules as the first part:
  - true gravity: WGS84 normal gravity (Somigliana closed form, NIMA TR8350.2, eq. 4-1), minus 0.3086 mGal/m times the
    height, plus the same smooth anomaly of +-25 mGal;
  - every line is measured forward and reverse in one day by three gravimeters, 25 minutes between stations (UTC);
  - reduced gravity = true gravity - constant + linear drift + random error of 0.015, 0.020 and 0.030 mGal;
  - the counter reading is the one that GRAVITAS reduces to that value (calibration, tide and offset).
The expected solution is not made here: it is saved from the program and checked against the MATLAB version.

Use: python tools/extend_example.py            (needs xlsxwriter; the result is always the same)
"""
import csv
import math
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np
import xlsxwriter
from scipy.optimize import brentq

from gravitas_adjust.core.observation import FREE_AIR_GRADIENT, Direction, Observation, calibrated_reading
from gravitas_adjust.core.station import Station

EXAMPLE = Path(__file__).resolve().parent.parent / "src" / "gravitas_adjust" / "data" / "example"
INSTRUMENTS = ("g101", "g102", "g103")
NOISE_STATION = (0.015, 0.020, 0.030)  # mGal
NOISE_READING = 0.005  # mGal
DRIFT_RATE = (0.0007, -0.0004, 0.0010)  # mGal/h
DRIFT_CHANGE = 0.0002  # mGal/h
STEP_MINUTES = 25
AG_NAMES, AG_UNCERTAINTY = ("nd01", "nd03", "nd05", "nd08", "nd10"), 0.002
JUNCTIONS = {"nd07": (39.30, -83.40), "nd08": (39.30, -82.80), "nd09": (39.80, -84.05), "nd10": (40.35, -84.05)}
CLOSED = [("nd05", "nd07"), ("nd07", "nd08"), ("nd08", "nd04"), ("nd05", "nd09"), ("nd09", "nd10"), ("nd10", "nd01")]
HANGING = [("nd02", 4, 0.10, 0.09), ("nd08", 3, -0.08, 0.11)]  # start, stations, steps in latitude and longitude
EXCEL = {9, 10, 13, 15}  # the other new lines are files of the field tablet
FIRST_STATIONS, FIRST_LINES = 31, 8


def true_gravity(lat, lon, height):
    a, b, equator, pole = 6378137.0, 6356752.3142, 978032.53359, 983218.49378
    k, e2, s2 = (b * pole - a * equator) / (a * equator), 1 - b**2 / a**2, math.sin(math.radians(lat)) ** 2
    anomaly = 25 * math.sin(2 * math.pi * (lat - 39.8) / 0.9) * math.cos(2 * math.pi * (lon + 83.6) / 1.3)
    return equator * (1 + k * s2) / math.sqrt(1 - e2 * s2) - 0.3086 * height + anomaly


def read_rows(name):
    with open(EXAMPLE / name, newline="", encoding="utf-8") as f:
        return list(csv.reader(f))


def write_rows(name, rows):
    with open(EXAMPLE / name, "w", newline="", encoding="utf-8") as f:
        csv.writer(f, lineterminator="\n").writerows(rows)


def make_stations(random):
    """Stations of the first part as they are, and the new ones; the lines as lists of names."""
    header, *rows = read_rows("true_gravity.csv")
    rows = rows[:FIRST_STATIONS]
    for row in rows:  # the formula has to give the values of the first part
        assert abs(true_gravity(*map(float, row[1:4])) - float(row[5])) < 1e-6, row[0]
    place = {r[0]: (float(r[1]), float(r[2])) for r in rows}
    new, lines, number = dict(JUNCTIONS), [], FIRST_STATIONS - 6
    place |= JUNCTIONS
    for start, end in CLOSED:
        names = [start]
        for m in (1, 2, 3):
            number += 1
            (lat1, lon1), (lat2, lon2) = place[start], place[end]
            shift = (0.01 * random.standard_normal(2)).tolist()
            new[f"sy{number}"] = (lat1 + m / 4 * (lat2 - lat1) + shift[0], lon1 + m / 4 * (lon2 - lon1) + shift[1])
            names.append(f"sy{number}")
        lines.append([*names, end])
    for start, count, step_lat, step_lon in HANGING:
        names = [start]
        for m in range(1, count + 1):
            number += 1
            new[f"sy{number}"] = (place[start][0] + step_lat * m, place[start][1] + step_lon * m)
            names.append(f"sy{number}")
        lines.append(names)
    for name, (lat, lon) in new.items():
        lat, lon = round(lat, 8), round(lon, 8)
        height, offset = round(220 + 120 * random.random(), 4), round(0.05 + 0.25 * random.random(), 3)
        rows.append([name, repr(lat), repr(lon), repr(height), repr(offset), f"{true_gravity(lat, lon, height):.9f}"])
    write_rows("true_gravity.csv", [header, *rows])
    return {r[0]: (Station(r[0], *map(float, r[1:5])), float(r[5])) for r in rows}, lines


def measure(random, stations, lines, constant):
    """Rows of all_observations.csv of the new lines."""
    tables = [np.loadtxt(EXAMPLE / "instruments" / f"{name}.txt") for name in INSTRUMENTS]
    rows, worst = [], 0.0
    for number, names in enumerate(lines, start=FIRST_LINES + 1):
        day = datetime(2026, 3, 2, 13) + timedelta(days=number - 1)
        for i, table in enumerate(tables):
            rate, level = DRIFT_RATE[i] + DRIFT_CHANGE * random.standard_normal(), 5 * random.standard_normal()
            for s, name in enumerate(names + names[::-1]):
                station, gravity = stations[name]
                time = day + timedelta(minutes=3 * i + STEP_MINUTES * s)
                direction = Direction.FORWARD if s < len(names) else Direction.REVERSE
                hours = (time - day).total_seconds() / 3600
                target = gravity - constant + level + rate * hours + NOISE_STATION[i] * random.standard_normal()
                tide = Observation.create(station, direction, time, INSTRUMENTS[i], table, [3500.0] * 3).tide()
                wanted = target - tide - FREE_AIR_GRADIENT * station.offset
                reading = brentq(lambda x: calibrated_reading(table, x) - wanted, 0, 100 * (len(table) - 1), xtol=1e-12)
                three = NOISE_READING * random.standard_normal(3)
                three = [round(float(v), 9) for v in three - three.mean() + reading]
                check = Observation.create(station, direction, time, INSTRUMENTS[i], table, three)
                worst = max(worst, abs(check.reduced_g - target))
                rows.append([f"L{number:02d}", INSTRUMENTS[i], "FR"[direction], name, time.strftime("%d-%b-%Y %H:%M:%S"),
                             repr(station.lat), repr(station.lon), *map(repr, three), repr(station.offset),
                             f"{target:.11f}"])
    assert worst < 1e-6, "the readings do not give the intended gravity"
    print(f"reduction check: largest difference {worst:.1e} mGal in {len(rows)} readings")
    return rows


def write_line_file(number, rows):
    """One line file, in the Excel format or in the format of the field tablet."""
    first = [r for r in rows if r[1] == INSTRUMENTS[0] and r[2] == "F"]
    excel = number in EXCEL
    day = datetime.strptime(rows[0][4], "%d-%b-%Y %H:%M:%S")
    path = EXAMPLE / ("lines_excel" if excel else "lines_log4g") / f"{first[0][3]}-{first[-1][3]}-{day:%Y-%m-%d}.xlsx"
    book = xlsxwriter.Workbook(str(path))
    book.set_properties({"created": datetime(2026, 12, 25)})  # the same file every time
    stamp = "%Y-%m-%d %H:%M" if excel else "%Y-%m-%dT%H:%M:%S.000"
    time = {id(r): datetime.strptime(r[4], "%d-%b-%Y %H:%M:%S").strftime(stamp) for r in rows}
    tablet = {name: f"L{number:02d}{letter}" for name, letter in zip(INSTRUMENTS, "abc")}
    if not excel:
        sheet = book.add_worksheet("LINE-STRUCT")
        sheet.write_row(0, 0, ["line", "benchmark", "instrument", "user", "line status", "timestamp"])
        for k, r in enumerate(rows, start=1):
            sheet.write_row(k, 0, [tablet[r[1]], r[3], r[1], "synthetic", "CERRADA", time[id(r)]])
    for name in INSTRUMENTS:
        for direction in "FR":
            sheet = book.add_worksheet(f"{name}-{direction}" if excel else f"LINE-{tablet[name]}-{name}{direction}1")
            for k, r in enumerate(r for r in rows if r[1] == name and r[2] == direction):
                sheet.write_row(k, 0, [r[3], time[id(r)], *map(float, r[5:11])])
    book.close()
    print(path.relative_to(EXAMPLE))


def main():
    random = np.random.default_rng(2026)
    stations, lines = make_stations(random)
    constant = round(np.mean([g for _, g in list(stations.values())[:FIRST_STATIONS]])) - 3500
    old = read_rows("all_observations.csv")
    old = [old[0]] + [r for r in old[1:] if int(r[0][1:]) <= FIRST_LINES]
    new = measure(random, stations, lines, constant)
    write_rows("all_observations.csv", old + new)
    for number in range(FIRST_LINES + 1, FIRST_LINES + len(lines) + 1):
        write_line_file(number, [r for r in new if r[0] == f"L{number:02d}"])
    # three decimals, as the user guide asks to type them
    ag = [[name, f"{stations[name][1]:.3f}", str(AG_UNCERTAINTY)] for name in AG_NAMES]
    write_rows("absolute_gravity_stations.csv", [["Station", "Gravity", "Uncertainty"], *ag])
    coordinates = (EXAMPLE / "station_coordinates_gnss.txt").read_text(encoding="utf-8").splitlines()[:FIRST_STATIONS]
    for s, _ in list(stations.values())[FIRST_STATIONS:]:
        lat, lon, e2 = math.radians(s.lat), math.radians(s.lon), 2 / 298.257223563 - 1 / 298.257223563**2
        n = 6378137.0 / math.sqrt(1 - e2 * math.sin(lat) ** 2)
        x, y = ((n + s.height) * math.cos(lat) * f(lon) for f in (math.cos, math.sin))
        z = (n * (1 - e2) + s.height) * math.sin(lat)
        coordinates.append(f"{s.name} 2026 {x:.4f} {y:.4f} {z:.4f} {s.lat:.8f} {s.lon:.8f} {s.height:.4f}")
    (EXAMPLE / "station_coordinates_gnss.txt").write_text("\n".join(coordinates) + "\n", encoding="utf-8", newline="\n")
    print(f"{len(stations)} stations, {FIRST_LINES + len(lines)} lines, {len(ag)} AG stations")


if __name__ == "__main__":
    main()
