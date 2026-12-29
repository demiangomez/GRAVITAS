"""Gravity tide (MATLAB CssObservation.gtide, AJD and JD1900).

The tide follows the equations of Longman (1959) as programmed by R. Forsberg (TIDE.FOR) and M. Bevis (gtide.m, 2009).
Times are UTC: a time in local hours gives a wrong tide without any other sign.
"""

from __future__ import annotations

import math


def julian_day(year, month, day, ut_hours):
    """Astronomical Julian Day (Montenbruck 1984), valid from March 1900 to February 2100."""
    if month <= 2:
        month = month + 12
        year = year - 1
    return math.floor(365.25 * year) + math.floor(30.6001 * (month + 1)) + day + ut_hours / 24 + 1720981.5


def days_since_1900(year, month, day, hour=0, minute=0):
    """Days since noon UTC of 31 December 1899, the time argument of the tide."""
    if year < 1900 or (year == 1900 and month < 3):
        raise ValueError("Date must be after 1 March 1900")
    if year > 2100 or (year == 2100 and month > 1):
        raise ValueError("Date must be before 1 February 2100")
    if month < 0 or month > 12 or day < 0 or day > 31:
        raise ValueError("Invalid value for month or day of month")
    return julian_day(year, month, day, hour + minute / 60) - 2415020


def gravity_tide(epoch, lat, lon, height):
    """Tide correction in mGal, to be ADDED to the reading.

    epoch: days_since_1900; lat, lon: degrees; height: m (the ellipsoidal height is accurate enough).
    """
    sin, cos, sqrt = math.sin, math.cos, math.sqrt
    dtr = math.pi / 180
    e = 0.054899720
    c = 3.84402e10
    c1 = 1.495e13
    aprim = 1 / (c * (1 - e * e))
    i = 0.08979719
    omega = 0.4093146162
    ss = 1.993e33
    mm = 7.3537e25
    my = 6.670e-8
    m = 0.074804

    coslambda = cos(lat * dtr)
    sinlambda = sin(lat * dtr)
    r = 6.378270e8 / sqrt(1 + 0.006738 * sinlambda**2) + height * 100
    ll = lon * dtr

    tt = epoch / 36525
    tt2 = tt**2
    tt3 = tt**3
    s = 4.720023438 + 8399.7093 * tt + 4.40695e-5 * tt2 + 3.29e-8 * tt3
    p = 5.835124721 + 71.018009 * tt - 1.80546e-4 * tt2 - 2.181e-7 * tt3
    h = 4.881627934 + 628.33195 * tt + 5.27960e-6 * tt2
    n = 4.523588570 - 33.757153 * tt + 3.67488e-5 * tt2 + 3.870e-8 * tt3
    p1 = 4.908229467 + 3.0005264e-2 * tt + 7.9024e-6 * tt2 + 5.81e-8 * tt3
    e1 = 0.01675104 - 4.18e-5 * tt - 1.26e-7 * tt2

    # reciprocal distances
    a1prim = 1 / (c1 * (1 - e1**2))
    resd = (
        1 / c
        + aprim * e * cos(s - p)
        + aprim * e * e * cos(2 * (s - p))
        + 15 / 8 * aprim * m * e * cos(s - 2 * h + p)
        + aprim * m * m * cos(2 * (s - h))
    )
    resdd = 1 / c1 + a1prim * e1 * cos(h - p1)

    # longitude of the ascending node of the Moon
    cosii = cos(omega) * cos(i) - sin(omega) * sin(i) * cos(n)
    sinii = sqrt(1 - cosii**2)
    ii = math.atan(sinii / cosii)
    ny = math.asin(sin(i) * sin(n) / sinii)

    # longitude and right ascension; math.fmod keeps the sign, as rem in MATLAB
    t = 2 * math.pi * math.fmod(epoch, 1) + ll
    ksi1 = t + h
    ksi = ksi1 - ny
    l1 = h + 2 * e1 * sin(h - p1)
    alfa = 2 * math.atan((sin(omega) * sin(n) / sinii) / (1 + cos(n) * cos(ny) + sin(n) * sin(ny) * cos(omega)))
    sigma = s - n + alfa
    l_moon = (
        sigma
        + 2 * e * sin(s - p)
        + 5 / 4 * e * e * sin(2 * (s - p))
        + 15 / 4 * m * e * sin(s - 2 * h + p)
        + 11 / 8 * m * m * sin(2 * (s - h))
    )

    # zenith angles
    costheta = sinlambda * sinii * sin(l_moon) + coslambda * (
        cos(ii / 2) ** 2 * cos(l_moon - ksi) + sin(ii / 2) ** 2 * cos(l_moon + ksi)
    )
    cosphi = sinlambda * sin(omega) * sin(l1) + coslambda * (
        cos(omega / 2) ** 2 * cos(l1 - ksi1) + sin(omega / 2) ** 2 * cos(l1 + ksi1)
    )

    # Sun and Moon, in gal
    gs = my * ss * r * resdd**3 * (3 * cosphi**2 - 1)
    gm = my * mm * r * resd**3 * (3 * costheta**2 - 1) + (3 / 2) * my * mm * r**2 * resd**4 * (
        5 * costheta**3 - 3 * costheta
    )
    tide = (gm + gs) * 1000  # mGal

    # correction of the elastic Earth
    return tide * 1.14 + 0.00483 - 0.01573 * cos(lat * dtr) ** 2
