"""Download of the EGM2008 geoid grid (1 x 1 arc-minute) of NGA.

The page of NGA offers only the 2.5-minute grid (EGM2008_Interpolation_Grid.zip, seen 2026-08-29) and is often out of
service. The original 1-minute file is in the public folder listed at https://github.com/jjimenezshaw/EGM2008_data, with
the bytes in the other order (big endian). It is turned here into the small endian file of NGA, and it is accepted only
when its SHA-256 is the one of that file.

A cut of the internet does not lose what was downloaded: the program waits, tries again and goes on from there, also
after closing it.
"""

from __future__ import annotations

import hashlib
import http.client
import os
import re
import shutil
import time
import urllib.error
import urllib.request
import zlib
from pathlib import Path

import numpy as np

from ..core.errors import GravitasError
from ..core.geoid import GRID_BYTES, GRID_NAME
from .settings import user_folder

ADDRESS = "https://grid-partner-share.s3.amazonaws.com/egm2008/Und_min1x1_egm2008_isw%3D82_WGS84_TideFree.gz"
SHA256 = "847e7e219c926282b3dd21312b79f6f02904f4065c28dc89acb909738e97269b"
BYTES = 828_253_925  # of the compressed file
WAITS = (2, 5, 10, 20, 30, 60, 60, 60, 60)  # s between attempts without any progress; then it gives up
STALLED = 30  # s without receiving anything
PART = "egm2008_download.part"


def download_grid(progress=lambda done, total, text: None, address=ADDRESS, sha256=SHA256, size=BYTES) -> Path:
    """Download the grid to the folder of the program. progress may raise an exception to stop it.

    What was received stays in a file .part, and the next attempt goes on from there.
    """
    folder = user_folder() / "egm2008"
    target, part = folder / GRID_NAME, folder / PART
    try:
        folder.mkdir(parents=True, exist_ok=True)
        have = part.stat().st_size if part.is_file() else 0
        needed = size - have + (GRID_BYTES if size == BYTES else 0)
        free = shutil.disk_usage(folder).free
        if free < needed:
            raise GravitasError(
                "geoidDownload",
                f"The download needs {needed / 1e9:.1f} GB free on this computer, and there are {free / 1e9:.1f} GB. Free "
                "some space and try again; or choose the file if you have it.",
            )
        _receive(address, part, size, progress)
        _unpack(part, target, sha256, size, progress)
    except (OSError, http.client.HTTPException) as problem:
        raise GravitasError(
            "geoidDownload",
            f"The geoid grid could not be downloaded ({getattr(problem, 'reason', None) or problem}). Check the internet "
            "connection and try again: the download goes on from where it stopped. Or choose the file if you have it.",
        ) from problem
    part.unlink(missing_ok=True)
    return target


def _receive(address, part, size, progress) -> None:
    failures = 0
    while True:
        have = part.stat().st_size if part.is_file() else 0
        if have >= size:
            return
        try:
            _receive_once(address, part, have, size, progress)
            if part.stat().st_size >= size:
                return
            raise ConnectionError("the connection was closed before the end")
        except urllib.error.HTTPError as problem:
            if problem.code == 416:  # the server has nothing after this point: the file is not the expected one
                return
            if problem.code < 500 and problem.code != 429:
                raise
            cause = problem
        except (ConnectionError, TimeoutError, urllib.error.URLError, http.client.HTTPException) as problem:
            cause = problem
        now = part.stat().st_size if part.is_file() else 0
        failures = 0 if now > have else failures + 1
        if failures > len(WAITS):
            raise cause
        end = time.monotonic() + WAITS[max(failures - 1, 0)]
        while (left := end - time.monotonic()) > 0:
            progress(
                now // 1_000_000, size // 1_000_000,
                f"No connection. Trying again in {left:.0f} s; the {now // 1_000_000} MB received are kept.",
            )
            time.sleep(min(0.1, left))


def _receive_once(address, part, have, size, progress) -> None:
    headers = {"User-Agent": "gravitas-adjust"} | ({"Range": f"bytes={have}-"} if have else {})
    with urllib.request.urlopen(urllib.request.Request(address, headers=headers), timeout=STALLED) as answer:
        start = re.match(r"bytes (\d+)-", answer.headers.get("Content-Range") or "")
        goes_on = answer.status == 206 and start is not None and int(start[1]) == have
        length = answer.headers.get("Content-Length")
        if length is not None and int(length) + (have if goes_on else 0) != size:
            part.unlink(missing_ok=True)
            raise GravitasError(
                "geoidDownload",
                "The server gives another file, not the EGM2008 grid of NGA. Nothing was kept; try again later, or choose "
                "the file if you have it.",
            )
        with open(part, "ab" if goes_on else "wb") as stream:  # a server that ignores the range starts again
            done = have if goes_on else 0
            while packed := answer.read(1 << 18):
                progress(  # before writing: after Cancel nothing more is written
                    done // 1_000_000, size // 1_000_000,
                    f"Downloading the EGM2008 geoid grid: {done // 1_000_000} of {size // 1_000_000} MB",
                )
                stream.write(packed)
                done += len(packed)


def _unpack(part, target, sha256, size, progress) -> None:
    check, unpack, rest, done = hashlib.sha256(), zlib.decompressobj(31), b"", 0
    temporary = target.with_name(f"unpacking.{os.getpid()}.tmp")
    try:
        with open(part, "rb") as source, open(temporary, "wb") as stream:
            while packed := source.read(1 << 20):
                done += len(packed)
                progress(done // 1_000_000, size // 1_000_000, "Checking and unpacking the geoid grid...")
                rest += unpack.decompress(packed)
                whole = len(rest) // 4 * 4
                swapped = np.frombuffer(rest[:whole], ">u4").astype("<u4").tobytes()
                rest = rest[whole:]
                check.update(swapped)
                stream.write(swapped)
        if rest or not unpack.eof or check.hexdigest() != sha256:
            raise zlib.error("not the expected content")
        os.replace(temporary, target)
    except zlib.error as problem:
        part.unlink(missing_ok=True)
        raise GravitasError(
            "geoidDownload",
            "The downloaded geoid grid is not complete or is not the EGM2008 grid of NGA. Nothing was kept; try again "
            "later, or choose the file if you have it.",
        ) from problem
    finally:
        temporary.unlink(missing_ok=True)
