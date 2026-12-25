"""Download of the EGM2008 geoid grid (1 x 1 arc-minute) of NGA.

The page of NGA offers only the 2.5-minute grid (EGM2008_Interpolation_Grid.zip, seen 2026-08-29) and is often out of
service. The original 1-minute file is in the public folder listed at https://github.com/jjimenezshaw/EGM2008_data, with
the bytes in the other order (big endian). It is turned here into the small endian file of NGA, and it is accepted only
when its SHA-256 is the one of that file.
"""

from __future__ import annotations

import hashlib
import os
import urllib.request
import zlib
from pathlib import Path

import numpy as np

from ..core.errors import GravitasError
from ..core.geoid import GRID_NAME
from .settings import user_folder

ADDRESS = "https://grid-partner-share.s3.amazonaws.com/egm2008/Und_min1x1_egm2008_isw%3D82_WGS84_TideFree.gz"
SHA256 = "847e7e219c926282b3dd21312b79f6f02904f4065c28dc89acb909738e97269b"
BYTES = 828_253_925  # of the compressed file


class Cancelled(Exception):
    pass


def download_grid(progress=lambda done: None, address=ADDRESS, sha256=SHA256) -> Path:
    """Download the grid to the folder of the program. progress(bytes) may raise Cancelled. Nothing is left on error."""
    target = user_folder() / "egm2008" / GRID_NAME
    part = target.with_name(f"download.{os.getpid()}.part")
    check, unpack, rest, done = hashlib.sha256(), zlib.decompressobj(31), b"", 0
    try:
        target.parent.mkdir(parents=True, exist_ok=True)
        request = urllib.request.Request(address, headers={"User-Agent": "gravitas-adjust"})
        with urllib.request.urlopen(request, timeout=60) as answer, open(part, "wb") as stream:
            while packed := answer.read(1 << 20):
                done += len(packed)
                progress(done)
                rest += unpack.decompress(packed)
                whole = len(rest) // 4 * 4
                swapped = np.frombuffer(rest[:whole], ">u4").astype("<u4").tobytes()
                rest = rest[whole:]
                check.update(swapped)
                stream.write(swapped)
        if rest or not unpack.eof or check.hexdigest() != sha256:
            raise GravitasError(
                "geoidDownload",
                "The downloaded geoid grid is not complete or is not the EGM2008 grid of NGA. Nothing was kept; try again "
                "later, or choose the file if you have it.",
            )
        os.replace(part, target)
        return target
    except (OSError, zlib.error) as problem:
        raise GravitasError(
            "geoidDownload",
            f"The geoid grid could not be downloaded ({problem}). Check the internet connection and that this computer has "
            "1 GB free, and try again; or choose the file if you have it.",
        ) from problem
    finally:
        part.unlink(missing_ok=True)
