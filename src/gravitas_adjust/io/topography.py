"""Elevation for the background of the maps (MATLAB gravitas_topography and gravitas_map_colours).

SRTM15+ (15 arc-seconds) or, when it is not available, ETOPO1 (1 arc-minute) of the map region, from the NOAA ERDDAP
server; a few hundred kilobytes, kept on this computer for the next time. Without internet and without a saved copy the
maps are drawn without relief. Set the environment variable GRAVITAS_NO_DOWNLOAD to 1 to never download.

References: Amante C, Eakins BW (2009) ETOPO1 1 Arc-Minute Global Relief Model, NOAA Technical Memorandum NESDIS
NGDC-24. SRTM15_PLUS, D. T. Sandwell, Scripps Institution of Oceanography, NOAA CoastWatch ERDDAP dataset srtm15plus.
"""

from __future__ import annotations

import io
import math
import os
import sys
import urllib.request
from pathlib import Path

import numpy as np

MODELS = (("SRTM15+", "srtm15plus", "z", 240), ("ETOPO1", "etopo180", "altitude", 60))  # last: nodes per degree
SERVER = "https://coastwatch.pfeg.noaa.gov/erddap/griddap"
MARGIN = 3 / 60  # degrees beyond the map

CLASS_LIMITS = (0, 200, 500, 1000, 2000, 3000, 6000)  # m, one fixed scale for every map
# palette of the NOAA ETOPO1 relief map (etopo1.cpt of GMT) at the middle of each class, lightened 60 % towards white
_MIDDLES = np.array([[62, 206, 106], [223, 224, 167], [249, 211, 160], [230, 184, 87], [168, 154, 31], [156, 113, 7]])
CLASS_COLOURS = 0.4 * _MIDDLES / 255 + 0.6
SEA_COLOUR = (0.78, 0.89, 0.96)


def user_folder() -> Path:
    """Folder of this computer where the program keeps its downloads (elevations and the geoid grid)."""
    if os.environ.get("GRAVITAS_DATA"):
        return Path(os.environ["GRAVITAS_DATA"])
    if sys.platform == "win32":
        return Path(os.environ.get("LOCALAPPDATA", Path.home() / "AppData" / "Local")) / "GRAVITAS"
    if sys.platform == "darwin":
        return Path.home() / "Library" / "Application Support" / "GRAVITAS"
    return Path(os.environ.get("XDG_DATA_HOME", Path.home() / ".local" / "share")) / "gravitas"


def topography(lon_limits, lat_limits):
    """(elevation, lon, lat, source) for a region; elevation is None when there are no data."""
    lon_limits = max(-180, lon_limits[0] - MARGIN), min(180, lon_limits[1] + MARGIN)
    lat_limits = max(-90, lat_limits[0] - MARGIN), min(90, lat_limits[1] + MARGIN)
    for name, dataset, variable, density in MODELS:
        span = max(lon_limits[1] - lon_limits[0], lat_limits[1] - lat_limits[0])
        stride = max(1, math.ceil(span * density / 600))
        west, south = (math.floor(v * 10) for v in (lon_limits[0], lat_limits[0]))
        east, north = (math.ceil(v * 10) for v in (lon_limits[1], lat_limits[1]))
        file = user_folder() / "topography" / f"{dataset}_{west}_{east}_{south}_{north}_s{stride}.npz"
        try:
            if not file.is_file():
                if os.environ.get("GRAVITAS_NO_DOWNLOAD") == "1":
                    continue
                query = f"[({south / 10}):{stride}:({north / 10})][({west / 10}):{stride}:({east / 10})]"
                _download(f"{SERVER}/{dataset}.nc?{variable}{query}", variable, file)
            with np.load(file) as saved:
                return saved["elevation"], saved["lon"], saved["lat"], name
        except Exception:  # no internet, server down, damaged copy: try the next source
            continue
    return None, None, None, "none"


def _download(url, variable, file) -> None:
    from scipy.io import netcdf_file

    address = url.replace("[", "%5B").replace("]", "%5D")
    request = urllib.request.Request(address, headers={"User-Agent": "gravitas-adjust"})
    with urllib.request.urlopen(request, timeout=60) as answer:  # measured: 21 s for the example region
        data = answer.read()
    with netcdf_file(io.BytesIO(data), mmap=False) as content:
        lat, lon = (np.array(content.variables[k][:], dtype=float) for k in ("latitude", "longitude"))
        elevation = np.array(content.variables[variable][:], dtype=float)
    if elevation.size == 0 or not np.any(np.isfinite(elevation)):
        raise ValueError("no elevations in the answer")
    if lat[0] > lat[-1]:
        lat, elevation = lat[::-1], elevation[::-1]
    file.parent.mkdir(parents=True, exist_ok=True)
    temporary = file.with_suffix(f".{os.getpid()}.tmp.npz")
    np.savez_compressed(temporary, elevation=elevation.astype("float32"), lon=lon, lat=lat)
    os.replace(temporary, file)


def shaded_image(elevation, lon, lat) -> np.ndarray:
    """Colours (rows, columns, 3) with a weak relief, light from the north-west; the sea in one colour."""
    elevation = np.asarray(elevation, dtype=float)
    sea = ~(elevation >= 0)
    land = np.clip(np.nan_to_num(elevation), 0, CLASS_LIMITS[-1] - 1)
    flat = CLASS_COLOURS[np.digitize(land, CLASS_LIMITS) - 1]
    metres = math.pi / 180 * 6370997
    gradient_y, gradient_x = np.gradient(elevation, np.mean(np.diff(lat)) * metres, np.mean(np.diff(lon)) * metres)
    gradient_x = gradient_x / np.cos(np.radians(lat))[:, None]
    angle = np.degrees(np.arctan((gradient_x - gradient_y) * math.sqrt(0.5)))
    factor = np.nan_to_num(0.35 * np.tanh(angle / 10))[..., None]
    image = np.clip(flat * (1 - np.abs(factor)) + factor * (factor > 0), 0, 1)
    image[sea] = SEA_COLOUR
    return image
