"""Finds the EGM2008 grid that the output needs, downloads it or asks the user for it."""

from __future__ import annotations

from ..core.errors import GravitasError
from ..core.geoid import GRID_NAME, Geoid
from ..io import geoid_download, settings
from . import background
from .common import dialogs


def find_geoid(parent):
    """Path of a valid grid, or None when the user cancels. The choice is remembered on this computer."""
    path = settings.geoid_path()
    if path is not None:
        return path
    while True:
        answer = dialogs.question(
            parent, "Geoid model needed",
            "The free-air and Bouguer anomalies need the EGM2008 geoid grid of NGA (1 x 1 arc-minute), which is not on "
            "this computer yet. GRAVITAS can download it now (828 MB; it needs 1.8 GB free while it works and it uses "
            f"933 MB later; it is needed only once). If you already have the file, choose it; it is named:\n\n{GRID_NAME}",
            ["Download", "Choose the file...", "Cancel"], "Cancel",
        )
        if answer == "Cancel":
            return None
        if answer == "Download":
            path = download(parent)
            if path is not None:
                return path
            continue
        path = dialogs.open_file(parent, "Choose the EGM2008 grid", "All files (*)")
        if not path:
            return None
        try:
            Geoid(path)
        except GravitasError as problem:
            dialogs.error(parent, "Not the EGM2008 grid", problem.message)
            continue
        settings.put("geoid", path)
        return path


def download(parent):
    """Download in the background, with a window to see it and to cancel it. Path, or None."""
    try:
        return background.run(
            parent, "EGM2008 geoid grid", "Downloading the EGM2008 geoid grid...", geoid_download.download_grid,
            can_cancel=True,
        )
    except background.Cancelled:
        return None
    except GravitasError as problem:
        dialogs.error(parent, "Geoid grid not downloaded", problem.message)
        return None
