"""Finds the EGM2008 grid that the output needs, or asks the user for it."""

from __future__ import annotations

from ..core.errors import GravitasError
from ..core.geoid import GRID_NAME, Geoid
from ..io import settings
from .common import dialogs


def find_geoid(parent):
    """Path of a valid grid, or None when the user cancels. The choice is remembered on this computer."""
    path = settings.geoid_path()
    if path is not None:
        return path
    while True:
        answer = dialogs.question(
            parent, "Geoid model needed",
            "The free-air and Bouguer anomalies need the EGM2008 geoid grid of NGA (1 x 1 arc-minute, about 930 MB), "
            f"which is not on this computer yet. The file is named:\n\n{GRID_NAME}\n\nIf you have it, choose it now; "
            "GRAVITAS will remember where it is.",
            ["Choose the file...", "Cancel"], "Cancel",
        )
        if answer == "Cancel":
            return None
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
