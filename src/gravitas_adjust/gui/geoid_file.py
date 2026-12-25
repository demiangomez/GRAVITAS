"""Finds the EGM2008 grid that the output needs, downloads it or asks the user for it."""

from __future__ import annotations

import threading

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication, QProgressDialog

from ..core.errors import GravitasError
from ..core.geoid import GRID_NAME, Geoid
from ..io import geoid_download, settings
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
            "this computer yet. GRAVITAS can download it now (828 MB; it uses 933 MB of disk and it is needed only "
            f"once). If you already have the file, choose it; it is named:\n\n{GRID_NAME}",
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
    box = QProgressDialog("Downloading the EGM2008 geoid grid...", "Cancel", 0, geoid_download.BYTES // 1_000_000, parent)
    box.setWindowTitle("EGM2008 geoid grid")
    box.setWindowModality(Qt.WindowModality.WindowModal)
    box.setMinimumDuration(0)
    state = {"done": 0, "cancel": False, "path": None, "problem": None}

    def progress(done):
        state["done"] = done
        if state["cancel"]:
            raise geoid_download.Cancelled

    def work():
        try:
            state["path"] = geoid_download.download_grid(progress)
        except geoid_download.Cancelled:
            pass
        except Exception as problem:
            state["problem"] = problem

    thread = threading.Thread(target=work, daemon=True)
    thread.start()
    while thread.is_alive():
        megabytes = state["done"] // 1_000_000
        box.setValue(min(megabytes, box.maximum() - 1))  # the last step closes the window
        box.setLabelText(f"Downloading the EGM2008 geoid grid: {megabytes} of {box.maximum()} MB")
        QApplication.processEvents()
        if box.wasCanceled():
            state["cancel"] = True
            break
        thread.join(0.05)
    box.close()
    box.deleteLater()
    if state["problem"] is not None:
        dialogs.error(parent, "Geoid grid not downloaded", str(getattr(state["problem"], "message", state["problem"])))
    return state["path"]
