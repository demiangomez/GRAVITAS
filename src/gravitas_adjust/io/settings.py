"""Folder and settings of the program on this computer (elevations, geoid grid, last project)."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

from ..core.geoid import GRID_NAME


def user_folder() -> Path:
    """Folder where the program keeps its downloads and settings. GRAVITAS_DATA changes it."""
    if os.environ.get("GRAVITAS_DATA"):
        return Path(os.environ["GRAVITAS_DATA"])
    if sys.platform == "win32":
        return Path(os.environ.get("LOCALAPPDATA", Path.home() / "AppData" / "Local")) / "GRAVITAS"
    if sys.platform == "darwin":
        return Path.home() / "Library" / "Application Support" / "GRAVITAS"
    return Path(os.environ.get("XDG_DATA_HOME", Path.home() / ".local" / "share")) / "gravitas"


def _read() -> dict:
    try:
        content = json.loads((user_folder() / "settings.json").read_text(encoding="utf-8"))
        return content if isinstance(content, dict) else {}
    except (OSError, ValueError):
        return {}


def get(name: str, default=None):
    return _read().get(name, default)


def put(name: str, value) -> None:
    """Remember a value. A folder that cannot be written is not an error: the program asks again next time."""
    content = _read() | {name: value}
    path = user_folder() / "settings.json"
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = path.with_name(f"settings.{os.getpid()}.tmp")
        temporary.write_text(json.dumps(content, indent=2), encoding="utf-8")
        os.replace(temporary, path)
    except OSError:
        pass


def geoid_path() -> Path | None:
    """EGM2008 grid: the file the user chose, or the one in the folder of the program."""
    for path in (get("geoid"), user_folder() / "egm2008" / GRID_NAME):
        if path and Path(path).is_file():
            return Path(path)
    return None
