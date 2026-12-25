"""Writes the files of a project so that no accident loses them.

  - A file is first written complete with another name (.new) and then takes the place of the old one: a power cut, a
    crash or a full disk never leaves half a file.
  - The version it replaces is kept in the folder backup of the project (one previous version of each file).
  - Several files that go together (the coordinates of a station in all its lines) change all or none: the list of
    files is written first in pending_changes.json, and a program that was stopped in the middle finishes the change
    the next time the project is opened.
"""

from __future__ import annotations

import json
import math
import os
import shutil
import sys
import time
from datetime import datetime
from pathlib import Path

import numpy as np

from ..core.errors import GravitasError

PENDING = "pending_changes.json"
BACKUP = "backup"
NEW = ".new"


def plain(value):
    if isinstance(value, np.ndarray):
        return [plain(v) for v in value.tolist()]
    if isinstance(value, (list, tuple)):
        return [plain(v) for v in value]
    if isinstance(value, dict):
        return {k: plain(v) for k, v in value.items()}
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, np.generic):
        return plain(value.item())
    return value


def to_text(content: dict) -> str:
    """JSON with one element of each list per line, easy to read and to compare."""
    parts = []
    for key, value in content.items():
        value = plain(value)
        if isinstance(value, list) and value and isinstance(value[0], (dict, list)):
            rows = ",\n".join("    " + json.dumps(v, ensure_ascii=False, allow_nan=False) for v in value)
            text = f"[\n{rows}\n  ]"
        else:
            text = json.dumps(value, ensure_ascii=False, allow_nan=False)
        parts.append(f"  {json.dumps(key)}: {text}")
    return "{\n" + ",\n".join(parts) + "\n}\n"


def _new(path: Path) -> Path:
    return path.with_name(path.name + NEW)


def _write_new(path: Path, text: str) -> None:
    with open(_new(path), "w", encoding="utf-8", newline="\n") as stream:
        stream.write(text)
        stream.flush()
        os.fsync(stream.fileno())


def _replace(source: Path, target: Path) -> None:
    """os.replace; in Windows an antivirus or OneDrive can hold a file for a moment, so it tries for one second."""
    for attempt in range(11):
        try:
            os.replace(source, target)
            return
        except PermissionError:
            if sys.platform != "win32" or attempt == 10:
                raise
            time.sleep(0.1)


def read(path: Path) -> str:
    """Text of a file of the project. A file that another program holds is not a damaged file: it tries for one second,
    as _replace does, and then says so."""
    for attempt in range(11):
        try:
            return path.read_bytes().decode("utf-8")
        except OSError as problem:
            if isinstance(problem, PermissionError) and sys.platform == "win32" and attempt < 10:
                time.sleep(0.1)
                continue
            raise GravitasError(
                "held",
                f"{path.name}: the file cannot be read now ({problem.strerror or problem}). Another program may be using "
                "it, its folder may be on a disk or a cloud service that does not answer, or you may not have permission "
                "to read it. Nothing was changed; try again.",
            ) from problem


def backup_path(folder: Path, path: Path) -> Path:
    return folder / BACKUP / path.relative_to(folder)


def _keep_previous(folder: Path, path: Path) -> None:
    if path.is_file():
        kept = backup_path(folder, path)
        kept.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, _new(kept))
        _replace(_new(kept), kept)


def _same(path: Path, text: str) -> bool:
    try:
        return path.read_bytes() == text.encode("utf-8")
    except OSError:
        return False


def write_files(folder: Path, contents: dict[Path, dict]) -> None:
    """Write one or several files of the project folder: all of them, or none when there is a problem."""
    folder = Path(folder)
    texts = {path: to_text(content) for path, content in contents.items()}
    texts = {path: text for path, text in texts.items() if not _same(path, text)}  # keeps the older backup
    if not texts:
        return
    journal, done, had = folder / PENDING, [], {path: path.is_file() for path in texts}
    try:
        for path, text in texts.items():
            _write_new(path, text)
        for path in texts:
            _keep_previous(folder, path)
        if len(texts) > 1:
            _write_new(journal, to_text({"files": [path.relative_to(folder).as_posix() for path in texts]}))
            _replace(_new(journal), journal)
        for path in texts:
            _replace(_new(path), path)
            done.append(path)
    except OSError as problem:
        for path in done:  # back to the previous version
            try:
                if had[path]:
                    shutil.copyfile(backup_path(folder, path), path)
                else:
                    path.unlink()
            except OSError:
                pass
        _remove([journal, _new(journal), *(_new(p) for p in texts), *(_new(backup_path(folder, p)) for p in texts)])
        name = path.relative_to(folder).as_posix()
        raise GravitasError(
            "write",
            f"The file {name} of the project cannot be written: {problem.strerror or problem}. Nothing was changed.",
        ) from problem
    _remove([journal])


def _remove(paths) -> None:
    for path in paths:
        try:
            path.unlink(missing_ok=True)
        except OSError:
            pass


def finish_pending(folder: Path) -> None:
    """Complete a change of several files that was stopped in the middle, and clean what a stopped write left."""
    folder = Path(folder)
    journal = folder / PENDING
    if journal.is_file():
        try:
            names = json.loads(read(journal))["files"]
            paths = [folder / name for name in names]
            if any(folder.resolve() not in path.resolve().parents for path in paths):
                raise ValueError("a file outside the project")
            for path in paths:
                if _new(path).is_file():
                    _replace(_new(path), path)
            journal.unlink()
        except (OSError, ValueError, KeyError, TypeError) as problem:
            raise GravitasError(
                "pending", f"A change of this project was interrupted and cannot be completed ({PENDING}: {problem})."
            ) from problem
    for place in (folder, folder / BACKUP):
        for part in (place, place / "lines", place / "instruments"):
            _remove(part.glob("*.json" + NEW))


def restore(folder: Path, path: Path) -> None:
    """Put the previous version of a damaged file back; the damaged one goes to backup/damaged."""
    kept = backup_path(folder, path)
    try:
        if path.exists():
            aside = folder / BACKUP / "damaged" / f"{datetime.now():%Y-%m-%d_%H%M%S}_{path.name}"
            aside.parent.mkdir(parents=True, exist_ok=True)
            _replace(path, aside)
        shutil.copyfile(kept, _new(path))
        _replace(_new(path), path)
    except OSError as problem:
        raise GravitasError("write", f"The file {path} cannot be recovered: {problem.strerror or problem}.") from problem
