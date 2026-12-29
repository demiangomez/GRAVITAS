"""Copy of the work that was not saved, in the folder recovery of the project, in case the program stops suddenly.

The windows give their unsaved lines and values every few seconds. The folder always holds the unsaved work of this
moment, so it is empty after saving or closing in the normal way; if it is not empty when a project is opened, the last
session did not end well and the program offers that work.
"""

from __future__ import annotations

import json
import os
from datetime import datetime
from pathlib import Path

from .safe_files import to_text

FOLDER = "recovery"


class Recovery:
    def __init__(self, folder):
        self.folder = Path(folder) / FOLDER
        self.written: dict[str, str] = {}

    def _paths(self) -> list[Path]:
        return sorted(p for p in self.folder.glob("*.json") if not p.name.startswith("."))

    def keep(self, drafts: dict[str, dict]) -> bool:
        """Leave in the folder exactly these drafts. False when the disk does not allow it (it is not an error)."""
        texts = {name: to_text(content) for name, content in drafts.items()}
        if texts == self.written:
            return True
        try:
            if texts:
                self.folder.mkdir(exist_ok=True)
            for name, text in texts.items():
                if self.written.get(name) != text:
                    path = self.folder / f"{name}.json"
                    temporary = path.with_name(path.name + ".new")
                    temporary.write_text(text, encoding="utf-8")
                    os.replace(temporary, path)
            for path in self._paths() if self.folder.is_dir() else []:
                if path.stem not in texts:
                    path.unlink()
            if not texts and self.folder.is_dir() and not any(self.folder.iterdir()):
                self.folder.rmdir()
        except OSError:
            return False
        self.written = texts
        return True

    def found(self) -> list[dict]:
        """Drafts of a session that did not end well, the oldest first; those that cannot be read are left out."""
        drafts = []
        for path in self._paths() if self.folder.is_dir() else []:
            try:
                content = json.loads(path.read_text(encoding="utf-8"))
                saved = datetime.fromtimestamp(path.stat().st_mtime)
            except (OSError, ValueError):
                continue
            if isinstance(content, dict) and content.get("format") == "gravitas-draft":
                drafts.append(content | {"saved": saved})
        return sorted(drafts, key=lambda d: d["saved"])

    def clear(self) -> None:
        self.written = {"": ""}  # so that keep looks at the folder again
        self.keep({})
