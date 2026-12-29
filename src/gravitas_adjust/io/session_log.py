"""Log of each session of the program, to find out what happened when something fails.

One text file per session in the folder logs of the program (the last 30 are kept). It says which windows were opened,
which buttons were pressed, which messages appeared and the errors with the place in the code. It never holds gravity
values, readings or coordinates: the digits of the texts are written as #, and the folder of the user as ~. It is never
sent anywhere. A disk that cannot be written is not an error: the program goes on without a log.
"""

from __future__ import annotations

import faulthandler
import os
import platform
import re
import threading
import traceback
from datetime import datetime
from pathlib import Path

from .settings import user_folder

KEPT = 30  # files
LARGEST = 5_000_000  # bytes of one file


class SessionLog:
    def __init__(self):
        self.path: Path | None = None
        self._stream = None
        self._lock = threading.Lock()
        self._written = 0
        self.errors = 0

    def start(self, version) -> None:
        self.errors = self._written = 0
        folder = user_folder() / "logs"
        try:
            folder.mkdir(parents=True, exist_ok=True)
            for old in sorted(folder.glob("session_*.log"))[: -(KEPT - 1)]:
                old.unlink(missing_ok=True)
            self.path = folder / f"session_{datetime.now():%Y-%m-%d_%H%M%S}_{os.getpid()}.log"
            self._stream = open(self.path, "a", encoding="utf-8")  # noqa: SIM115
            faulthandler.enable(self._stream)  # also a crash of a library leaves its place in the log
        except OSError:
            self.path = self._stream = None
            return
        import numpy
        import PySide6
        import scipy

        self.write(
            "start", f"GRAVITAS {version}", f"{platform.platform()}; Python {platform.python_version()}; "
            f"PySide6 {PySide6.__version__}; numpy {numpy.__version__}; scipy {scipy.__version__}", hide=False,
        )

    def write(self, kind, title, text="", hide=True) -> None:
        """One line. hide: digits as #, except in what the program itself names (kind)."""
        if self._stream is None:
            return
        words = " | ".join(part for part in (title, text) if part)
        words = words.replace(str(Path.home()), "~").replace("\n", " / ")
        if hide:
            words = re.sub(r"\d", "#", words)
        row = f"{datetime.now():%Y-%m-%d %H:%M:%S}  {kind:<8} {words}\n"
        with self._lock:
            if self._written > LARGEST:
                return
            try:
                self._stream.write(row)
                self._stream.flush()
                self._written += len(row)
            except (OSError, ValueError):
                self._stream = None

    def error(self, kind, value, trace) -> None:
        """An unexpected error: its type, its text without digits, and where it happened."""
        self.errors += 1
        self.write("ERROR", kind.__name__, str(value)[:300])
        for frame in traceback.extract_tb(trace)[-12:]:
            self.write("", f"   {Path(frame.filename).name}:{frame.lineno} {frame.name}", hide=False)

    def finish(self) -> None:
        if self._stream is not None:
            self.write("end", "closed in the normal way", f"{self.errors} unexpected errors", hide=False)
            faulthandler.disable()
            stream, self._stream = self._stream, None
            stream.close()


log = SessionLog()
