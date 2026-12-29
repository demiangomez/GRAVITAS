"""Files that the user asks for (solutions, tables, maps): written complete, or not written."""

from __future__ import annotations

import os
from contextlib import contextmanager
from pathlib import Path


@contextmanager
def whole_file(path):
    """Gives another name in the same folder to write; the file takes its real name only when it is complete.

    An error leaves the file that was there before as it was.
    """
    path = Path(path)
    temporary = path.with_name(f"~{os.getpid()}_{path.name}")
    try:
        yield temporary
        os.replace(temporary, path)
    finally:
        try:
            temporary.unlink(missing_ok=True)
        except OSError:
            pass
