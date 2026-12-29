"""Download of the geoid grid, with a small file and a server on this computer that fails in every way."""

import gzip
import hashlib
import http.server
import threading

import numpy as np
import pytest

from gravitas_adjust.core.errors import GravitasError
from gravitas_adjust.gui import background, geoid_file
from gravitas_adjust.io import geoid_download, settings

VALUES = np.random.default_rng(1).normal(size=700_001).astype("<f4")
SMALL = hashlib.sha256(VALUES.tobytes()).hexdigest()
GOOD = gzip.compress(VALUES.astype(">f4").tobytes(), 1)
OTHER = VALUES.copy()
OTHER[5] += 1
FILES = {"/good": GOOD, "/other": gzip.compress(OTHER.astype(">f4").tobytes(), 1), "/page": b"<html>out of service</html>"}


@pytest.fixture
def server(monkeypatch):
    """Address of a server; server.cut: bytes that it sends before it closes the connection; server.down: no answer."""
    monkeypatch.setattr(geoid_download, "WAITS", (0.05, 0.05, 0.05))

    class Handler(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            made.asked.append(self.headers.get("Range"))
            if made.down:
                self.close_connection = True
                return
            body = FILES.get(self.path)
            start = int((self.headers.get("Range") or "bytes=0-")[6:-1]) if made.ranges else 0
            if body is None:
                self.send_response(made.missing)
                self.end_headers()
                return
            self.send_response(206 if start else 200)
            self.send_header("Content-Length", str(len(body) - start))
            if start:
                self.send_header("Content-Range", f"bytes {start}-{len(body) - 1}/{len(body)}")
            self.end_headers()
            self.wfile.write(body[start:][: made.cut])

        def log_message(self, *_):
            pass

    made = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    made.asked, made.cut, made.down, made.ranges, made.missing = [], None, False, True, 404
    threading.Thread(target=made.serve_forever, daemon=True).start()
    made.address = f"http://127.0.0.1:{made.server_port}"
    yield made
    made.shutdown()


def get(server, name="good", progress=lambda *_: None):
    return geoid_download.download_grid(progress, f"{server.address}/{name}", SMALL, len(FILES.get(f"/{name}", GOOD)))


def folder():
    return sorted(p.name for p in (settings.user_folder() / "egm2008").iterdir())


def test_good_file(server):
    path = get(server)
    assert path.read_bytes() == VALUES.tobytes() and settings.geoid_path() == path and folder() == [path.name]


@pytest.mark.parametrize("name", ["other", "page", "missing"])
def test_wrong_file(server, name):
    with pytest.raises(GravitasError):
        get(server, name)
    assert folder() == [] and settings.geoid_path() is None and len(server.asked) == 1


def test_file_of_another_size(server):
    with pytest.raises(GravitasError, match="another file"):
        geoid_download.download_grid(address=f"{server.address}/page", sha256=SMALL, size=len(GOOD))
    assert folder() == [] and len(server.asked) == 1


def test_connection_cut_many_times(server):
    server.cut = len(GOOD) // 5
    assert get(server).read_bytes() == VALUES.tobytes()
    starts = [int((r or "bytes=0-")[6:-1]) for r in server.asked]
    assert len(starts) == 6 and starts == sorted(set(starts))  # it always goes on, never from the beginning


def test_server_without_ranges_starts_again(server):
    server.cut, server.ranges = len(GOOD) // 2, False
    seen = []

    def progress(done, total, text):
        if "No connection" in text:
            server.cut = None
        seen.append(text)

    assert get(server, progress=progress).read_bytes() == VALUES.tobytes()
    assert len(server.asked) == 2 and any("are kept" in text for text in seen)


def test_no_internet_and_then_it_goes_on(server):
    server.cut = len(GOOD) // 2

    def progress(done, total, text):
        if "No connection" in text:
            server.down = True

    with pytest.raises(GravitasError, match="goes on from where it stopped"):
        get(server, progress=progress)
    assert folder() == [geoid_download.PART] and len(server.asked) == 5  # and three attempts more, and it gives up
    server.asked.clear()
    server.down, server.cut = False, None
    assert get(server).read_bytes() == VALUES.tobytes()
    assert server.asked == [f"bytes={len(GOOD) // 2}-"] and len(folder()) == 1


def test_server_error_is_tried_again(server):
    server.missing = 503
    with pytest.raises(GravitasError):
        get(server, "missing")
    assert len(server.asked) == 4


def test_cancel_keeps_what_was_received(server):
    def stop(done, total, text):
        if background.Cancelled in stopped or stopped.append(background.Cancelled):
            raise background.Cancelled  # at the second block

    stopped = []

    with pytest.raises(background.Cancelled):
        get(server, progress=stop)
    assert folder() == [geoid_download.PART]
    assert get(server).read_bytes() == VALUES.tobytes() and server.asked[-1].startswith("bytes=")


def test_disk_too_small(server, monkeypatch):
    import collections

    usage = collections.namedtuple("usage", "total used free")
    monkeypatch.setattr(geoid_download.shutil, "disk_usage", lambda path: usage(1, 1, 1000))
    with pytest.raises(GravitasError, match="GB free"):
        get(server)
    assert not server.asked


def test_window(server, qtbot, answers, monkeypatch):
    real = geoid_download.download_grid

    def from_server(name):
        return lambda progress: real(progress, f"{server.address}/{name}", SMALL, len(FILES[f"/{name}"]))

    monkeypatch.setattr(geoid_download, "download_grid", from_server("other"))
    answers.give("Download", "Cancel")
    assert geoid_file.find_geoid(None) is None
    assert [s[1] for s in answers.said] == ["Geoid model needed", "Geoid grid not downloaded", "Geoid model needed"]
    monkeypatch.setattr(geoid_download, "download_grid", from_server("good"))
    answers.give("Download")
    assert geoid_file.find_geoid(None).read_bytes() == VALUES.tobytes()
