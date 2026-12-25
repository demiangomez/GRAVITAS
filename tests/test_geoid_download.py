"""Download of the geoid grid, with a small file and a server on this computer."""

import gzip
import hashlib
import http.server
import threading

import numpy as np
import pytest

from gravitas_adjust.core.errors import GravitasError
from gravitas_adjust.gui import geoid_file
from gravitas_adjust.io import geoid_download, settings

VALUES = np.random.default_rng(1).normal(size=700_001).astype("<f4")
SMALL = hashlib.sha256(VALUES.tobytes()).hexdigest()


@pytest.fixture
def server():
    content = {"/good": gzip.compress(VALUES.astype(">f4").tobytes(), 1)}
    content["/cut"] = content["/good"][:-1000]
    other = VALUES.copy()
    other[5] += 1
    content["/other"] = gzip.compress(other.astype(">f4").tobytes(), 1)
    content["/page"] = b"<html>out of service</html>"

    class Handler(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            body = content.get(self.path)
            self.send_response(200 if body else 404)
            self.end_headers()
            self.wfile.write(body or b"")

        def log_message(self, *_):
            pass

    made = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=made.serve_forever, daemon=True).start()
    yield f"http://127.0.0.1:{made.server_port}"
    made.shutdown()


def folder():
    return sorted(p.name for p in (settings.user_folder() / "egm2008").iterdir())


def test_good_file(server):
    path = geoid_download.download_grid(address=f"{server}/good", sha256=SMALL)
    assert path.read_bytes() == VALUES.tobytes() and settings.geoid_path() == path and folder() == [path.name]


@pytest.mark.parametrize("name", ["cut", "other", "page", "missing"])
def test_wrong_file(server, name):
    with pytest.raises(GravitasError):
        geoid_download.download_grid(address=f"{server}/{name}", sha256=SMALL)
    assert folder() == [] and settings.geoid_path() is None


def test_cancel(server):
    def stop(done):
        raise geoid_download.Cancelled

    with pytest.raises(geoid_download.Cancelled):
        geoid_download.download_grid(stop, f"{server}/good", SMALL)
    assert folder() == []


def test_window(server, qtbot, answers, monkeypatch):
    real = geoid_download.download_grid
    monkeypatch.setattr(geoid_download, "download_grid", lambda progress: real(progress, f"{server}/other", SMALL))
    answers.give("Download", "Cancel")
    assert geoid_file.find_geoid(None) is None
    assert [s[1] for s in answers.said] == ["Geoid model needed", "Geoid grid not downloaded", "Geoid model needed"]
    monkeypatch.setattr(geoid_download, "download_grid", lambda progress: real(progress, f"{server}/good", SMALL))
    answers.give("Download")
    assert geoid_file.find_geoid(None).read_bytes() == VALUES.tobytes()
