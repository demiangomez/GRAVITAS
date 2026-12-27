"""The windows do not say what a file will do before it is read (tools/check_window_texts.py)."""

import subprocess
import sys
from pathlib import Path

import gravitas_adjust

TOOL = Path(__file__).parents[1] / "tools" / "check_window_texts.py"


def run(*arguments):
    return subprocess.run([sys.executable, str(TOOL), *map(str, arguments)], capture_output=True, text=True)


def test_no_window_promises_what_a_file_will_do():
    result = run(Path(gravitas_adjust.__file__).parent)  # the program that is tested, also when it is installed
    assert result.returncode == 0, result.stdout


def test_a_promise_is_stopped(tmp_path):
    text = tmp_path / "window.py"
    text.write_text('TEXT = "The file will give these stations their coordinates and height."\n')
    result = run(text)
    assert result.returncode == 1 and "FILE PROMISE" in result.stdout
    text.write_text('TEXT = "Only stations without a height can be updated from a file."\n')
    assert run(text).returncode == 0
