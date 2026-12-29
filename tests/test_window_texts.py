"""The texts of the windows (tools/check_window_texts.py): no promise about a file, and "gravity line" in full."""

import subprocess
import sys
from pathlib import Path

import gravitas_adjust

TOOL = Path(__file__).parents[1] / "tools" / "check_window_texts.py"


def run(*arguments):
    return subprocess.run([sys.executable, str(TOOL), *map(str, arguments)], capture_output=True, text=True)


def test_the_texts_of_the_program_are_correct():
    result = run(Path(gravitas_adjust.__file__).parent)  # the program that is tested, also when it is installed
    assert result.returncode == 0, result.stdout


def test_a_promise_is_stopped(tmp_path):
    text = tmp_path / "window.py"
    text.write_text('TEXT = "The file will give these stations their coordinates and height."\n')
    result = run(text)
    assert result.returncode == 1 and "FILE PROMISE" in result.stdout
    text.write_text('TEXT = "Only stations without a height can be updated from a file."\n')
    assert run(text).returncode == 0


def test_line_alone_is_stopped(tmp_path):
    text = tmp_path / "window.py"
    for bad in (
        '"Update the saved lines?"',
        'f"Station {name} is not in line {line}."',
        '"The gravity line was saved. Close the window. Open the line again."',
        '"The file must have one station per line."',
    ):
        text.write_text(f"TEXT = {bad}\n")
        result = run(text)
        assert result.returncode == 1 and "LINE " in result.stdout, bad
    for good in (
        '"Update the saved gravity lines?"',
        '"The gravity line has no observations. Load the line again."',
        '"Load the file and press Save line."',
        '"Choose Lines > Add/Edit gravity line."',
        '"lines"',
    ):
        text.write_text(f"TEXT = {good}\n")
        assert run(text).returncode == 0, good
