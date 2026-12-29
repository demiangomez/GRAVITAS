"""Only a correct tag can publish a version (tools/check_release.py)."""

import subprocess
import sys
from pathlib import Path

import pytest

TOOL = Path(__file__).parents[1] / "tools" / "check_release.py"


@pytest.fixture
def repository(tmp_path):
    def git(*command):
        identity = ["-c", "user.name=Test", "-c", "user.email=test@example.org", "-c", "commit.gpgsign=false"]
        subprocess.run(["git", *identity, *command], cwd=tmp_path, check=True, capture_output=True)

    git("init", "-q", "-b", "main")
    (tmp_path / "CHANGELOG.md").write_text("# Changes\n\n## 2.1.0 (not published yet)\n\n## 2.0.0 (2027-01-10)\n")
    git("add", ".")
    git("commit", "-q", "-m", "first")
    git("tag", "matlab-1.1.0")
    git("tag", "2.0.0.dev0")
    return git


def check(folder, tag):
    run = subprocess.run([sys.executable, str(TOOL), tag, "main"], cwd=folder, capture_output=True, text=True)
    return run.returncode, run.stdout


@pytest.mark.parametrize("tag", ["2.0.0", "2.0.0rc1", "2.1.0rc1"])
def test_correct_tags(repository, tmp_path, tag):
    repository("tag", tag)
    assert check(tmp_path, tag) == (0, f"RELEASE PASS {tag}\n")


@pytest.mark.parametrize("tag, reason", [
    ("1.9.0", "MATLAB"), ("2.0", "form"), ("v2.0.0", "form"), ("2.00.0", "form"), ("2.0.0.dev0", "form"),
    ("matlab-1.1.0", "form"), ("2.1.0", "yyyy-mm-dd"), ("2.2.0", "CHANGELOG"),
])
def test_wrong_tags(repository, tmp_path, tag, reason):
    if tag not in ("matlab-1.1.0", "2.0.0.dev0"):
        repository("tag", tag)
    code, text = check(tmp_path, tag)
    assert code == 1 and reason in text


def test_tag_that_does_not_exist_is_outside_main_or_goes_back(repository, tmp_path):
    assert "does not exist" in check(tmp_path, "2.0.0")[1]
    repository("switch", "-q", "-c", "other")
    repository("commit", "-q", "--allow-empty", "-m", "outside")
    repository("tag", "2.0.0")
    assert "not in main" in check(tmp_path, "2.0.0")[1]
    repository("tag", "2.0.0rc1", "main")
    assert "higher version" in check(tmp_path, "2.0.0rc1")[1]
