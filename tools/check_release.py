"""Check a tag before a version is published. The workflow publish.yml runs it first.

Usage: python3 tools/check_release.py TAG [BRANCH]     (default branch: origin/main; rc 0 the tag is correct, 1 it is not)
A correct tag is 2.0.0 or 2.0.0rc1 (a rehearsal, only for TestPyPI), from 2.0.0 on; it is higher than the tags before it,
its commit is in the branch, and CHANGELOG.md of that commit has its version with a date.
"""

import re
import subprocess
import sys

FORM = re.compile(r"^(\d+)\.(\d+)\.(\d+)(?:rc(\d+))?$")


def git(*command) -> subprocess.CompletedProcess:
    return subprocess.run(["git", *command], capture_output=True, text=True)


def order(tag: str) -> tuple | None:
    found = FORM.match(tag)
    if not found or tag != ".".join(str(int(n)) for n in found.groups()[:3]) + (f"rc{int(found[4])}" if found[4] else ""):
        return None
    return (*(int(n) for n in found.groups()[:3]), int(found[4]) if found[4] else float("inf"))


def problems(tag: str, branch: str) -> list[str]:
    number = order(tag)
    if number is None:
        return [f"{tag}: the form is N.N.N or N.N.NrcN, for example 2.0.0"]
    found = []
    if number[0] < 2:
        found.append(f"{tag}: versions before 2.0.0 are of the MATLAB program")
    if git("rev-parse", "--verify", "--quiet", f"refs/tags/{tag}").returncode:
        return [*found, f"{tag}: the tag does not exist"]
    if git("merge-base", "--is-ancestor", f"{tag}^{{commit}}", branch).returncode:
        found.append(f"{tag}: its commit is not in {branch}")
    others = [other for other in git("tag").stdout.split() if other != tag and order(other)]
    if higher := [other for other in others if order(other) > number]:
        found.append(f"{tag}: there is a higher version already ({', '.join(higher)})")
    version = tag.split("rc")[0]
    changes = git("show", f"{tag}:CHANGELOG.md").stdout
    title = r"\(\d{4}-\d\d-\d\d\)" if tag == version else r"\("
    if not re.search(rf"(?m)^## {re.escape(version)} {title}", changes):
        found.append(f"{tag}: CHANGELOG.md needs the title '## {version} (yyyy-mm-dd)'")
    return found


def main(arguments: list[str]) -> int:
    if len(arguments) not in (1, 2):
        print(__doc__)
        return 2
    found = problems(arguments[0], arguments[1] if len(arguments) == 2 else "origin/main")
    print(*found, sep="\n", end="\n" if found else "")
    print(f"RELEASE {'FAIL' if found else 'PASS'} {arguments[0]}")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
