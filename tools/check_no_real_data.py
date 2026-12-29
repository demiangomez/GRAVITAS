"""Stops a commit or a push that would put data in the repository: only the synthetic example is allowed.

Every tracked file that is not source code must be in tools/allowed_data.txt with its SHA-256. To allow a new synthetic
file: python tools/check_no_real_data.py --allow PATH
"""
import hashlib
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LIST = ROOT / "tools" / "allowed_data.txt"
CODE = {".py", ".toml", ".yml", ".md"}
PLAIN = {"LICENSE", ".gitignore", "tools/allowed_data.txt"}
# the title of a published article, in the references of the user guide: the only mention that is allowed
TITLE = "Building a large-scale surface gravity network in Colom" + "bia using highly redundant measurements"
WORDS = re.compile("|".join(("boli" + "via", "colom" + "bia", "ecua" + "dor", "/Users" + "/")), re.IGNORECASE)


def digest(name):
    return hashlib.sha256((ROOT / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def main():
    allowed = dict(reversed(row.split("  ", 1)) for row in LIST.read_text().splitlines()) if LIST.exists() else {}
    if sys.argv[1:2] == ["--allow"]:
        allowed.update({name: digest(name) for name in sys.argv[2:]})
        LIST.write_text("".join(f"{value}  {name}\n" for name, value in sorted(allowed.items())))
        return 0
    names = subprocess.run(["git", "ls-files"], cwd=ROOT, capture_output=True, text=True, check=True).stdout.splitlines()
    problems = []
    for name in names:
        if not (ROOT / name).exists():
            continue
        if Path(name).suffix in CODE or name in PLAIN:
            if WORDS.search((ROOT / name).read_text(encoding="utf-8").replace(TITLE, "")):
                problems.append(f"{name}: names a real network or a folder of a person")
            if (ROOT / name).stat().st_size > 100_000:
                problems.append(f"{name}: too large for source code")
        elif allowed.get(name) != digest(name):
            problems.append(f"{name}: data file that is not in tools/allowed_data.txt")
    print(*problems, sep="\n")
    print("DATA CHECK", "FAIL" if problems else "PASS", len(names), "files")
    return int(bool(problems))


if __name__ == "__main__":
    sys.exit(main())
