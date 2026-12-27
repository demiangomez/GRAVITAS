"""Stop texts that promise what a file will do before the program has read it ("The file will give ...").

Usage: python3 tools/check_window_texts.py [file.py or folder ...]   (default: src)
It reads every text of the code, also mockup scripts. It only knows the wordings in PROMISE.
"""

import ast
import re
import sys
from pathlib import Path

PROMISE = re.compile(r"\b(?:the|this|that|your|a) file (?:will|is going to)\b", re.IGNORECASE)


def promises(path: Path) -> list[str]:
    found = []
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(node, ast.Constant) and isinstance(node.value, str) and PROMISE.search(node.value):
            found.append(f"{path}:{node.lineno}: {node.value}")
    return found


def main(arguments: list[str]) -> int:
    files = []
    for name in arguments or [str(Path(__file__).parents[1] / "src")]:
        path = Path(name)
        files += sorted(path.rglob("*.py")) if path.is_dir() else [path]
    if not files:
        print("ERROR: no Python files to read")
        return 2
    found = [line for path in files for line in promises(path)]
    for line in found:
        print(f"FILE PROMISE {line}")
    print(f"{len(files)} files read, {len(found)} promises about a file that was not read yet")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
