"""Check the texts of the windows and of the messages.

FILE PROMISE  a text that says what a file will do before the program has read it ("The file will give ...")
LINE          "line" alone: it can be a gravity line or a line of text. Write "gravity line", or "row" for a text
              file. "line" is enough when "gravity line" is in the same sentence or in the previous one.

Usage: python3 tools/check_window_texts.py [file.py or folder ...]   (default: src)
It reads every text of the code, also mockup scripts. NAMES are buttons, menus and columns, which keep their names.
"""

import ast
import re
import sys
from pathlib import Path

PROMISE = re.compile(r"\b(?:the|this|that|your|a) file (?:will|is going to)\b", re.IGNORECASE)
NAMES = re.compile(
    r"Lines -?>|\b(?:Open|New|Save|Plot) line\b|\bLine (?:times|statistics|Statistics\.\.\.)|^Lines?$|^[Ll]ine [Ss]tatus$"
    r"|role=\"line\"|Find benchmark in line\.\.\.|Select line from Map\.\.\."
)
LINE = re.compile(r"(?<!ravity )(?<![-/\w])[Ll]ines?\b(?![-_/.,]\w)")
FULL = re.compile(r"\b[Gg]ravity [Ll]ines?\b")


def bare_lines(text: str) -> list[int]:
    """Positions of "line" alone in a text."""
    if " " not in text.strip():
        return []  # a key of the code or the name of a folder
    text = NAMES.sub(lambda found: "_" * len(found[0]), text)
    positions, start, before = [], 0, ""
    for sentence in re.split(r"(?<=[.:;?!])(?=\s)", text):
        for found in LINE.finditer(sentence):
            if not FULL.search(before + sentence[: found.start()]):
                positions.append(start + found.start())
                break
        start += len(sentence)
        before = sentence
    return positions


def texts(tree: ast.AST) -> list[tuple[ast.expr, str]]:
    """The texts of the code, without the docstrings; the values of an f-string are written as {}."""
    skip = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Expr):
            skip.add(id(node.value))
        elif isinstance(node, ast.JoinedStr):
            skip.update(id(value) for value in node.values)
    found = []
    for node in ast.walk(tree):
        if id(node) in skip:
            continue
        if isinstance(node, ast.JoinedStr):
            found.append((node, "".join(v.value if isinstance(v, ast.Constant) else "{}" for v in node.values)))
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            found.append((node, node.value))
    return found


def problems(path: Path) -> list[str]:
    found = []
    for node, text in texts(ast.parse(path.read_text(encoding="utf-8"))):
        if PROMISE.search(text):
            found.append(f"FILE PROMISE {path}:{node.lineno}: {text}")
        found += [f"LINE {path}:{node.lineno}: {text[max(0, k - 40) : k + 40]}" for k in bare_lines(text)]
    return found


def main(arguments: list[str]) -> int:
    files = []
    for name in arguments or [str(Path(__file__).parents[1] / "src")]:
        path = Path(name)
        files += sorted(path.rglob("*.py")) if path.is_dir() else [path]
    if not files:
        print("ERROR: no Python files to read")
        return 2
    found = [problem for path in files for problem in problems(path)]
    print(*found, sep="\n", end="\n" if found else "")
    print(f"{len(files)} files read, {len(found)} problems in the texts")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
