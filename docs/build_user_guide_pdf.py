"""PDF of the user guide, made from the same Markdown file that GitHub shows.

Usage: python docs/build_user_guide_pdf.py       (needs pandoc, typst, pdftotext, and the fonts
Source Sans 3, from github.com/adobe-fonts/source-sans, and Menlo)
The contents page comes from the section Contents of the guide. The PDF keeps the fingerprint of the text and of the
images, and tools/check_user_guide.py fails when the PDF is older than them.
"""

import re
import subprocess
import sys
import tempfile
from pathlib import Path

DOCS = Path(__file__).resolve().parent
TOP, BOTTOM = 59, 54  # points: margins of template.typ (2.1 and 1.9 cm)
sys.path.insert(0, str(DOCS.parent / "tools"))

from check_guide_pdf import check_pdf  # noqa: E402
from check_user_guide import GUIDE, PDF, contents_of, fingerprint  # noqa: E402


def quoted(text) -> str:
    return '"' + text.replace("\\", "\\\\").replace('"', '\\"') + '"'


def layout_problems(pdf) -> list[str]:
    """Text over the bottom margin (a table that does not fit in its page) pages with only a heading, and "Windows:" without its command."""
    words = subprocess.run(["pdftotext", "-bbox", str(pdf), "-"], capture_output=True, text=True, check=True).stdout
    problems = []
    for number, page in enumerate(words.split("<page ")[1:], start=1):
        height = float(re.search(r'height="([\d.]+)"', page)[1])
        found = [(float(a), float(b), w) for a, b, w in re.findall(r'yMin="([\d.]+)".*?yMax="([\d.]+)">(.*?)</word>', page)]
        body = [(b, w) for a, b, w in found if a > TOP and not (a > height - BOTTOM and w == str(number))]
        below = [w for b, w in body if b > height - BOTTOM + 2]
        if below:
            problems.append(f"page {number}: text over the bottom margin: {' '.join(below[:6])}")
        if body and max(body)[1].endswith(":"):
            problems.append(f"page {number}: ends with a sentence that announces what is in the next page: {max(body)[1]}")
        last = number == words.count("<page ")
        if number == 1:  # the cover
            if [w for _, w in body][:2] != ["User", "guide"]:
                problems.append("page 1: it is not the cover")
        elif len(body) < 10 or (not last and max(b for b, _ in body) < height / 5):
            problems.append(f"page {number}: almost empty: {' '.join(w for _, w in body[:12])}")
    return problems


def main() -> int:
    text = GUIDE.read_text(encoding="utf-8")
    start, end = text.index("\n## Contents\n"), text.index("\n## 1. ")
    title = text.index("\n", text.index("# "))
    intro = text[title:start].strip()
    parts = []
    for name, description, items in contents_of(text):
        rows = "".join(f"({quoted(label)}, {quoted(anchor)})," for label, anchor in items)
        parts.append(f"({quoted(name)}, {quoted(description)}, ({rows})),")
    citation = (DOCS.parent / "CITATION.cff").read_text(encoding="utf-8")
    names = re.findall(r'- family-names: "(.+)"\n\s+given-names: "(.+)"', citation.split("\nreferences:")[0])
    authors = ", ".join(f"{given} {family}" for family, given in names)
    body = subprocess.run(
        ["pandoc", "-f", "gfm+implicit_figures", "-t", "typst", "--wrap=none", "--shift-heading-level-by=-1",
         f"--lua-filter={DOCS / 'user_guide_pdf' / 'filter.lua'}"],
        input=text[end:], cwd=DOCS, capture_output=True, text=True, check=True,
    ).stdout
    with tempfile.TemporaryDirectory(dir=DOCS) as folder:
        source = Path(folder) / "guide.typ"
        source.write_text(
            f"#let fingerprint = {quoted(fingerprint(GUIDE))}\n#let authors = {quoted(authors)}\n#let intro = {quoted(intro)}\n"
            f"#let parts = ({''.join(parts)})\n"
            + (DOCS / "user_guide_pdf" / "template.typ").read_text(encoding="utf-8") + "\n" + body,
            encoding="utf-8",
        )
        subprocess.run(["typst", "compile", "--root", str(DOCS), str(source), str(PDF)], check=True)
    printed = subprocess.run(["pdftotext", "-layout", str(PDF), "-"], capture_output=True, text=True, check=True).stdout
    broken = [line.strip() for block in re.findall(r"(?ms)^[> ]*```\w+\n(.*?)^[> ]*```", text[end:])
              for line in re.sub(r"(?m)^> ?", "", block).splitlines() if line.strip() not in printed]
    if broken:  # somebody will copy it from the PDF
        PDF.unlink()
        print("COMMANDS broken in two lines in the PDF (it was not kept):", *broken, sep="\n  ")
        return 1
    fonts = subprocess.run(["pdffonts", str(PDF)], capture_output=True, text=True, check=True).stdout
    others = {name for name in re.findall(r"(?m)^[A-Z]{6}\+(\S+)", fonts) if not name.startswith(("SourceSans3", "Menlo"))}
    if others or "SourceSans3" not in fonts:  # typst uses another font without stopping when one is missing
        PDF.unlink()
        print(f"FONTS of the PDF (it was not kept): {', '.join(sorted(others)) or 'Source Sans 3 is missing'}")
        return 1
    if wrong := layout_problems(PDF):
        PDF.unlink()
        print("LAYOUT of the PDF (it was not kept):", *wrong, sep="\n  ")
        return 1
    if wrong := check_pdf(GUIDE, PDF):
        PDF.unlink()
        print("PDF different from the text (it was not kept):", *wrong, sep="\n  ")
        return 1
    pages = len(re.findall(rb"/Type\s*/Page\b", PDF.read_bytes()))
    print(f"{PDF.name}: {pages or 'unknown number of'} pages")
    return 0


if __name__ == "__main__":
    sys.exit(main())
