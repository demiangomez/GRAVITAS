"""Check the PDF of the user guide as the reader sees it: links, pictures and texts in their places.

Usage: python3 tools/check_guide_pdf.py [GUIDE.md GUIDE.pdf] [--online]     (needs PyMuPDF and Pillow; rc 0 pass, 1 problems)
docs/build_user_guide_pdf.py runs it on every PDF, and does not keep a PDF with problems.
  LINK      a link inside the guide goes to the heading that it names; no link is lost
  CONTENTS  each row of the contents goes to its section, and its page number is the page of the section
  PICTURE   each picture is the one of the text, in the page of its section, in the same order, with its caption below
  TEXT      every word of each section is in the PDF between its heading and the next one
  ORDER     the sections are in the order of the text
  AUTHORS   the authors, in the same order, in the cover, CITATION.cff, pyproject.toml and README.md
  ONLINE    (only with --online) each address answers; each DOI is registered with the title that the reference has
"""

import io
import json
import re
import sys
import tomllib
import urllib.error
import urllib.request
from collections import Counter
from pathlib import Path

import pymupdf
from PIL import Image, ImageChops, ImageStat

DOCS = Path(__file__).resolve().parent.parent / "docs"
sys.path.insert(0, str(Path(__file__).resolve().parent))

from check_user_guide import anchor, sections_of  # noqa: E402

HEAD, FOOT = 50, 740  # points: the header and the page number are out of these limits


def plain(text) -> str:
    return re.sub(r"\s+", " ", text.replace("\u00a0", " ").replace("\u2026", "...")).strip()


def words(text) -> Counter:
    """Words without the signs that Markdown and the PDF write in a different way."""
    text = text.replace("\u2212", "-").replace("\u2026", "...").replace("\u2019", "'")
    return Counter(re.findall(r"[^\W_]+", text.lower()))


def visible(markdown) -> str:
    """The text that the reader sees, without the marks of Markdown."""
    text = re.sub(r"(?m)^[> ]*\[!(\w+)\]\s*$", r"\1", markdown)
    text = re.sub(r"(?m)^[> ]*```\w*\s*$|^[> ]*\|[-|: ]+\|\s*$", "", text)
    text = text.replace("[!TIP]", "").replace("**Example.**", "")
    text = re.sub(r"(?m)^TIP$", "Example", text)
    text = re.sub(r"!\[([^\]]*)\]\([^)]*\)", r"\1", text)
    text = re.sub(r"\[([^\]]+)\]\([^)]*\)", r"\1", text)
    text = re.sub(r"(?m)^([> ]*)\d+\. ", r"\1", text)  # the numbers of the steps are drawn
    return text


def heading_places(pdf, titles) -> dict[str, tuple[int, float]]:
    """Page and height of each heading, looked for from the largest letters of each page."""
    places = {}
    for number, page in enumerate(pdf):
        for block in page.get_text("dict")["blocks"]:
            for line in block.get("lines", []):
                text = plain("".join(span["text"] for span in line["spans"]))
                size = max(span["size"] for span in line["spans"])
                if size > 12.5 and text in titles and text not in places and number > 1:
                    places[text] = (number, line["bbox"][1])
    return places


def link_text(page, area) -> str:
    """The letters whose centre is in the area of the link."""
    said = ""
    for block in page.get_text("rawdict", clip=area + (-20, -2, 20, 2))["blocks"]:
        for line in block.get("lines", []):
            for letter in (c for span in line["spans"] for c in span["chars"]):
                x0, y0, x1, y1 = letter["bbox"]
                if area.contains(pymupdf.Point((x0 + x1) / 2, (y0 + y1) / 2)):
                    said += letter["c"]
    return plain(said)


def authors_of(root) -> dict[str, list[str]]:
    """The authors that each file of the repository says, in its order."""
    citation = (root / "CITATION.cff").read_text(encoding="utf-8").split("\nreferences:")[0]
    names = re.findall(r'- family-names: "(.+)"\n\s+given-names: "(.+)"', citation)
    package = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))["project"]["authors"]
    readme = (root / "README.md").read_text(encoding="utf-8").split("\n## Authors\n", 1)[1].strip().split(". To cite")[0]
    return {"CITATION.cff": [f"{given} {family}" for family, given in names], "pyproject.toml": [a["name"] for a in package],
            "README.md": re.split(r", | and ", readme)}


def check_authors(root, cover) -> list[str]:
    said = authors_of(root) | {"the cover": cover}
    return [f"AUTHORS of {name}: {', '.join(names)}" for name, names in said.items() if names != said["CITATION.cff"]]


def check_pdf(guide, path) -> list[str]:
    text = Path(guide).read_text(encoding="utf-8")
    sections = [(title, body) for title, body in sections_of(text) if title != "Contents"]
    headings = re.findall(r"(?m)^#{2,3} (.+)$", re.sub(r"(?ms)^```.*?^```", "", text))
    headings = [plain(h) for h in headings if h != "Contents"]
    pdf = pymupdf.open(path)
    problems = []
    printed = next((line.split(", ") for line in pdf[0].get_text().splitlines() if ", " in line), [])
    problems += check_authors(DOCS.parent, printed)
    places = heading_places(pdf, set(headings))
    problems += [f"TEXT heading not found: {h}" for h in headings if h not in places]
    if problems:
        return problems
    if sorted(headings, key=lambda h: places[h]) != headings:
        problems.append("ORDER of the sections different from the text")

    # links: where they go and what they say
    of_anchor = {anchor(h): h for h in headings}
    expected = re.findall(r"(?<!!)\[([^\]]+)\]\(#([^)]+)\)", text.split("\n## 1. ", 1)[1])
    labels = {plain(label) for label, _ in expected}
    found, piece = [], ("", "")  # a link in two lines is two areas: its first piece waits for the other
    for number, page in enumerate(pdf):
        for link in page.get_links():
            if link["kind"] == pymupdf.LINK_URI:
                continue
            height = page.rect.height - link["to"].y  # the point of the PDF counts from the bottom
            near = [h for h, (p, y) in places.items() if p == link["page"] and -8 <= y - height <= 40]
            goes = near[0] if near else f"page {link['page'] + 1}, no heading there"
            said = link_text(page, link["from"])
            if number == 1:
                title = goes.split(". ", 1)[-1]
                if said != title:
                    problems.append(f"CONTENTS: {said!r} goes to {goes!r}")
                printed = [w[4] for w in page.get_text("words") if abs(w[1] - link["from"].y0) < 6 and w[0] > 480]
                if printed != [str(link["page"] + 1)]:
                    problems.append(f"CONTENTS: {said!r} says page {printed}, it is {link['page'] + 1}")
            else:
                said = said.strip(" ().,;:")
                if piece[0] and piece[1] == goes:
                    said = f"{piece[0]} {said}"
                elif piece[0]:
                    found.append(piece)
                piece = (said, goes) if said not in labels else ("", "")
                if not piece[0]:
                    found.append((said, goes))
    found += [piece] if piece[0] else []
    wanted = [(plain(label), of_anchor.get(target, target)) for label, target in expected]
    for link, count in (Counter(wanted) - Counter(found)).items():
        problems.append(f"LINK missing ({count}): {link[0]!r} -> {link[1]!r}")
    for link, count in (Counter(found) - Counter(wanted)).items():
        problems.append(f"LINK that is not in the text ({count}): {link[0]!r} -> {link[1]!r}")
    addresses = Counter(re.findall(r"\]\((https?://[^)]+)\)|<(https?://[^>]+)>", text))
    wanted = Counter({a or b: n for (a, b), n in addresses.items()})
    found = Counter(link["uri"] for page in pdf for link in page.get_links() if link["kind"] == pymupdf.LINK_URI)
    if set(found) != set(wanted) or wanted - found:
        problems.append(f"LINK to the internet missing or changed: {sorted(set(found) ^ set(wanted)) or sorted(wanted - found)}")

    # where each section begins and ends
    starts = [places[plain(title)] for title, _ in sections] + [(len(pdf), 0)]
    pictures = [(plain(title), caption, name) for title, body in sections
                for caption, name in re.findall(r"!\[([^\]]*)\]\(([^)]+)\)", body)]
    shown = []
    for number, page in enumerate(pdf):
        for picture in sorted(page.get_image_info(xrefs=True), key=lambda p: p["bbox"][1]) if number else []:
            shown.append((number, picture))
    if len(shown) != len(pictures):
        problems.append(f"PICTURE: {len(pictures)} in the text, {len(shown)} in the PDF")
    for (title, caption, name), (number, picture) in zip(pictures, shown):
        k = [plain(t) for t, _ in sections].index(title)
        if not starts[k] <= (number, picture["bbox"][1]) < starts[k + 1]:
            problems.append(f"PICTURE {name} is out of its section, in page {number + 1}")
        with Image.open(io.BytesIO(pdf.extract_image(picture["xref"])["image"])) as a, \
                Image.open(Path(guide).parent / name) as b:
            same = a.size == b.size and max(ImageStat.Stat(ImageChops.difference(a.convert("RGB"), b.convert("RGB"))).mean) < 1
        if not same:
            problems.append(f"PICTURE: page {number + 1} does not show {name}")
        x0, _, x1, bottom = picture["bbox"]
        below = pdf[number].get_text("text", clip=pymupdf.Rect(60, bottom, 560, bottom + 30))
        if plain(caption) not in plain(below):
            problems.append(f"PICTURE {name}: its caption is not below it")

    # the words of each section
    for k, (title, body) in enumerate(sections):
        (first, top), (last, end) = starts[k], starts[k + 1]
        printed = ""
        for number in range(first, min(last + 1, len(pdf))):
            low, high = (top if number == first else HEAD), (end - 14 if number == last else FOOT)
            if high > low:
                printed += pdf[number].get_text("text", clip=pymupdf.Rect(0, low - 1, 612, high)) + "\n"
        difference = words(visible(body)) + words(title)
        lost = difference - words(re.sub(r"-\n", "-", printed))
        lost = {w: n for w, n in lost.items() if not (w in words(printed.replace("\n", "")))}
        if lost:
            problems.append(f"TEXT of section {title!r} not in its place: {', '.join(sorted(lost)[:8])}")
    return problems


def answer(address, accept="*/*"):
    request = urllib.request.Request(address, headers={"User-Agent": "Mozilla/5.0", "Accept": accept})
    try:
        with urllib.request.urlopen(request, timeout=30) as reply:
            return reply.status, reply.read(2_000_000).decode("utf-8", "replace")
    except urllib.error.HTTPError as problem:
        return problem.code, ""
    except OSError as problem:
        return str(problem), ""


def check_online(guide) -> list[str]:
    text, problems = Path(guide).read_text(encoding="utf-8"), []
    for address in sorted(set(re.findall(r"https?://[^\s)>\"|]+", text))):
        if "://doi.org/" in address:
            code, reply = answer(address, "application/vnd.citationstyles.csl+json")
            row = next(line for line in text.splitlines() if address in line)
            title = plain(json.loads(reply)["title"]) if code == 200 else ""
            good = bool(title) and title.lower() in row.lower()
        else:
            code, _ = answer(address)
            good = code == 200
        print(f"{'PASS' if good else 'FAIL'} {code} {address}")
        if not good:
            problems.append(f"ONLINE {address}: {code}")
    return problems


def main(arguments) -> int:
    online = "--online" in arguments
    files = [a for a in arguments if a != "--online"] or [DOCS / "USER_GUIDE.md", DOCS / "GRAVITAS_user_guide.pdf"]
    if len(files) != 2:
        print(__doc__)
        return 2
    problems = check_pdf(*files) + (check_online(files[0]) if online else [])
    print(*problems, sep="\n", end="\n" if problems else "")
    print(f"GUIDE PDF {'FAIL' if problems else 'PASS'}: {len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
