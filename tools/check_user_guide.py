"""Stop a user guide that does not agree with the program, with its images or with itself.

Usage: python3 tools/check_user_guide.py [GUIDE.md]      (default: docs/USER_GUIDE.md; rc 0 pass, 1 problems)
       python3 tools/check_user_guide.py --words FILE.md      (only two meanings of "windows"; for README.md and CHANGELOG.md)
What it checks:
  sections    numbers in order; the contents list has every section, with links that work
  images      a picture in each section of a window; every file used; the picture of each number is explained by one step,
              and the step names the button that has the number
  names       every text in bold is a text of the program (a button, a menu, a list ...), or a heading that ends in a point
  messages    every message of Appendix B is written in the program
  clarity     every message of Appendix B says what happened and what to do; what to do names a button, a window, a section or
              a file; no "it", "them", "one" or "ones", because the reader has to guess what they are; nowhere a sentence
              such as "GRAVITAS writes them" or "It replaces all"
  terms       "line" alone only when "gravity line" is in the same sentence or in the one before, because it can also be a line of
              text; words of AMBIGUOUS, which the readers did not understand or found informal
  references  a link says the section where it goes; the files of the example exist
  length      not more than WORDS words, and no paragraph of more than LONGEST words
  PDF         made from this text and these images
It cannot know whether an explanation is true or clear: that needs a person who reads it.
"""

import ast
import hashlib
import json
import re
import sys
from importlib.util import find_spec
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
GUIDE = ROOT / "docs" / "USER_GUIDE.md"
PDF = ROOT / "docs" / "GRAVITAS_user_guide.pdf"
WORDS, LONGEST = 6800, 75
WINDOWS = range(2, 14)  # sections that explain a window
EMPHASIS = {"UTC", "mGal", "ellipsoidal heights (WGS84)"}  # bold for its importance, not a name of the program
NO_NAME = {"Table of readings", "Graph", "Results", "Map", "Summary",  # parts of a window that have no title in it
           "New issue"}  # button of GitHub


HEADER = ["Message", "What happened", "What to do"]
GUESS = re.compile(r"\b(it|them|one|ones)\b(?! (?:AG station|file|person|day|line)\b)", re.I)
LOOSE = re.compile(r"\b(?:GRAVITAS|It|This) (?:\w+ )?(?:writes?|replaces?|stores?|deletes?|overwrites?|changes?) (?:it|them|all|everything)\b", re.I)


def clarity(sections) -> list[str]:
    """Sentences that a person who does not know the program would not understand.

    A useful message tells the problem, its cause and a solution that the user can perform (Microsoft, Error Messages,
    Windows design guidelines), with concrete steps and plain words (Nielsen, 10 usability heuristics, 9 and 10).
    """
    problems = []
    for title, body in sections:
        for found in LOOSE.finditer(body):
            problems.append(f'CLARITY: "{found[0]}" does not say what or why (section {title})')
        if not title.startswith("B."):
            continue
        for row in re.findall(r"(?m)^\|(.+)\|$", body):
            cells = [cell.strip() for cell in row.split(" | ")]
            if set(row) <= set("|- "):
                continue
            if cells[0] == "Message" or len(cells) != 3 or not all(cells):
                if cells != HEADER:
                    problems.append(f"CLARITY: a row needs {', '.join(HEADER)}: {row.strip()[:60]}")
                continue
            for name, cell in zip(HEADER[1:], cells[1:]):
                plain = re.sub(r"\]\([^)]*\)", "]", cell)
                if found := GUESS.search(plain):
                    problems.append(f'CLARITY: "{found[0]}" in {name} of {cells[0]}: write the name of the thing')
                if not re.search(r"[.)]$", plain):
                    problems.append(f"CLARITY: {name} of {cells[0]} is not a complete sentence")
            if not re.search(r"\*\*.+?\*\*|\]\(#|`|\bwindow\b|\bfield notes\b", cells[2]):
                problems.append(f"CLARITY: What to do of {cells[0]} does not name a button, a window, a section or a file")
    return problems


AMBIGUOUS = {  # what the user of the guide marked, and what to write instead
    r"field files?": "say which file: the Excel or tablet file of the gravity line, the coordinate file ...",
    r"what you did": "the steps that you followed",
    r"(?:a|the|another|other|new|old|expected|selected|stored|last|next) ones?(?=[.,;:)]| and\b| in\b| at\b| with\b)": "name the thing",
    r"(?:one|it) of its\b": "name the thing",
    r"the work\b": "say which work",
    r"validat\w+ (?:of )?(?:the|each|all the) AG stations?|AG stations? pass|stations? passe?s?\b":
        "the LOOCV validates the network adjustment; the AG stations are the reference",
    r"(?:not want to|without) install(?:ing)? Python|do not need Python": "GRAVITAS always uses Python: say who installs it",
    r"look around|tells? you|Everything starts": "informal",
}


def two_meanings(text) -> list[str]:
    """A sentence with windows (of the program) and Windows (the system): the reader mixes them."""
    return [
        f'WORDS: "windows" and "Windows" in the same sentence: {" ".join(sentence.split())[:90]}'
        for sentence in re.split(r"(?<=[.:!?])\s+|\n\s*\n", text)
        if re.search(r"\bwindows?\b", sentence) and re.search(r"\bWindows\b", sentence)
    ]


def sentences(text) -> list[str]:
    return re.split(r"(?<=[.:;?!])\s+", text)


def terms(sections) -> list[str]:
    """Words with two meanings. Each paragraph, step and cell is read alone: the reader can start there."""
    problems = []
    for title, body in sections:
        if title in ("Contents", "References"):
            continue
        units = re.split(r"\n\s*\n|\n(?=[> ]*(?:\||- |\d+\. |#))", body)
        for unit in [cell for unit in units for cell in (unit.split(" | ") if "|" in unit else [unit])]:
            # the names of the program, the messages, the files and the links are as they are
            plain = re.sub(r'\*\*.+?\*\*|`[^`]*`|\]\([^)]*\)|"[^"]*"', " _ ", unit).replace("Line statistics", "_")
            before = ""
            for sentence in sentences(plain):
                bare = re.search(r"(?i)(?<!gravity )\blines?\b", sentence)
                if bare and not re.search(r"(?i)gravity lines?\b", before + " " + sentence[: bare.start()]):
                    problems.append(f'TERMS: "line" alone in section {title}: {" ".join(sentence.split())[:90]}')
                before = sentence
            for pattern, use in AMBIGUOUS.items():
                if found := re.search(rf"(?i)\b(?:{pattern})", plain):
                    problems.append(f'TERMS: "{found[0]}" in section {title}: {use}')
    return problems


def package() -> Path:
    source = ROOT / "src" / "gravitas_adjust"
    return source if source.is_dir() else Path(find_spec("gravitas_adjust").origin).parent


def program_texts() -> tuple[set[str], list[str]]:
    """(texts without variable parts, texts with a line break in the place of each variable part)."""
    exact, all_texts = set(), []
    for path in sorted(package().rglob("*.py")):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Constant) and isinstance(node.value, str):
                exact.add(node.value.strip())
                all_texts.append(node.value)
            elif isinstance(node, ast.JoinedStr):
                all_texts += ["".join(written(part, k) for part in node.values) for k in (0, 1)]
    return exact, all_texts


def written(part, choice) -> str:
    """Part of a text; of {'one' if n == 1 else 'more'} it takes one of the two."""
    if isinstance(part, ast.FormattedValue) and isinstance(part.value, ast.IfExp):
        part = (part.value.body, part.value.orelse)[choice]
    return part.value if isinstance(part, ast.Constant) and isinstance(part.value, str) else "\n"


def in_program(name, exact) -> bool:
    return name in exact or any(text.startswith(f"{name} (") for text in exact)


def anchor(heading) -> str:
    """The link that GitHub gives to a heading."""
    return re.sub(r"[^\w\- ]", "", heading.strip().lower()).replace(" ", "-")


def contents_of(text) -> list[tuple[str, str, list[tuple[str, str]]]]:
    """Parts of the contents list: (name, description, [(section, link)])."""
    block = text.split("\n## Contents\n", 1)[1].split("\n## ", 1)[0]
    parts = []
    for line in block.splitlines():
        if found := re.fullmatch(r"\*\*(.+)\*\*: (.+)", line):
            parts.append((found[1], found[2], []))
        elif found := re.fullmatch(r"- \[(.+)\]\(#(.+)\)", line):
            parts[-1][2].append((found[1], found[2]))
    return parts


def fingerprint(guide) -> str:
    """Of the text, the images that it shows and the look of the PDF."""
    text = guide.read_bytes().replace(b"\r\n", b"\n")
    total = hashlib.sha256(text)
    for name in re.findall(r"!\[[^\]]*\]\(([^)]+)\)", text.decode()):
        path = guide.parent / name
        total.update(path.read_bytes() if path.is_file() else b"missing")
    for path in sorted((ROOT / "docs" / "user_guide_pdf").iterdir()):
        total.update(path.read_bytes().replace(b"\r\n", b"\n"))
    return total.hexdigest()


def without_code(text) -> str:
    return re.sub(r"(?ms)^[> ]*```.*?^[> ]*```", "", text)


def sections_of(text) -> list[tuple[str, str]]:
    pieces = re.split(r"(?m)^## (.+)$", without_code(text))
    return list(zip(pieces[1::2], pieces[2::2]))


def steps_after(text) -> list[str]:
    """Items of the first numbered list of the text."""
    steps = []
    for line in text.splitlines():
        if found := re.match(r"(\d+)\. (.*)", line):
            if int(found[1]) != len(steps) + 1:
                break
            steps.append(found[2])
        elif steps and line.strip() and not line.startswith(" "):
            break
    return steps


def check(guide=GUIDE, pdf=PDF) -> list[str]:
    text, problems = guide.read_text(encoding="utf-8"), []
    sections = sections_of(text)
    titles = [title for title, _ in sections if title != "Contents"]
    exact, all_texts = program_texts()

    # sections and contents
    numbers = [title.split(".")[0] for title in titles]
    letters = [chr(ord("A") + k) for k in range(len([n for n in numbers if re.fullmatch("[A-Z]", n)]))]
    if numbers != [str(k) for k in range(1, max(WINDOWS) + 1)] + letters + ["References"]:
        problems.append(f"SECTIONS not in order: {', '.join(numbers)}")
    listed = [item for _, _, items in contents_of(text) for item in items]
    if listed != [(title, anchor(title)) for title in titles]:
        wrong = set(listed) ^ {(title, anchor(title)) for title in titles}
        problems.append(f"CONTENTS different from the sections: {sorted(wrong) or 'the order'}")
    anchors = {anchor(h) for h in re.findall(r"(?m)^#+ (.+)$", without_code(text))}

    # images and their numbers
    folder = guide.parent / f"{guide.stem.lower()}_images"
    marks = json.loads((folder / "marks.json").read_text(encoding="utf-8"))
    cover = re.search(r"\[(Version \d+\.\d+)\]", (ROOT / "docs/user_guide_pdf/template.typ").read_text(encoding="utf-8"))[1]
    if [shown.rsplit(".", 1)[0] for shown in marks.get("version", [])] != [cover]:
        problems.append(f"VERSION in the picture of the main window: {marks.get('version')}; the cover says {cover}")
    used = set()
    for title, body in sections:
        found = list(re.finditer(r"!\[([^\]]*)\]\(([^)]+)\)", body))
        number = title.split(".")[0]
        if number.isdigit() and int(number) in WINDOWS and not found:
            problems.append(f"IMAGE missing in section {title}")
        for image in found:
            name = Path(image[2]).name
            used.add(name)
            if not (guide.parent / image[2]).is_file():
                problems.append(f"IMAGE not found: {image[2]}")
            if not image[1].strip():
                problems.append(f"IMAGE without a caption: {name}")
            controls = marks.get(name, [])
            if not controls:
                continue
            steps = steps_after(body[image.end():])
            if len(steps) != len(controls):
                problems.append(f"NUMBERS of {name}: {len(controls)} in the image, {len(steps)} steps in the text")
                continue
            for k, (step, control) in enumerate(zip(steps, controls), start=1):
                if control and control not in re.findall(r"\*\*(.+?)\*\*", step):
                    problems.append(f'NUMBERS of {name}: number {k} is on "{control}", the step says: {step}')
    for path in sorted(folder.glob("*.png")):
        if path.name not in used:
            problems.append(f"IMAGE not used: {path.name}")

    # names in bold
    for title, body in sections:
        if title == "Contents":
            continue
        for name in re.findall(r"\*\*(.+?)\*\*", body):
            if name in EMPHASIS | NO_NAME or name.endswith(".") and not name.endswith("..."):
                continue
            # a title may go on with an explanation in parentheses: Benchmarks (double click: ...)
            if not in_program(name, exact) and not all(in_program(part, exact) for part in name.split(" > ")):
                problems.append(f'NAME not in the program: "{name}" (section {title})')

    # messages of Appendix B
    messages = [m for title, body in sections if title.startswith("B.") for m in re.findall(r'(?m)^\| "(.+?)" \|', body)]
    if not messages:
        problems.append("MESSAGES: none found in Appendix B")
    for message in messages:
        pieces = [p.strip() for p in message.split("...") if p.strip()]
        if not any(all(p in t for p in pieces) for t in all_texts):
            problems.append(f'MESSAGE not in the program: "{message}"')

    problems += clarity(sections) + terms(sections)

    # references
    for label, target in re.findall(r"\[([^\]]+)\]\(#([^)]+)\)", without_code(text)):
        if target not in anchors:
            problems.append(f"LINK to nowhere: {label} -> #{target}")
        found = re.fullmatch(r"(?:Sections? |Appendix )?(\w+)", label)
        if found and target.split("-")[0] != found[1].lower():
            problems.append(f"LINK to another section: {label} -> #{target}")
    linked = re.sub(r"\[[^\]]*\]\([^)]*\)", "", without_code(text))
    for loose in re.findall(r"\b(?:Sections?|Appendix) [0-9A-Z]\w?\b", linked):
        if loose != "Appendix B":
            problems.append(f"REFERENCE without a link: {loose}")
    for loose in re.findall(r"[A-Z]\w+ (?:et al\.|and [A-Z]\w+),? \(?(?:19|20)\d\d", linked.split("\n## References")[0]):
        problems.append(f"CITATION without a link to the references: {loose}")
    for shown in re.findall(r'see "([^"]+)"(?! in )', linked):
        problems.append(f"REFERENCE without a link: {shown}")
    table = text.split("### Files of the example", 1)[-1].split("\n## ", 1)[0]
    for name in re.findall(r"`gravitas_example/([^`]+)`", text) + re.findall(r"(?m)^\| `([^`]+)`", table):
        if not (package() / "data" / "example" / name).exists():
            problems.append(f"FILE not in the example: {name}")

    # form
    if re.search(r"\]\([^)]*\)\{|<br|<img|<div", text):
        problems.append("FORM: a mark that GitHub or the PDF does not understand ({...} after an image, or HTML)")
    count = len(re.sub(r"\]\([^)]*\)", "", text).split())
    if count > WORDS:
        problems.append(f"LENGTH: {count} words, the limit is {WORDS}")
    for title, body in sections:
        if title == "References":
            continue
        for paragraph in re.split(r"\n\s*\n", body):
            n = len(paragraph.split())
            if n > LONGEST and not re.match(r"\s*(\||>|- |\d+\. )", paragraph):
                problems.append(f"LENGTH: paragraph of {n} words in section {title}: {paragraph.strip()[:50]}...")

    if pdf is not None:
        if not pdf.is_file():
            problems.append(f"PDF not found: {pdf.name}")
        elif fingerprint(guide).encode() not in pdf.read_bytes():
            problems.append("PDF older than the guide: run docs/build_user_guide_pdf.py")
    return problems


def main(arguments) -> int:
    if arguments and arguments[0] == "--words":
        problems = two_meanings(Path(arguments[1]).read_text(encoding="utf-8"))
    else:
        guide = Path(arguments[0]) if arguments else GUIDE
        problems = check(guide) + two_meanings(guide.read_text(encoding="utf-8"))
    print(*problems, sep="\n", end="\n" if problems else "")
    print(f"USER GUIDE {'FAIL' if problems else 'PASS'}: {len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
