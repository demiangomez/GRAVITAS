"""The PDF of the user guide has each link, picture and text in its place (tools/check_guide_pdf.py)."""

import re
import shutil
import sys
from pathlib import Path

import pymupdf
import pytest

from gravitas_adjust.io import matlab_project

ROOT = Path(__file__).parents[1]
sys.path.insert(0, str(ROOT / "tools"))

import check_guide_pdf  # noqa: E402

GUIDE, PDF = ROOT / "docs" / "USER_GUIDE.md", ROOT / "docs" / "GRAVITAS_user_guide.pdf"


def test_the_pdf_passes():
    assert check_guide_pdf.check_pdf(GUIDE, PDF) == []


def page_with(pdf, text):
    """The page of the section with this title, after the contents."""
    return next(page for number, page in enumerate(pdf) if number > 1 and page.search_for(text))


def links(page):
    return [link for link in page.get_links() if link["kind"] != pymupdf.LINK_URI]


def remove_a_link(pdf):
    page = page_with(pdf, "2. The main window")
    page.delete_link(links(page)[0])


def move_a_link(pdf, page=None):
    page = page or page_with(pdf, "2. The main window")
    link = links(page)[2]
    page.delete_link(link)
    page.insert_link({"kind": pymupdf.LINK_GOTO, "from": link["from"], "page": 14, "to": pymupdf.Point(70, 50)})


def change_an_address(pdf):
    for page in pdf:
        for link in page.get_links():
            if "issues" in link.get("uri", ""):
                page.delete_link(link)
                page.insert_link({"kind": pymupdf.LINK_URI, "from": link["from"], "uri": "https://github.com/demiangomez"})


def exchange_two_pictures(pdf):
    first, second = page_with(pdf, "12. Benchmarks"), page_with(pdf, "13. Compare two solutions")
    a, b = (page.get_images()[0][0] for page in (first, second))
    one, two = (pdf.extract_image(x)["image"] for x in (a, b))
    first.replace_image(a, stream=two)
    second.replace_image(b, stream=one)


def erase(text):
    def change(pdf):
        page = page_with(pdf, text)
        page.add_redact_annot(page.search_for(text)[0])
        page.apply_redactions(images=pymupdf.PDF_REDACT_IMAGE_NONE)
    return change


def other_order_of_authors(pdf):
    area = pdf[0].search_for("Franco S. Sobrero, Demián D. Gómez")[0]
    pdf[0].add_redact_annot(area)
    pdf[0].apply_redactions(images=pymupdf.PDF_REDACT_IMAGE_NONE)
    pdf[0].insert_text(area.bl, "Demian D. Gomez, Franco S. Sobrero", fontsize=8)


BAD = {
    "a link that is lost": (remove_a_link, "LINK missing"),
    "a link to another section": (move_a_link, "LINK that is not in the text"),
    "a row of the contents to another section": (lambda pdf: move_a_link(pdf, pdf[1]), "CONTENTS"),
    "another address": (change_an_address, "LINK to the internet"),
    "two pictures exchanged": (exchange_two_pictures, "PICTURE: page"),
    "a picture without its caption": (erase("Benchmarks window."), "PICTURE user_guide_images/12"),
    "a text that is lost": (erase("ellipsoidal heights are loaded"), "TEXT of section '6."),
    "a section that is lost": (erase("10. Save the solution"), "TEXT heading not found: 10."),
    "other order of the authors": (other_order_of_authors, "AUTHORS"),
    "two sections exchanged": (lambda pdf: pdf.move_page(14, 13), "ORDER"),
}


@pytest.mark.parametrize("name", BAD)
def test_each_error_of_the_pdf_is_found(name, tmp_path):
    change, expected = BAD[name]
    with pymupdf.open(PDF) as pdf:
        change(pdf)
        pdf.save(tmp_path / "bad.pdf")
    problems = check_guide_pdf.check_pdf(GUIDE, tmp_path / "bad.pdf")
    assert any(problem.startswith(expected) for problem in problems), problems


def install_commands(text):
    return set(re.findall(r'(?:pip|uv tool|conda) (?:install|create|activate|upgrade)[^`\n\')]*', text))


def test_the_commands_to_install_are_the_same_in_every_text():
    guide = install_commands(GUIDE.read_text(encoding="utf-8"))
    assert {"pip install gravitas-adjust", 'pip install "gravitas-adjust[matlab]"'} <= guide
    assert install_commands((ROOT / "README.md").read_text(encoding="utf-8")) <= guide
    message = Path(matlab_project.__file__).read_text(encoding="utf-8")
    assert install_commands(message) and install_commands(message) <= guide


@pytest.mark.parametrize("name, old, new", [
    ("CITATION.cff", '"Sobrero"', '"Sobrera"'),
    ("README.md", "Franco S. Sobrero, Demián D. Gómez", "Demián D. Gómez, Franco S. Sobrero"),
    ("pyproject.toml", '{ name = "Kevin Ahlgren" }, ', ""),
])
def test_the_authors_are_the_same_in_every_file(name, old, new, tmp_path):
    for file in ("CITATION.cff", "README.md", "pyproject.toml"):
        shutil.copy(ROOT / file, tmp_path / file)
    cover = check_guide_pdf.authors_of(tmp_path)["README.md"]
    assert check_guide_pdf.check_authors(tmp_path, cover) == []
    text = (tmp_path / name).read_text(encoding="utf-8")
    assert old in text
    (tmp_path / name).write_text(text.replace(old, new), encoding="utf-8")
    assert check_guide_pdf.check_authors(tmp_path, cover)
