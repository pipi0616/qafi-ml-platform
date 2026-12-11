"""Build the submission folders, then the files a submission system actually takes.

``paper/submissions.py`` writes each journal's folder as Markdown, which is the right form to review and
to diff and the wrong form to upload: no journal accepts it. This runs that script and then writes,
beside the sources in every folder:

* ``manuscript.docx`` and ``manuscript.pdf`` -- double-spaced, with continuous line numbers and page
  numbers, which is what the journals ask a manuscript file to carry;
* ``manuscript_with_figures.pdf`` -- the same PDF with the figures appended, for the single-file initial
  submission all three accept;
* ``cover_letter.docx`` and ``cover_letter.pdf``;
* in ``supplementary/``, a PDF of the note and of every table, each table on a landscape page.

It also fills in the one line that cannot exist before conversion: Protein Science's title page carries
the page counts.

The Word and PDF files are build products and are not committed -- a PDF differs byte for byte on every
build -- so this is the command to run on the day of submission, which is also the day the cover letter
should be dated:

    uv run python paper/export.py

pandoc writes the Word files, LibreOffice prints them to PDF and Ghostscript joins the figures on. The
script says which of the three is missing rather than failing halfway through a folder.
"""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

import submissions  # noqa: E402
from md2docx import convert  # noqa: E402

FIGURE = re.compile(r"^(?:Fig|Figure)(\d+)\.pdf$")
SUPPLEMENTARY_FIGURE = re.compile(r"^(?:S(\d+)_fig|FigureS(\d+))\.pdf$")


def need(tool: str) -> str:
    path = shutil.which(tool)
    if path is None:
        raise SystemExit(f"{tool} is not installed, and the export needs it")
    return path


def widen_tables(markdown: str) -> str:
    """Give each pipe-table column a width in proportion to its longest cell.

    pandoc sizes the columns of a wide pipe table from the dashes in its separator row. Those are all
    the same length in the sources, so every column gets the same share of the page and a narrow column
    with a long header is broken inside a word. Rewriting the separator row is the documented way to
    set the widths, and it changes nothing about the table's content.
    """
    lines = markdown.splitlines()
    out, i = [], 0
    while i < len(lines):
        is_header = lines[i].lstrip().startswith("|")
        has_separator = i + 1 < len(lines) and re.match(r"^\s*\|[\s:|-]+\|\s*$", lines[i + 1])
        if not (is_header and has_separator):
            out.append(lines[i])
            i += 1
            continue
        j = i
        while j < len(lines) and lines[j].lstrip().startswith("|"):
            j += 1
        rows = [[cell.strip() for cell in line.strip().strip("|").split("|")] for line in lines[i:j]]
        content = [row for k, row in enumerate(rows) if k != 1]
        columns = max(len(row) for row in rows)
        widths = []
        for c in range(columns):
            cells = [row[c] for row in content if c < len(row)]
            longest = max((len(cell) for cell in cells), default=3)
            # at least as wide as its longest word, so nothing is split inside a word
            word = max((len(w) for cell in cells for w in cell.split()), default=3)
            widths.append(max(3, min(longest, 40), word + 2))
        separator = rows[1] + ["---"] * (columns - len(rows[1]))
        marks = [
            (":" if separator[c].startswith(":") else "-")
            + "-" * widths[c]
            + (":" if separator[c].endswith(":") else "-")
            for c in range(columns)
        ]
        out.append(lines[i])
        out.append("|" + "|".join(marks) + "|")
        out.extend(lines[i + 2 : j])
        i = j
    return "\n".join(out) + "\n"


def to_pdf(docx: Path) -> Path:
    subprocess.run(
        [need("soffice"), "--headless", "--convert-to", "pdf", "--outdir", str(docx.parent), str(docx)],
        check=True,
        capture_output=True,
    )
    pdf = docx.with_suffix(".pdf")
    if not pdf.exists():
        raise SystemExit(f"LibreOffice did not write {pdf}")
    return pdf


def document(source: Path, **options) -> Path:
    """Markdown to DOCX and PDF beside it, through a copy whose tables have been given widths."""
    with tempfile.TemporaryDirectory() as scratch:
        prepared = Path(scratch) / source.name
        prepared.write_text(widen_tables(source.read_text()))
        target = source.with_suffix(".docx")
        convert(prepared, target, **options)
    return to_pdf(target)


def pages(pdf: Path) -> int:
    counted = subprocess.run(
        [
            need("gs"),
            "-q",
            "-dNODISPLAY",
            "-dNOSAFER",
            "-c",
            f"({pdf}) (r) file runpdfbegin pdfpagecount = quit",
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    return int(counted.stdout.strip().splitlines()[-1])


def join(parts: list[Path], target: Path) -> None:
    subprocess.run(
        [
            need("gs"),
            "-q",
            "-dNOPAUSE",
            "-dBATCH",
            "-sDEVICE=pdfwrite",
            f"-sOutputFile={target}",
            *map(str, parts),
        ],
        check=True,
    )


def export(folder: Path) -> None:
    supplementary = []
    for source in sorted((folder / "supplementary").glob("*.md")):
        stem = source.stem.lower()
        is_note = stem.startswith("supplementary_note") or stem.endswith("text")
        supplementary.append(document(source, line_numbers=False, double_spaced=False, landscape=not is_note))
        source.with_suffix(".docx").unlink()  # the PDF is what is uploaded; the Markdown is the source

    figures = sorted(
        (path for path in (folder / "figures").glob("*.pdf") if FIGURE.match(path.name)),
        key=lambda path: int(FIGURE.match(path.name).group(1)),
    )
    extra = sorted(
        (path for path in (folder / "figures").glob("*.pdf") if SUPPLEMENTARY_FIGURE.match(path.name)),
        key=lambda path: int(next(g for g in SUPPLEMENTARY_FIGURE.match(path.name).groups() if g)),
    )

    source = folder / "manuscript.md"
    manuscript = document(source)
    if submissions.PAGE_COUNTS in source.read_text():
        # The counts go on the title page, so the file is converted once to learn them and again to
        # carry them. One line replaces another of about its length, which cannot move a page break,
        # and the second count is checked against the first in case it ever does.
        counted = pages(manuscript)
        extra_pages = sum(pages(pdf) for pdf in supplementary) + len(extra)
        line = (
            f"Manuscript pages: {counted}, followed by {len(figures)} figures. Supplementary pages:"
            f" {extra_pages}, of which {len(extra)} are figures."
        )
        source.write_text(source.read_text().replace(submissions.PAGE_COUNTS, line))
        manuscript = document(source)
        if pages(manuscript) != counted:
            raise SystemExit(f"{folder.name}: writing the page count changed the page count")

    document(folder / "cover_letter.md", line_numbers=False, double_spaced=False)
    join([manuscript, *figures, *extra], folder / "manuscript_with_figures.pdf")
    print(
        f"{folder.name:34s} manuscript {pages(manuscript)} pages,"
        f" {pages(folder / 'manuscript_with_figures.pdf')} with its {len(figures) + len(extra)} figures;"
        f" {len(supplementary)} supplementary PDFs"
    )


def main() -> None:
    for tool in ("pandoc", "soffice", "gs"):
        need(tool)
    submissions.main()
    print()
    for journal in submissions.JOURNALS:
        export(submissions.OUT / journal)


if __name__ == "__main__":
    main()
