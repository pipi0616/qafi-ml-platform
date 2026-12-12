"""Build the submission folders, then the files a submission system actually takes.

``paper/submissions.py`` writes each journal's folder as Markdown, which is the right form to review and
to diff and the wrong form to upload: no journal accepts it. This runs that script and then writes,
beside the sources in every folder:

* ``manuscript.docx`` and ``manuscript.pdf`` -- double-spaced, with continuous line numbers and page
  numbers, which is what the journals ask a manuscript file to carry;
* ``manuscript_with_figures.pdf`` -- the same PDF with the figures appended, for the single-file initial
  submission all three accept;
* ``cover_letter.docx`` and ``cover_letter.pdf``;
* ``highlights.docx`` and ``declaration_of_interest.docx``, for the journal that takes each as a Word
  file of its own;
* in ``supplementary/``, a PDF of the note and of every table, each table on a landscape page.

It also fills in what the tracked Markdown cannot carry. Protein Science's title page wants the page
counts, which do not exist before conversion. And two things are kept out of a public repository on
purpose -- the corresponding author's telephone number and the suggested reviewers' names and addresses
-- so the Markdown holds a marker for each and they are written from ``paper/private.toml``, which is
not committed, into the Word and PDF files only. The co-authors' e-mail addresses, which a submission
system asks for and a title page does not carry, are kept in that file too and reach only the
uncommitted ``reviewers_private.md`` of each folder.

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
import tomllib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

import submissions  # noqa: E402
from md2docx import convert  # noqa: E402

PRIVATE = Path(__file__).parent / "private.toml"

FIGURE = re.compile(r"^(?:Fig|Figure)_?(\d+)\.pdf$")
SUPPLEMENTARY_FIGURE = re.compile(r"^(?:S(\d+)_fig|Figure_?S(\d+))\.pdf$")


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


def private() -> dict[str, str]:
    """What each marker in the tracked Markdown is replaced by in the files that are sent."""
    if not PRIVATE.exists():
        print(f"{PRIVATE} is missing: the telephone number and the reviewers are left as markers")
        return {}
    details = tomllib.loads(PRIVATE.read_text())
    listed = "\n".join(
        f"{i}. {r['name']}, {r['affiliation']} ({r['email']}) — {r['expertise']}"
        for i, r in enumerate(details.get("reviewers", []), 1)
    )
    filled = {}
    if details.get("telephone"):
        filled[submissions.TELEPHONE_MARKER] = f"{details['telephone']} (no fax)"
    if listed:
        filled[submissions.REVIEWERS_MARKER] = listed
    return filled


def reviewers_for_the_form(folder: Path, wanted: int) -> None:
    """A journal that takes reviewers in its submission system still needs them to hand."""
    if not PRIVATE.exists():
        return
    details = tomllib.loads(PRIVATE.read_text())
    reviewers = details.get("reviewers", [])
    chosen = [r for r in reviewers if r.get("plos")][:wanted] if wanted < len(reviewers) else reviewers
    lines = [f"# Suggested reviewers to enter in the submission system ({len(chosen)})", ""]
    lines += [f"- {r['name']}, {r['affiliation']}, {r['email']} — {r['expertise']}" for r in chosen]
    if details.get("conflict_check"):
        lines += ["", details["conflict_check"]]
    if details.get("coauthors"):
        # Every submission system asks for these and no title page here carries them.
        lines += ["", "# Co-authors' e-mail addresses to enter in the submission system", ""]
        lines += [f"- {name}, {address}" for name, address in details["coauthors"].items()]
    (folder / "reviewers_private.md").write_text("\n".join(lines) + "\n")


def document(source: Path, fill: dict[str, str] | None = None, **options) -> Path:
    """Markdown to DOCX and PDF beside it, through a copy whose tables have been given widths.

    ``fill`` replaces markers in that copy only, so what it carries reaches the exported files and
    never the tracked source.
    """
    with tempfile.TemporaryDirectory() as scratch:
        prepared = Path(scratch) / source.name
        text = source.read_text()
        for marker, value in (fill or {}).items():
            text = text.replace(marker, value)
        prepared.write_text(widen_tables(text))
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


def export(folder: Path, reviewers: int) -> None:
    fill = private()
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
    manuscript = document(source, fill)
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
        manuscript = document(source, fill)
        if pages(manuscript) != counted:
            raise SystemExit(f"{folder.name}: writing the page count changed the page count")

    document(folder / "cover_letter.md", fill, line_numbers=False, double_spaced=False)
    if (folder / "highlights.md").exists():
        # asked for as an editable file, so the Word file is the one that is uploaded
        document(folder / "highlights.md", line_numbers=False, double_spaced=False).unlink()
    if (folder / "declaration_of_interest.md").exists():
        # taken as a Word file at the upload step, so again the Word file is the one that is uploaded
        document(folder / "declaration_of_interest.md", line_numbers=False, double_spaced=False).unlink()
    reviewers_for_the_form(folder, reviewers)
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
    for journal, spec in submissions.JOURNALS.items():
        export(submissions.OUT / journal, spec["reviewers"])


if __name__ == "__main__":
    main()
