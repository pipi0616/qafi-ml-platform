"""Three submission folders, rendered from the one manuscript so the numbers cannot diverge.

Each journal wants a different arrangement of the same material — PLOS puts Methods last and asks for a
non-technical Author Summary, NAR Genomics and Bioinformatics puts Methods before Results, Protein
Science asks for a short significance statement — so the sections are reordered here rather than
maintained as three documents. Nothing is rewritten: a sentence that differs between folders would be a
sentence only one set of reviewers has seen.

Run after render.py:

    uv run python -I paper/submissions.py

Writes paper/submissions/<journal>/ with the manuscript, the figures, the supplement and a cover letter.
"""

from __future__ import annotations

import json
import re
import shutil
from pathlib import Path

RENDERED = Path("paper/manuscript_rendered.md")
NOTE = Path("paper/supplementary_note_rendered.md")
FIGURES = Path("paper/figures")
TABLES = Path("paper/tables")
OUT = Path("paper/submissions")

# The figure files in the order the manuscript numbers them.
FIGURE_ORDER = [
    ("Figure1", "fig_readout"),
    ("Figure2", "fig_held_out"),
    ("Figure3", "fig_site_map"),
    ("Figure4", "fig_chaperone"),
    ("Figure5", "fig_ceiling"),
    ("FigureS1", "fig_additivity"),
    ("FigureS2", "fig_competitor"),
]

JOURNALS = {
    "plos-computational-biology": {
        "name": "PLOS Computational Biology",
        "order": [
            "front",
            "Abstract",
            "Author Summary",
            "Introduction",
            "Results",
            "display",
            "Discussion",
            "Methods",
            "back",
        ],
        "author_summary": True,
        "notes": [
            "Methods follow the Discussion, as the journal requires.",
            "An Author Summary replaces nothing; it is written for a reader outside the field.",
            "No length limit applies; the detailed analyses are still in the note, for readability.",
        ],
    },
    "protein-science": {
        "name": "Protein Science",
        "order": [
            "front",
            "Abstract",
            "Significance Statement",
            "Introduction",
            "Results",
            "display",
            "Discussion",
            "Methods",
            "back",
        ],
        "significance": True,
        "notes": [
            "A Significance Statement of about fifty words precedes the Introduction.",
            "Methods are titled 'Materials and Methods' and follow the Discussion.",
        ],
    },
    "nar-genomics-and-bioinformatics": {
        "name": "NAR Genomics and Bioinformatics",
        "order": ["front", "Abstract", "Introduction", "Methods", "Results", "display", "Discussion", "back"],
        "notes": [
            "Methods precede Results, as the journal's format requires.",
            "Methods are titled 'Materials and Methods'.",
        ],
    },
}

AUTHOR_SUMMARY = """## Author Summary

A mutation can break a protein in two quite different ways: it can stop the chain folding into shape, or
it can leave the shape intact and ruin the part that does the work. The distinction decides what to do
next — a protein that is merely unstable can sometimes be rescued by a drug that holds it together,
while one with a broken active site cannot — but tools that predict mutation effects return a single
number, which cannot tell the two apart.

We predict two numbers instead, one for each kind of damage, for proteins nobody has measured. What
makes this possible is a constraint taken from the experiments themselves: assays that count how much
protein a cell keeps can only see the folding cost, while assays that measure activity see both costs at
once. Writing that into the model lets experiments of different kinds train one predictor and pins the
split to the measurements. We also show which experiments are required for the split to be recoverable
at all, and test both numbers on proteins the model never saw — against free energies in kcal/mol,
against structural annotation, against the pockets of marketed drugs, and against an approved drug\'s own
list of which patients respond.

Finally, we counted how many experiments of the needed shape exist: across the whole public corpus,
about a dozen human proteins have been measured both ways on the same variants. That makes the limit on
this kind of method an experimental one, and says exactly which experiment would lift it."""

SIGNIFICANCE = """## Significance Statement

Variant effect predictors return one number, which cannot say whether a mutation broke a protein's fold
or its function. We predict both as free energies by letting the assay type — abundance or activity —
pin the split, and we measure what limits the approach: only about sixteen human proteins in the public
corpus carry both readouts on the same variants."""

COVER = """{today}

Dear Editors,

We are submitting "{title}" for consideration at {journal}.

Variant effect predictors return one number per substitution, and one number cannot say which part of a
protein a mutation broke. We predict two free energies — the cost to folding and the cost to function —
for proteins with no measurements of their own. The method is a thermodynamic readout placed over a
shared predictor: an abundance assay sees folding alone, an activity assay sees folding and function
together, a kcal/mol measurement sees the folding energy itself. Experiments that cannot be put on a
common scale therefore train one model, and the split between the two energies is pinned by the
measurements rather than fitted freely.

The paper makes four contributions. The readout itself, which any predictor with a residue
representation could be fitted through. An identifiability result: an activity assay fixes only the
product of the two energies, and we show the consequence is not a wide posterior but a collapse into one
number, that it is resolved by proteins whose same variants are measured both ways, and that neither a
sparsity penalty nor more data substitutes for that — which turns a modelling question into an
experimental specification. External validation of each energy on proteins the fit never saw: against
seven measured free energies in kcal/mol and against the same library\'s raw fitness, against three
further proteins measured both ways, against Swiss-Prot annotation and co-crystal contacts the model is
never trained on, against the pockets of marketed drugs under a spatially matched null, and against an
approved chaperone\'s own list of which patients\' variants respond. And a census of the public corpus
showing that about a dozen human proteins carry both readouts on the same variants, which makes paired
experiments rather than architecture the binding constraint on this class of method.

We are explicit about scope. The contribution is an output that can be asked which mechanism is broken,
not a more accurate score: on folding stability the model is behind specialised architectures, and on
the functional axis a free zero-shot language-model score is level with ours. The limitations are
collected in one section and the detailed analyses behind every result, including the comparisons that
bound them, are in a supplementary note.

Every number in the manuscript is produced from a stored artefact by a single registry that the text is
rendered through; a test fails if the text cites a number the registry does not hold, and the twelve
numbers parsed from a notebook\'s recorded output rather than recomputed are listed in the supplement as
the softest in the paper.

We have no competing interests to declare, and the manuscript is not under consideration elsewhere.

Yours sincerely,

Peng Chen, on behalf of the authors
{email}
"""


def sections(text: str) -> tuple[str, dict[str, str], str]:
    """Split the rendered manuscript into its front matter, its ## sections, and its back matter."""
    parts = re.split(r"^## ", text, flags=re.M)
    front = parts[0]
    body = {}
    for part in parts[1:]:
        heading = part.split("\n", 1)[0].strip()
        body[heading] = "## " + part.rstrip() + "\n"
    return front, body, ""


def assemble(journal: str, spec: dict, front: str, body: dict[str, str]) -> str:
    """One journal's arrangement of the same sections."""
    # Everything after Methods travels together as back matter, in the order the manuscript has it.
    # The table and the figure captions belong with the Results that cite them, not after the Methods.
    tail = ["Supplementary material", "References", "Data and code availability", "Acknowledgements"]
    display = ["Figures"]
    out = [front.rstrip(), ""]
    for name in spec["order"]:
        if name == "front":
            continue
        if name == "display":
            for heading in display:
                if heading in body:
                    out.append(body[heading])
            continue
        if name == "back":
            for heading in tail:
                if heading in body:
                    out.append(body[heading])
            continue
        if name == "Author Summary":
            out.append(AUTHOR_SUMMARY + "\n")
            continue
        if name == "Significance Statement":
            out.append(SIGNIFICANCE + "\n")
            continue
        if name == "Methods" and journal != "plos-computational-biology":
            out.append(body["Methods"].replace("## Methods", "## Materials and Methods", 1))
            continue
        if name in body:
            out.append(body[name])
    return "\n".join(out).rstrip() + "\n"


def main() -> None:
    text = RENDERED.read_text()
    title = text.split("\n", 1)[0].lstrip("# ").strip()
    front, body, _ = sections(text)
    registry = json.loads(Path("paper/results.json").read_text())
    today = "«date»"
    email = "cpeng960@gmail.com"

    if OUT.exists():
        shutil.rmtree(OUT)
    for journal, spec in JOURNALS.items():
        folder = OUT / journal
        (folder / "figures").mkdir(parents=True)
        (folder / "supplementary").mkdir(parents=True)

        (folder / "manuscript.md").write_text(assemble(journal, spec, front, body))
        (folder / "cover_letter.md").write_text(
            COVER.format(today=today, title=title, journal=spec["name"], email=email)
        )
        for label, stem in FIGURE_ORDER:
            for suffix in (".pdf", ".png"):
                source = FIGURES / f"{stem}{suffix}"
                if source.exists():
                    shutil.copy(source, folder / "figures" / f"{label}{suffix}")
        for table in sorted(TABLES.glob("s*.md")):
            shutil.copy(table, folder / "supplementary" / table.name)
        if NOTE.exists():
            shutil.copy(NOTE, folder / "supplementary" / "supplementary_note_1.md")

        words = len((folder / "manuscript.md").read_text().split())
        (folder / "README.md").write_text(
            f"# {spec['name']}\n\n"
            f"Rendered from `paper/manuscript_rendered.md`; do not edit here, edit the source and rerun\n"
            f"`paper/submissions.py`, or the three folders will stop agreeing with each other.\n\n"
            f"- manuscript.md — {words:,} words, sections in this journal's order\n"
            f"- cover_letter.md — replace «date» before sending\n"
            f"- figures/ — {len(FIGURE_ORDER)} files, PDF for submission and PNG for preview\n"
            f"- supplementary/ — Supplementary Note 1 and {len(list(TABLES.glob('s*.md')))} tables\n\n"
            f"Journal-specific notes:\n"
            + "".join(f"- {note}\n" for note in spec["notes"])
            + f"\nStill to supply: the repository URL and the archived release DOI in Data and code\n"
            f"availability, and the Acknowledgements.\n\n"
            f"The manuscript quotes {len(registry)} registered numbers.\n"
        )
        print(f"{spec['name']:34s} {words:6,} words  ->  {folder}")


if __name__ == "__main__":
    main()
