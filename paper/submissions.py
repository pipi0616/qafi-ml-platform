"""Three submission folders, rendered from the one manuscript so the numbers cannot diverge.

Each journal wants a different arrangement of the same material, so the sections are reordered here
rather than maintained as three documents. Nothing is rewritten: a sentence that differs between
folders would be a sentence only one set of reviewers has seen. What does differ between folders is
mechanical -- section names, the order of the back matter, what goes in a separate file, and how the
supporting information is labelled.

Only PLOS Computational Biology's requirements were readable: its submission, figure and
supporting-information pages were fetched and the rules below come from them. Wiley refuses automated
fetches of the Protein Science guidelines, and the format section of NAR Genomics and Bioinformatics'
instructions sits behind a client-side anchor, so for those two only the policies their reachable pages
state are applied. Each folder's README lists what is still unverified for that journal, rather than
leaving a reader to assume all three were checked.

Run after render.py:

    uv run python -I paper/submissions.py

Writes paper/submissions/<journal>/ with the manuscript, the figures, the supplement, the separate
statements each journal wants, and a cover letter.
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

SHORT_TITLE = "Two free energies instead of one score"  # PLOS allows 70 characters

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
            "Abstract",
            "Author Summary",
            "Introduction",
            "Results",
            "display",
            "Discussion",
            "Methods",
            "Acknowledgements",
            "References",
            "Supporting information",
        ],
        "methods_title": "Materials and Methods",
        "plos_labels": True,
        "verified": "the submission-guidelines, figures and supporting-information pages, fetched",
        "notes": [
            "Section order is the journal's: Abstract, Author Summary, Introduction, Results,"
            " Discussion, Materials and Methods, Acknowledgments, References, then the supporting"
            " information captions last.",
            "The abstract is capped at 300 words and the Author Summary at 150-200; both are checked"
            " when this script runs, and it refuses to write a folder that breaks them.",
            "Supporting information is labelled the journal's way -- S1 Text, S1 Table, S1 Fig -- and"
            " the manuscript's cross-references are relabelled to match. The note becomes S1 Text.",
            "Funding, competing interests, author contributions (CRediT) and data availability are"
            " entered in the submission system rather than the manuscript, so each is a separate file"
            " here.",
            "Figure captions are kept in one block rather than after the paragraph that first cites"
            " each figure, which is what the journal asks for in the final file; move them when the"
            " manuscript is converted for the revised submission.",
            "Figures: TIFF or EPS at 300-600 dpi, at most 2250 x 2625 px and 10 MB each, RGB or"
            " greyscale, Arial/Times 8-12 pt, named Fig1.tif. The PDFs here are for the single-file"
            " initial submission, which the journal accepts; figure formatting is waived until"
            " provisional acceptance.",
            "Still to do by hand: double spacing and continuous line numbers in the final DOC or PDF,"
            " four suggested reviewers and suggested editors in the submission system, and a striking"
            " image if one is wanted.",
        ],
        "unverified": [],
    },
    "protein-science": {
        "name": "Protein Science",
        "order": [
            "Abstract",
            "Significance Statement",
            "Introduction",
            "Results",
            "display",
            "Discussion",
            "Methods",
            "Data and code availability",
            "Acknowledgements",
            "References",
            "Supporting information",
        ],
        "methods_title": "Materials and Methods",
        "verified": None,
        "notes": [
            "A Significance Statement precedes the Introduction.",
            "Methods are titled 'Materials and Methods' and follow the Discussion.",
        ],
        "unverified": [
            "every mechanical requirement: Wiley returned HTTP 403 for the author-guidelines page, so"
            " nothing in this folder was read off an official page",
            "the article types, and any length limit for a full research article",
            "the abstract word limit, and whether a Significance Statement is wanted at all and at"
            " what length (the 61-word one here is a guess at the usual fifty to a hundred)",
            "the required section order and section names",
            "reference style: the list here is the manuscript's own numbered style, unchecked",
            "figure formats, dpi, width and colour policy",
            "supplementary naming and format rules",
            "accepted manuscript formats, and whether a single-file PDF submission is allowed",
            "where the data, funding, conflict-of-interest and contribution statements must sit",
            "whether a cover letter is required, the preprint policy, and the APC",
        ],
    },
    "nar-genomics-and-bioinformatics": {
        "name": "NAR Genomics and Bioinformatics",
        "order": [
            "Abstract",
            "Introduction",
            "Methods",
            "Results",
            "display",
            "Discussion",
            "Data and code availability",
            "Acknowledgements",
            "References",
            "Supporting information",
        ],
        "methods_title": "Materials and Methods",
        "verified": "General_Instructions and the journal homepage, fetched: the policies only",
        "notes": [
            "Methods precede Results.",
            "Methods are titled 'Materials and Methods'.",
            "Verified policies that are applied here: the data availability statement sits in the"
            " paper; code goes to Zenodo or FigShare with its DOI in that statement by revision; an"
            " Author Contributions statement is mandatory and is a separate file here; ethics"
            " statements would go in the Methods; conflicts of interest are declared in the"
            " submission system; and the cover letter must disclose any preprint and say how it"
            " differs.",
            "The submission system asks for at least six suggested reviewers.",
        ],
        "unverified": [
            "the format section of the instructions sits behind a client-side anchor"
            " (author-guidelines#section-13) that the fetched text does not contain, and the NAR main"
            " instructions it defers to truncate before that section",
            "any word, page or figure limit for a Standard Paper",
            "the abstract word limit, and whether it is structured",
            "the required section order and section names (Methods before Results is this folder's"
            " assumption, not something read off the page)",
            "reference style and its exact format",
            "figure formats, dpi, width and colour charges",
            "supplementary data naming, and whether one combined PDF is required",
            "the accepted manuscript file formats",
            "the Standard Paper APC",
        ],
    },
}

AUTHOR_SUMMARY = """## Author Summary

A mutation can break a protein in two quite different ways: it can stop the chain folding into shape,
or it can leave the shape intact and ruin the part that does the work. The distinction decides what to
do next, because a protein that is merely unstable can sometimes be rescued by a drug that holds it
together, while one with a broken active site cannot. Tools that predict the effects of mutations
return a single number, which cannot tell the two apart.

We predict two numbers instead, one for each kind of damage, for proteins nobody has measured. What
makes this possible is a constraint taken from the experiments themselves: assays that count how much
protein a cell keeps can only see the folding cost, while assays that measure activity see both costs
at once. Writing that into the model lets experiments of different kinds train one predictor, and we
show which experiments are needed before the two numbers can be told apart at all. Counting across the
whole public corpus, only about sixteen human proteins have been measured both ways on the same
variants, so the limit on this kind of method is an experimental one."""

SIGNIFICANCE = """## Significance Statement

Variant effect predictors return one number, which cannot say whether a mutation broke a protein's fold
or its function. We predict both as free energies, letting the assay type — abundance or activity — pin
the split so that incompatible experiments train one model; we establish which experiments make the
split recoverable; and we validate each energy on proteins the model never saw, including a drug's own
response list."""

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
seven measured free energies in kcal/mol and against the same library's raw fitness, against three
further proteins measured both ways, against Swiss-Prot annotation and co-crystal contacts the model is
never trained on, against the pockets of marketed drugs under a spatially matched null, and against an
approved chaperone's own list of which patients' variants respond. And a census of the public corpus
showing that about sixteen human proteins carry both readouts on the same variants, which makes paired
experiments rather than architecture the binding constraint on this class of method.
{fit}
We are explicit about scope. The contribution is an output that can be asked which mechanism is broken,
not a more accurate score: on folding stability the model is behind specialised architectures, and on
the functional axis a free zero-shot language-model score is level with ours. The limitations are
collected in one section, and the detailed analyses behind every result, including the comparisons that
bound them, are in a supplementary note.

Every number in the manuscript is produced from a stored artefact by a single registry that the text is
rendered through; a test fails if the text cites a number the registry does not hold, and the numbers
parsed from a notebook's recorded output rather than recomputed are listed in the supplement as the
softest in the paper.

The work has not been posted as a preprint, is not under consideration elsewhere, and we have no
competing interests to declare.

Yours sincerely,

Peng Chen, on behalf of the authors
{email}
"""

PLOS_FIT = """
We think the paper suits PLOS Computational Biology because its contribution is a modelling result with
an experimental consequence rather than a leaderboard position, and because the census is a negative
result about the available data that a journal without a length limit can publish in full. What we hope
will interest the field is the specification it produces: the experiment that would most improve
mechanism prediction is a particular and cheap one, and it has been done for about sixteen human
proteins.
"""

STATEMENTS = {
    "data_availability.md": """# Data availability statement

All data used in this work are public and pinned to a release in `config/sources.toml`: the MaveDB bulk
release (Zenodo 20840937), the mega-scale folding stability dataset of Tsuboyama et al. (Zenodo
7992926), the Domainome AbundancePCA experiment as MaveDB distributes it, the PSD95 PDZ3 libraries (GEO
GSE184042), the precomputed values of Galpern et al. (Zenodo 21241135), the UniProt human reference
proteome, AlphaFold DB human structures, and ESM-2 650M at the pinned Hugging Face revision.

The analysis code, the claim registry that every number in the manuscript is rendered from, and the
scripts that produce each artefact are in the repository at *(to fill in: repository URL)*, archived at
*(to fill in: archived release DOI)*.""",
    "financial_disclosure.md": """# Financial disclosure

*(to fill in: funders and grant numbers for each author, or the unfunded wording "The author(s)
received no specific funding for this work.")*

PLOS asks for this in the submission system's Financial Disclosure field; it must not appear in the
manuscript file.""",
    "competing_interests.md": """# Competing interests

The authors have declared that no competing interests exist.""",
    "author_contributions.md": """# Author contributions (CRediT)

*(to fill in and confirm with the co-authors before submission.)*

- Shaopei Ye — Conceptualization, Methodology, Software, Formal analysis, Investigation, Data curation,
  Writing – original draft, Visualization
- Lan Wang — Investigation, Validation, Writing – review & editing
- Peng Chen — Conceptualization, Supervision, Project administration, Writing – review & editing

Shaopei Ye and Lan Wang contributed equally. Peng Chen is the corresponding author.""",
}

SUPPORTING_CAPTIONS = [
    ("S1 Text", "Supplementary Note 1: the detailed version of every analysis in the Results."),
    ("S1 Table", "Every score set the census excluded, with the reason it was excluded."),
    ("S2 Table", "Leave-one-protein-out comparison of every readout configuration tried."),
    ("S3 Table", "KRAS: all seven measured free energies against both predicted energies."),
    ("S4 Table", "The held-out proteins measured both ways, both axes."),
    ("S5 Table", "Both decompositions on every protein and measurement they share."),
    ("S6 Table", "The numbers parsed from a notebook's output rather than re-derived by the tests."),
    ("S7 Table", "KRAS against its own raw fitness, with no inferred energies in the comparison."),
    ("S8 Table", "Each drug pocket against compact patches of the same size in the same protein."),
    ("S9 Table", "Recovering two energies that are known, by how many proteins are measured both ways."),
    ("S10 Table", "The additivity panel against the wild-type stability it assumes."),
    ("S11 Table", "Folding stability in kcal/mol, on the published mega-scale split (inside S1 Text)."),
    ("S1 Fig", "Additivity: the published double-mutant benchmark, and energies against fitness."),
    ("S2 Fig", "Both decompositions on all thirteen measurements they share."),
]


def sections(text: str) -> tuple[str, dict[str, str]]:
    """Split the rendered manuscript into its front matter and its ## sections."""
    parts = re.split(r"^## ", text, flags=re.M)
    body = {}
    for part in parts[1:]:
        heading = part.split("\n", 1)[0].strip()
        body[heading] = "## " + part.rstrip() + "\n"
    return parts[0], body


def plos_labels(text: str) -> str:
    """Relabel supporting information the way PLOS numbers it: S1 Table, S1 Fig, S1 Text.

    The manuscript writes "Table S1" and "Fig. S1" because that is what most journals use. PLOS puts
    the number first and asks that the label in the text match the file name, so the labels and the
    file names move together or neither does.
    """
    text = text.replace("Supplementary Note 1", "S1 Text")
    text = re.sub(r"Tables? S(\d+) and S(\d+)", r"S\1 Table and S\2 Table", text)
    text = re.sub(r"Tables? S(\d+)", r"S\1 Table", text)
    text = re.sub(r"Supplementary Fig(?:ure)?\.? S(\d+)", r"S\1 Fig", text)
    text = re.sub(r"Fig(?:ure)?\.? S(\d+)", r"S\1 Fig", text)
    # In-text citations lose the full stop: PLOS writes "Fig 1", not "Fig. 1".
    text = re.sub(r"Fig\. (\d)", r"Fig \1", text)
    text = re.sub(r"\*\*Figure (\d) ·", r"**Fig \1 ·", text)
    return text


def supporting_section() -> str:
    """The captions PLOS wants at the end of the manuscript file, in its own labelling."""
    lines = ["## Supporting information", ""]
    for name, caption in SUPPORTING_CAPTIONS:
        lines += [f"**{name}.** {caption}", ""]
    return "\n".join(lines)


def assemble(spec: dict, front: str, body: dict[str, str]) -> str:
    """One journal's arrangement of the same sections."""
    out = [front.rstrip(), ""]
    for name in spec["order"]:
        if name == "display":
            if "Figures" in body:
                out.append(body["Figures"])
        elif name == "Supporting information":
            if spec.get("plos_labels"):
                out.append(supporting_section())
            elif "Supplementary material" in body:
                out.append(body["Supplementary material"])
        elif name == "Author Summary":
            out.append(AUTHOR_SUMMARY + "\n")
        elif name == "Significance Statement":
            out.append(SIGNIFICANCE + "\n")
        elif name == "Methods":
            out.append(body["Methods"].replace("## Methods", f"## {spec['methods_title']}", 1))
        elif name == "Acknowledgements" and spec.get("plos_labels"):
            out.append(body["Acknowledgements"].replace("## Acknowledgements", "## Acknowledgments", 1))
        elif name in body:
            out.append(body[name])
    text = "\n".join(out).rstrip() + "\n"
    return plos_labels(text) if spec.get("plos_labels") else text


def words(text: str) -> int:
    return len(text.split())


def check(abstract: str) -> list[str]:
    """The length limits one journal states, enforced rather than left to a later read."""
    failures = []
    if words(abstract) > 300:
        failures.append(f"the abstract is {words(abstract)} words; PLOS caps it at 300")
    summary = words(AUTHOR_SUMMARY.replace("## Author Summary", ""))
    if not 150 <= summary <= 200:
        failures.append(f"the Author Summary is {summary} words; PLOS asks for 150-200")
    if len(SHORT_TITLE) > 70:
        failures.append(f"the short title is {len(SHORT_TITLE)} characters; PLOS allows 70")
    return failures


def main() -> None:
    text = RENDERED.read_text()
    title = text.split("\n", 1)[0].lstrip("# ").strip()
    front, body = sections(text)
    registry = json.loads(Path("paper/results.json").read_text())
    today = "«date»"
    email = "cpeng960@gmail.com"

    abstract = body["Abstract"].replace("## Abstract", "")
    failures = check(abstract)
    if failures:
        raise SystemExit("the manuscript breaks a stated requirement:\n- " + "\n- ".join(failures))
    summary = words(AUTHOR_SUMMARY.replace("## Author Summary", ""))
    print(
        f"title {len(title)}/200 chars, short title {len(SHORT_TITLE)}/70, "
        f"abstract {words(abstract)}/300 words, author summary {summary} words (150-200)\n"
    )

    if OUT.exists():
        shutil.rmtree(OUT)
    tables = sorted(TABLES.glob("s*.md"), key=lambda p: int(re.match(r"s(\d+)", p.name).group(1)))
    for journal, spec in JOURNALS.items():
        folder = OUT / journal
        (folder / "figures").mkdir(parents=True)
        (folder / "supplementary").mkdir(parents=True)

        (folder / "manuscript.md").write_text(assemble(spec, front, body))
        (folder / "cover_letter.md").write_text(
            COVER.format(
                today=today,
                title=title,
                journal=spec["name"],
                email=email,
                fit=PLOS_FIT if spec.get("plos_labels") else "",
            )
        )
        # Only PLOS was verified to want these outside the manuscript. The other two get them as files
        # anyway: a statement already written is easier to move into a form than to invent at the end.
        for name, content in STATEMENTS.items():
            (folder / name).write_text(content + "\n")

        for label, stem in FIGURE_ORDER:
            name = label
            if spec.get("plos_labels"):
                name = f"S{label[7:]}_fig" if label.startswith("FigureS") else f"Fig{label[6:]}"
            for suffix in (".pdf", ".png"):
                source = FIGURES / f"{stem}{suffix}"
                if source.exists():
                    shutil.copy(source, folder / "figures" / f"{name}{suffix}")

        for table in tables:
            number = int(re.match(r"s(\d+)", table.name).group(1))
            name = f"S{number}_table.md" if spec.get("plos_labels") else table.name
            shutil.copy(table, folder / "supplementary" / name)
        if NOTE.exists():
            note = NOTE.read_text()
            if spec.get("plos_labels"):
                (folder / "supplementary" / "S1_text.md").write_text(plos_labels(note))
            else:
                (folder / "supplementary" / "supplementary_note_1.md").write_text(note)

        count = words((folder / "manuscript.md").read_text())
        readme = [
            f"# {spec['name']}",
            "",
            "Rendered from `paper/manuscript_rendered.md`; do not edit here, edit the source and rerun",
            "`paper/submissions.py`, or the three folders will stop agreeing with each other.",
            "",
            f"- manuscript.md — {count:,} words, sections in this journal's order",
            "- cover_letter.md — replace «date» before sending",
            f"- figures/ — {len(FIGURE_ORDER)} files, PDF for submission and PNG for preview",
            f"- supplementary/ — the supplementary note and {len(tables)} tables",
            "- data_availability.md, financial_disclosure.md, competing_interests.md,",
            "  author_contributions.md — the statements that belong outside the manuscript file",
            "",
            f"Checked against: {spec['verified'] or 'nothing — the guidelines could not be read'}.",
            "",
            "Applied:",
        ]
        readme += [f"- {note}" for note in spec["notes"]]
        if spec["unverified"]:
            readme += [
                "",
                "**Not verified — check these on the journal's own page before submitting:**",
            ]
            readme += [f"- {item}" for item in spec["unverified"]]
        readme += [
            "",
            "Still to supply: the repository URL and the archived release DOI in data_availability.md,",
            "the funders in financial_disclosure.md, the Acknowledgements, and the author",
            "contributions.",
            "",
            f"The manuscript quotes {len(registry)} registered numbers.",
            "",
        ]
        (folder / "README.md").write_text("\n".join(readme))
        flag = "" if not spec["unverified"] else f"  ({len(spec['unverified'])} unverified items)"
        print(f"{spec['name']:34s} {count:6,} words  ->  {folder}{flag}")


if __name__ == "__main__":
    main()
