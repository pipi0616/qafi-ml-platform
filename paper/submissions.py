"""Three submission folders, rendered from the one manuscript so the numbers cannot diverge.

Each journal wants a different arrangement of the same material, so the sections are reordered here
rather than maintained as three documents. Nothing is argued differently in one folder than another: a
sentence that differed between folders would be a sentence only one set of reviewers has seen. What
does differ is mechanical -- which abstract, what the sections are called and in what order, which
statements sit in the manuscript rather than in the submission system, and how the supporting
information is labelled and numbered.

All three journals' author guidelines were read in full before this file was written, and every rule
below is one of theirs rather than a convention. They disagree more than they agree. The abstract is
capped at 300 words, 250 words and 200 words respectively, so three abstracts are rendered from the
registry rather than one being trimmed by hand. Materials and Methods follows the Discussion for two of
them and precedes the Results for the third. PLOS wants the funding, competing-interest, contribution
and data statements in its submission system and not in the manuscript; NAR Genomics and Bioinformatics
wants all of them in the manuscript, in a fixed order after the Discussion; Protein Science wants the
conflict-of-interest statement at the end of the manuscript file. Two of the three require a statement
about the use of AI tools, which PLOS's pages do not mention.

Run after render.py:

    uv run python -I paper/submissions.py

Writes paper/submissions/<journal>/ with the manuscript, the figures, the supplement, whatever
statements that journal keeps outside the manuscript, and a cover letter.
"""

from __future__ import annotations

import datetime
import json
import re
import shutil
import sys
from pathlib import Path

# Isolated mode leaves the script's own folder off the path, and these two modules live there.
sys.path.insert(0, str(Path(__file__).parent))

import references  # noqa: E402
import render  # noqa: E402

RENDERED = Path("paper/manuscript_rendered.md")
NOTE = Path("paper/supplementary_note.md")
FIGURES = Path("paper/figures")
TABLES = Path("paper/tables")
OUT = Path("paper/submissions")

# Protein Science allows a running title of 50 characters, which is the tightest of the three; PLOS
# allows 70 and NAR Genomics and Bioinformatics states none.
SHORT_TITLE = "Two free energies instead of one score"

# Protein Science asks for four to ten keywords, NAR Genomics and Bioinformatics none, PLOS none.
KEYWORDS = [
    "variant effect prediction",
    "protein stability",
    "free energy decomposition",
    "deep mutational scanning",
    "identifiability",
    "protein function",
]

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
        "abstract": None,  # the manuscript's own, which its 300-word cap allows
        "abstract_cap": 300,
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
        "separate_statements": [
            "data_availability.md",
            "financial_disclosure.md",
            "competing_interests.md",
            "author_contributions.md",
        ],
        "reviewers": 4,
        "supply": [],
        "verified": "the submission guidelines, the figure guidelines and the supporting-information"
        " guidelines, read in full",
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
            "No length limit applies. The manuscript is the same condensed text every folder carries --"
            " under five thousand words of running text, so that one file fits every journal in the"
            " set -- with the Methods and the Limitations in full in S1 Text.",
            "AI use is disclosed in the Acknowledgments: the Ethical Publishing Practice policy"
            " (journals.plos.org/ploscompbiol/s/ethical-publishing-practice) does not forbid AI tools"
            " but requires any use that generates or revises content to be disclosed in the article"
            " body, in the Methods, the Acknowledgements or a figure legend. ai_disclosure.md is the"
            " same text, for the submission form if it asks.",
            "Double spacing, continuous line numbers and page numbers are applied to the Word and PDF"
            " files by paper/export.py. Still to do by hand: four suggested reviewers and suggested"
            " editors in the submission system, and a striking image if one is wanted.",
            "The Methods are summarised in the article and given in full in S1 Text. The submission"
            " guidelines, read again for this point on 12 December 2026, ask that the Materials and"
            " Methods 'provide enough detail to reproduce the findings' and say that 'Details of"
            " algorithms and protocol documents for clinical trials, observational studies, and other"
            " non-laboratory investigations may be uploaded as supporting information'.",
        ],
        "unverified": [],
    },
    "protein-science": {
        "name": "Protein Science",
        "abstract": Path("paper/abstract_250_rendered.md"),
        "abstract_cap": 250,
        "short_title_cap": 50,
        "order": [
            "Title page",
            "Abstract",
            "Significance Statement",
            "Keywords",
            "Introduction",
            "Results",
            "display",
            "Discussion",
            "Methods",
            "Supplementary Material",
            "Acknowledgements",
            "References",
            "AI disclosure",
            "Conflict of interest",
        ],
        "methods_title": "Materials and Methods",
        "tables": "roman",
        "text_budget": 5000,
        "separate_statements": ["data_availability.md", "author_contributions.md"],
        "reviewers": 6,
        "supply": [
            "the title page and the checklist ask for a telephone and a fax number for the"
            " corresponding author: the telephone number is added at export from paper/private.toml,"
            " and there is no fax number to give",
        ],
        "verified": "the detailed instructions for authors, read in full",
        "notes": [
            "Article type: Methods and Applications, whose format is the same as a Full-Length"
            " Article -- 'new methods and approaches that are expected to have broad applicability',"
            " illustrated by specific examples, with the software available from a stated website.",
            "The abstract is capped at 250 words, not the 300 PLOS allows, so this folder uses a"
            " separately rendered 250-word abstract. Both are filled from the same registry.",
            "A 50-to-75-word statement of the work's importance, written for a broader audience,"
            " follows the abstract; the one here is checked against that range.",
            "Four to ten keywords are required and follow the significance statement.",
            "Running title of 50 characters or less, which is tighter than PLOS's 70.",
            "Section order is the journal's: Abstract and keywords, Introduction, Results,"
            " Discussion, Materials and Methods (which the guidelines state explicitly follows the"
            " Discussion), Supplementary Material, Acknowledgments, References, Tables, Figure"
            " legends, Figures.",
            "Tables are numbered with Roman numerals and grouped after the References; the"
            " manuscript's table cross-references are renumbered to match.",
            "A Supplementary Material section follows Materials and Methods and names the files, and"
            " the same description is repeated on the title page, which is what the checklist asks"
            " for.",
            "The conflict-of-interest statement goes at the end of the manuscript file, not in the"
            " submission system.",
            "An AI disclosure statement is required in the manuscript: what was used, which parts it"
            " affected, and how its output was verified.",
            "The title page carries the running title and the counts of manuscript pages,"
            " supplementary pages, tables and figures, which are filled in once the file is"
            " converted.",
            "A cover letter is mandatory and must carry a significance synopsis, at least six"
            " suggested reviewers with e-mail addresses, and a note of each one's expertise; a"
            " submission without it is returned.",
            "Citations in the body are preferred as author-year. The manuscript cites by number and"
            " carries a numbered list in order of citation, which Free Format Submission explicitly"
            " allows at initial submission: 'manuscripts using other formats may be submitted'.",
            "A PDF of text and figures is accepted for initial submission; Word or LaTeX plus TIFF or"
            " EPS is required only on acceptance.",
            "Data sharing is mandated and a data availability statement is selected in the submission"
            " system, so it is a separate file here.",
            "CRediT contributions are mandatory and cannot be changed after acceptance.",
        ],
        "unverified": [
            "whether the journal's 'about 5,000 words of text' counts figure legends: the running"
            " text is under it without them and over it with them (both counts are in the length line above)",
            "whether a summarised Methods, with the full protocol in the supplementary note, is"
            " acceptable here: the article was condensed to fit every journal's length rule after the"
            " guidelines were read, and the publisher's site refused automated access when the page"
            " was asked for again on 12 December 2026",
        ],
    },
    "nar-genomics-and-bioinformatics": {
        "name": "NAR Genomics and Bioinformatics",
        "citations": "parentheses",
        "abstract": Path("paper/abstract_200_rendered.md"),
        "abstract_cap": 200,
        "order": [
            "Abstract",
            "Introduction",
            "Methods",
            "Results",
            "display",
            "Discussion",
            "Data availability",
            "Supplementary data",
            "Acknowledgements",
            "Author contributions",
            "Funding",
            "Conflict of interest",
            "References",
        ],
        "methods_title": "Materials and methods",
        "reviewers": 6,
        "separate_statements": [],
        "supply": [],
        "verified": "the author guidelines and the scope and criteria page, read in full",
        "notes": [
            "Article type: a Methods paper, which the scope page asks to 'detail computational"
            " methodological developments of the highest originality and usefulness' and to deliver"
            " results whose biological merit can be quantified or compared with alternatives.",
            "The abstract must be a single paragraph of at most 200 words with no subheadings, no"
            " citations, no abbreviations, no URLs and no references to figures, so this folder uses a"
            " separately rendered 200-word abstract filled from the same registry.",
            "Materials and methods precedes the Results, which is the opposite of the other two"
            " journals and is stated in the journal's article structure.",
            "The back matter is in the journal's fixed order: Data availability, the supplementary"
            " data statement, Acknowledgements, Author contributions, Funding, Conflict of interest,"
            " then References. All of them sit in the manuscript rather than in the submission"
            " system.",
            "The supplementary statement is the journal's required sentence verbatim:"
            " 'Supplementary Data are available at NAR Genomics and Bioinformatics Online'.",
            "The corresponding author is marked with an asterisk. No equal contribution is claimed, so"
            " there is no dagger footnote. The guidelines' rule on equal contribution ends 'The relative"
            " contributions of ALL authors must appear under Acknowledgements'; the Acknowledgements"
            " here point to the mandatory Author contributions statement, which gives every author's"
            " CRediT roles.",
            "Use of AI tools must be disclosed both in the cover letter and in the Methods or"
            " Acknowledgements; it is in the Acknowledgements here and in the cover letter.",
            "Tables and figures are embedded in the text to facilitate reviewing, numbered"
            " consecutively in Arabic numerals with captions; high-resolution images are required by"
            " revision at the latest.",
            "References follow NAR's numbered style, cited in the text as (1). Preprints with a DOI may"
            " appear in the main list"
            " and are tagged at copy-editing; URLs are embedded in the main text rather than cited.",
            "A PDF is the only file required at submission; LaTeX sources are requested at revision."
            " The OUP 'Modern Large' LaTeX template is the recommended one.",
            "Novel bioinformatics components must be open source and functional at submission, and"
            " the data behind the results must be accessible at submission -- a condition of review,"
            " not of acceptance.",
            "At least six suggested reviewers at submission, and an ORCID iD for the submitting author.",
            "No word, figure or reference limit applies to a Methods paper; the 3,000-word limit"
            " belongs to Application Notes.",
            "Fully open access: an article processing charge is payable on acceptance, with waivers"
            " and Read-and-Publish agreements listed on the journal's charges page.",
        ],
        "unverified": [
            "whether a summarised Methods, with the full protocol in the supplementary note, is"
            " acceptable here: the article was condensed to fit every journal's length rule after the"
            " guidelines were read, and that part of them could not be reached again on 12 December"
            " 2026",
        ],
    },
    "journal-of-molecular-biology": {
        "name": "Journal of Molecular Biology",
        "abstract": Path("paper/abstract_250_rendered.md"),
        "abstract_cap": 250,
        "affiliation_marks": "letters",
        "reference_style": "elsevier",
        "figure_names": "underscore",
        "graphical_abstract": True,
        "highlights": True,
        "declaration_file": True,
        "plain_acknowledgements": True,
        "keyword_range": (1, 7),
        "order": [
            "Abstract",
            "Keywords",
            "Introduction",
            "Results",
            "Discussion",
            "Methods",
            "CRediT",
            "Competing interest",
            "Elsevier funding",
            "Data availability",
            "Appendix",
            "Elsevier AI",
            "Acknowledgements",
            "References",
            "Captions",
        ],
        "methods_title": "Materials and Methods",
        "separate_statements": [],
        "reviewers": 6,
        "reviewers_in_letter": False,
        "supply": [
            "the journal generally does not consider changes to the author list or its order after"
            " submission, so the order in this file is the one to be sure of",
        ],
        "verified": "the guide for authors, read in full from the copy the authors saved from the"
        " journal's site on 11 December 2026",
        "notes": [
            "Article type: Full Length Article. It is 'not limited in length', with a recommendation of"
            " no more than 15 printed pages, 10 figures and 4 tables; this manuscript has five figures and"
            " no table in the main text.",
            "A full-length article that discusses a computational method has to follow the journal's"
            " Computational Resources guidelines. Those ask for a web server or, where only code is"
            " offered, a detailed explanation of why not and of why the code will be used, and for a"
            " readme with sample input and output files. The explanation is in the cover letter, and the"
            " repository carries the weights and a worked example (examples/).",
            "The cover letter must state how data leakage was prevented, against a default of no"
            " homologue across the training and test sets, or less than 20% identity. The split here is"
            " at 30%, so the letter reports what was measured instead: no held-out protein scored"
            " against a measurement has a detectable sequence homologue among the fitted sequences,"
            " and the proteome-wide test is unchanged without the proteins that do.",
            "Title page: affiliations are marked with lowercase superscript letters and carry full"
            " postal addresses; the corresponding author's e-mail address is on it.",
            "Abstract of at most 250 words, so this folder uses the 250-word abstract.",
            "One to seven keywords, none built with 'and' or 'of'.",
            "Highlights are required as a separate editable file with 'highlights' in its name: three to"
            " five points of at most 85 characters each, which is checked when the folder is built.",
            "A graphical abstract is required as a separate file, landscape and at least 1328 pixels"
            " wide. It is drawn from the same artefact as Table S13 by"
            " paper/figures/fig_graphical_abstract.py, not by an image model, which Elsevier's policy"
            " would require a disclosure for.",
            "References are numbered in square brackets in order of citation, in Elsevier's style with"
            " every author named and journal names abbreviated.",
            "The declaration of generative AI use is a section of its own before the reference list,"
            " under the title the journal prescribes and opening with the sentence it prescribes.",
            "The funding sentence is the journal's own wording for unfunded work.",
            "CRediT roles are required and are a section of the manuscript; the Acknowledgements sit"
            " directly before the reference list.",
            "The declaration of competing interests is uploaded as a Word file of its own at the"
            " attach-files step, as well as standing in the manuscript: declaration_of_interest.docx"
            " carries the same sentence, Elsevier's wording for authors with nothing to declare.",
            "The manuscript must be uploaded as an editable Word file; a PDF is not accepted as the"
            " source. Figures are separate files named Figure_1 and so on, with their captions in the"
            " manuscript.",
            "Every supplementary file is cited in the text and captioned in the appendix section.",
        ],
        "unverified": [
            "whether the editorial office takes a declaration file that Elsevier's declarations tool"
            " did not write. The guide says the tool 'should always be completed'; it runs only in a"
            " browser, so declaration_of_interest.docx was written directly in the same wording. If the"
            " office asks, the tool's own download replaces it: declarations.elsevier.com, the option"
            " 'I have nothing to declare'",
            "whether a summarised Methods, with the full protocol in the supplementary note, is"
            " acceptable for a full-length article: the guide does not say, though for its shorter"
            " article types it requires the details of a method as Supplemental Material",
            "the guide does not say whether suggested reviewers are asked for; six are in"
            " reviewers_private.md in case the submission system does",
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
the functional axis a free zero-shot language-model score is level with ours or ahead of it. The
limitations are
collected in one section, and the detailed analyses behind every result, including the comparisons that
bound them, are in a supplementary note.

Every number in the manuscript is produced from a stored artefact by a single registry that the text is
rendered through; a test fails if the text cites a number the registry does not hold, and the numbers
parsed from a notebook's recorded output rather than recomputed are listed in the supplement as the
softest in the paper.

The work has not been posted on a preprint server and is not under consideration elsewhere. The
manuscript is rendered from a template that is part of the public code repository and of its archive,
so its text can be read there. We have no competing interests to declare.{ai}
{reviewers}
Yours sincerely,

Shaopei Ye, on behalf of the authors
{email}
"""

AI_IN_LETTER = """

A large language model assistant (Anthropic Claude) was used to draft and revise the text and to write
and review analysis code. It was not used to generate data or results: every number in the manuscript
is computed by the accompanying code from a stored artefact and inserted by a registry that a test
checks, so no reported value originates from a language model. The manuscript carries the same
disclosure."""

# PLOS asks in its cover letter why the paper suits the journal; Protein Science asks for a significance
# synopsis, which the letter's second paragraph already is; NAR Genomics and Bioinformatics asks for the
# preprint position, which the letter states. One paragraph per journal, in that journal's terms.
JOURNAL_FIT = {
    "plos-computational-biology": """
We think the paper suits PLOS Computational Biology because its contribution is a modelling result with
an experimental consequence rather than a leaderboard position, and because it reports a negative
result about the available data beside the positive ones. What we hope
will interest the field is the specification it produces: the experiment that would most improve
mechanism prediction is a particular and cheap one, and it has been done for about sixteen human
proteins.
""",
    "protein-science": """
We are submitting this as a Methods and Applications article: the contribution is an approach that any
predictor with a residue representation could be fitted through, illustrated on specific proteins, with
the software open and available from the repository named in the data availability statement. The
running text is within the journal's guidance of about five thousand words; the Methods and the
Limitations are summarised in the article and given in full in the supplementary note.
""",
    "nar-genomics-and-bioinformatics": """
We are submitting this as a Methods paper. The method is a computational development whose output is
quantified against measurements of both kinds and compared with the alternatives on the same rows, and
it runs at proteome scale: both energies for every possible substitution of every protein in the human
reference proteome. All novel components are open source and functional now, and the data behind every
result is public and pinned to a release.
""",
    "journal-of-molecular-biology": """
We are submitting this as a Full Length Article. Its subject is where a mutation's cost falls, on the
fold or on the function of the folded protein, and it reports a method together with what the method
finds: which positions of a protein pay for function, measured across the human proteome, and how much
of the public mutational-scanning corpus can support such a separation at all.

The journal's guidelines for computational studies ask for two statements, which follow.

Data leakage. The model predicts the effects of variants, and no protein spans the training and test
data: proteins are held out whole, together with their relatives under a rule fixed before fitting (a
local alignment at E < 1e-5 with at least 30% identity over at least half of the shorter sequence), and
the test set was opened once. That rule is looser than the 20% identity the guidelines take as their
default, so we measured the distance rather than argue from the rule. The published model is fitted on
{{leakage_fitted_paired:w}} proteins measured both ways and {{leakage_fitted_domains}} small domains of
measured stability. Each of the {{leakage_heldout_proteins:w}} held-out proteins on which a prediction
is scored against a measurement was searched against all {{leakage_fitted_sequences}} of those
sequences with MMseqs2 at its most sensitive setting. Of these, {{leakage_confident_hits:w}} has an
alignment at E < 1e-3, and the most significant alignment found anywhere has an E-value of
{{leakage_lowest_evalue:.1f}}. The tests against structural annotation are of a different kind, since
the model is never trained on annotation, but they are run on proteins that include relatives of the
fitted ones; repeated without the {{proteome_related}} proteins that have a detectable homologue among
the fitted sequences, the proteome-wide enrichment is {{proteome_unrelated_functional:.2f}}-fold,
against {{proteome_functional:.2f}}-fold with them. Three things fall short of the default and are
stated in the manuscript. Structural superfamilies were not compared, so a shared fold without sequence
similarity would not have been seen. The folding-stability benchmark keeps the split published with
ThermoMPNN, which clusters domains at 25% identity, so that its numbers sit beside the published ones.
And the residue representation comes from a protein language model pretrained on sequences that include
the test proteins, as it does for every predictor built on one.

Availability. The resource is released as code, trained weights and data rather than as a web server.
The reason is cost and not difficulty: the model needs a 2.6 GB language model in memory to answer a
query, the work is unfunded, and a server we could not keep running would serve readers worse than
none. We expect the code to be used because little stands between a reader and a result. The
repository carries the weights and a worked example with sample input and expected output, which scores
every substitution of a protein in seconds with nothing to download, and the same script takes another
protein from its sequence and its AlphaFold model. The code is under the MIT licence, free for any use,
and is archived with every table the manuscript's numbers are computed from.
""",
}


def reviewer_block(spec: dict) -> str:
    """Where the suggested reviewers go in a cover letter, without the reviewers.

    Protein Science returns any submission whose cover letter does not carry at least six suggested
    reviewers with e-mail addresses and a note of their expertise, and NAR Genomics and Bioinformatics
    asks for six at submission. Their names and addresses are not written here: this repository is
    public, and a list of people's e-mail addresses beside a note that we would like them to judge our
    work is not something to publish. The letter in the repository carries a marker, and
    ``paper/export.py`` replaces it from ``paper/private.toml`` when it writes the file that is sent.
    """
    if not spec.get("reviewers_in_letter", spec["reviewers"] >= 6):
        return ""
    return "\n".join(
        [
            "",
            f"We suggest the following {spec['reviewers']} reviewers. None has been a co-author or"
            " collaborator of ours in the past five years.",
            "",
            REVIEWERS_MARKER,
            "",
        ]
    )


# The statements themselves, written once. Which of them sits in the manuscript and which goes into the
# submission system is the journal's decision, not the statement's, so each one is available both as a
# manuscript section and as a standalone file.
def data_availability(body: dict[str, str], in_manuscript: bool = False) -> str:
    """The manuscript's own data and code section, which is the statement all three journals want.

    It is taken from the manuscript rather than written again here: it names the inputs, the pinned
    versions, the intermediate artefacts a reader needs to check a figure without a GPU, and the
    rendering step that checks the numbers. A shorter statement written for the submission form would
    have been a second, worse version of the same text.
    """
    text = body["Data and code availability"]
    if not in_manuscript:
        # Outside a manuscript there is no reference list for a citation to point into.
        text = re.sub(r"\s*\[@[^\]]+\]", "", text)
    return text.split("\n", 1)[1].strip() + "\n\nAll novel components are open source."


FUNDING = """The authors received no specific funding for this work."""

COMPETING = "The authors declare no competing interests."

# CRediT roles, in the author order of the manuscript. The roles record what each author did, so they
# do not move when the order does.
ROLES = [
    ("Peng Chen", "Conceptualization, Supervision, Project administration, Writing – review & editing"),
    ("Lan Wang", "Investigation, Validation, Writing – review & editing"),
    (
        "Shaopei Ye",
        "Conceptualization, Methodology, Software, Formal analysis, Investigation, Data curation,"
        " Writing – original draft, Visualization",
    ),
]

# As a statement inside a manuscript, for the journal that wants it there.
CONTRIBUTIONS = (
    "; ".join(f"{name}: {roles}" for name, roles in ROLES) + ". Shaopei Ye is the corresponding author."
)

# The Journal of Molecular Biology prescribes the wording of three statements and the form of a fourth.
ELSEVIER_FUNDING = (
    "This research did not receive any specific grant from funding agencies in the public, commercial,"
    " or not-for-profit sectors."
)
ELSEVIER_COMPETING = (
    "The authors declare that they have no known competing financial interests or personal"
    " relationships that could have appeared to influence the work reported in this paper."
)
ELSEVIER_AI = (
    "During the preparation of this work the authors used Claude (Anthropic) to draft and revise the"
    " text, to write and review the analysis and plotting code, and to check the manuscript against its"
    " registry of results. After using this tool, the authors reviewed and edited the content as needed"
    " and take full responsibility for the content of the published article. The tool was not used to"
    " generate data or results. Every number in the manuscript and in the supplementary note is computed"
    " by the accompanying code from a stored artefact and inserted into the text from a registry, and a"
    " test fails if the text states a result the registry does not hold, so no reported value originates"
    " from a language model. Every figure, the graphical abstract included, is drawn from the underlying"
    " data by that code; no image was generated by an AI model."
)
CREDIT_ELSEVIER = " ".join(f"**{name}:** {roles}." for name, roles in ROLES)

# Elsevier also takes the declaration of competing interests as a Word file of its own, uploaded with
# the submission. It carries the sentence the manuscript's section does and nothing else.
DECLARATION_FILE = "# Declaration of interests\n\n" + ELSEVIER_COMPETING + "\n"


def highlights(registry: dict) -> list[str]:
    """Three to five points of at most 85 characters, with their numbers from the registry."""
    value = lambda key: registry[key]["value"]  # noqa: E731
    return [
        "A thermodynamic readout lets assays of different kinds train one model",
        "Proteins measured both ways make fold and function energies identifiable",
        "On held-out KRAS each predicted energy tracks its own measured free energy",
        f"Functional-energy sites are enriched {value('proteome_functional'):.1f}-fold across"
        f" {int(value('proteome_proteins')):,} unseen proteins",
        f"Only {int(value('paired_proteins_either_side'))} human proteins have the paired data the"
        " method needs",
    ]


# As a file for the journals that take it in the submission system, where a note to the authors can sit
# beside the statement without being sent to anyone.
CONTRIBUTIONS_FILE = (
    "CRediT roles, in the author order of the manuscript. Every author should confirm their own line"
    " before this is entered in the submission system.\n\n"
    + "\n".join(f"- {name} — {roles}" for name, roles in ROLES)
    + "\n\nShaopei Ye is the corresponding author."
)

# Protein Science requires this in the manuscript and NAR Genomics and Bioinformatics in the cover
# letter and in the Methods or Acknowledgements. It has to be accurate: what the tools were used for,
# which parts of the work they touched, and what was done to check them.
AI_DISCLOSURE = """A large language model assistant (Anthropic Claude) was used in preparing this
work: to draft and revise the text, to write and review analysis code, and to check the manuscript
against the claim registry. It was not used to generate data or results. Every number in the
manuscript and in the supplementary note is computed by the accompanying code from a stored artefact
and inserted into the text by that registry, and a test fails if the text states a result the registry
does not hold or if a number is typed into the prose by hand, so no reported value can originate from a
language model. The authors designed the study, ran the analyses, checked every output, and are
responsible for the content."""

SUPPLEMENTARY_SENTENCE = "Supplementary Data are available at NAR Genomics and Bioinformatics Online."


def statements(body: dict[str, str]) -> dict[str, str]:
    """The statements that live outside the manuscript, for the journals that want them there."""
    return {
        "data_availability.md": "# Data availability statement\n\n" + data_availability(body),
        "financial_disclosure.md": "# Financial disclosure\n\n"
        + FUNDING
        + "\n\nPLOS asks for this in the submission system's Financial Disclosure field; it must not"
        " appear in the manuscript file.",
        "competing_interests.md": "# Competing interests\n\n" + COMPETING,
        "author_contributions.md": "# Author contributions (CRediT)\n\n" + CONTRIBUTIONS_FILE,
        "ai_disclosure.md": "# Use of AI tools\n\n" + AI_DISCLOSURE,
    }


SUPPORTING_CAPTIONS = [
    (
        "S1 Text",
        "The detailed version of every analysis in the Results, with the chaperone analysis, the"
        " comparison with the other published decomposition, the Limitations and the Methods in full.",
    ),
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
    ("S12 Table", "Putting a new protein's energies on its own kcal/mol scale (inside S1 Text)."),
    ("S13 Table", "Annotation enrichment on the held-out proteome, with its control (inside S1 Text)."),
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
    panel = lambda m: f"S{m.group(1)}{m.group(2)} Fig"  # noqa: E731
    text = re.sub(r"(?:Supplementary )?Fig(?:ure)?\.? S(\d+)([a-z])\b", panel, text)
    text = re.sub(r"Supplementary Fig(?:ure)?\.? S(\d+)", r"S\1 Fig", text)
    text = re.sub(r"Fig(?:ure)?\.? S(\d+)", r"S\1 Fig", text)
    # In-text citations lose the full stop: PLOS writes "Fig 1", not "Fig. 1".
    text = re.sub(r"Fig\. (\d)", r"Fig \1", text)
    text = re.sub(r"\*\*Figure (\d)\.", r"**Fig \1.", text)
    return text


def supporting_section() -> str:
    """The captions PLOS wants at the end of the manuscript file, in its own labelling."""
    lines = ["## Supporting information", ""]
    for name, caption in SUPPORTING_CAPTIONS:
        lines += [f"**{name}.** {caption}", ""]
    return "\n".join(lines)


def supplementary_material(tables: int) -> str:
    """Protein Science's own supplementary section: a short paragraph that names the files."""
    return (
        "## Supplementary Material\n\n"
        f"Supplementary Note 1 (`supplementary_note_1.md`) and {tables} supplementary tables"
        " (`s1_excluded_score_sets.md` through `s10_additivity_sweep.md`) accompany this article, with"
        " two supplementary figures (`FigureS1`, `FigureS2`). The note contains the detailed version of"
        " every analysis in the Results, including the identifiability analysis arm by arm, the"
        " per-protein comparisons behind each held-out test, and the folding-stability benchmark in"
        " kcal/mol. It also gives in full what this article condenses — the chaperone analysis, the"
        " comparison with the other published decomposition, the Limitations and the Methods — and"
        " carries Tables S11 to S13. The separate tables are the per-row data behind each analysis.\n"
    )


def title_page(tables: int, figures: int) -> str:
    """What Protein Science's checklist wants on the title page and the front matter does not carry.

    The title, the authors, their affiliations and the corresponding author are already in the
    manuscript's front matter above this section, so repeating them here would give the copy-editor two
    versions to reconcile. The page counts exist only once the file has been converted, so the line
    that carries them is a marker ``paper/export.py`` replaces.
    """
    return (
        "## Title page\n\n"
        f"Running title: {SHORT_TITLE}\n\n"
        f"Corresponding author's telephone: {TELEPHONE_MARKER}\n\n"
        f"{PAGE_COUNTS}\n\n"
        f"Display items: {figures} figures, no table in the main text.\n\n"
        f"Supplementary material: Supplementary Note 1 (`supplementary_note_1.md`), {tables}"
        " supplementary tables (`s1_excluded_score_sets.md` to `s10_additivity_sweep.md`) and 2"
        " supplementary figures (`FigureS1`, `FigureS2`); described in the Supplementary Material"
        " section.\n"
    )


def statement_section(heading: str, text: str) -> str:
    return f"## {heading}\n\n{text}\n"


def keywords_section() -> str:
    return "## Keywords\n\n" + "; ".join(KEYWORDS) + "\n"


def assemble(spec: dict, front: str, body: dict[str, str], tables: int) -> str:
    """One journal's arrangement of the same sections."""
    fixed = {
        "Author Summary": AUTHOR_SUMMARY + "\n",
        "Significance Statement": SIGNIFICANCE + "\n",
        "Keywords": keywords_section(),
        "Title page": title_page(tables, 5),
        "Supplementary Material": supplementary_material(tables),
        "Data availability": statement_section(
            "Data availability", data_availability(body, in_manuscript=True)
        ),
        "Supplementary data": statement_section("Supplementary data", SUPPLEMENTARY_SENTENCE),
        "Author contributions": statement_section("Author contributions", CONTRIBUTIONS),
        "Funding": statement_section("Funding", FUNDING),
        "Conflict of interest": statement_section("Conflict of interest", COMPETING),
        "AI disclosure": statement_section("Use of AI tools", AI_DISCLOSURE),
        "CRediT": statement_section("CRediT authorship contribution statement", CREDIT_ELSEVIER),
        "Competing interest": statement_section("Declaration of competing interest", ELSEVIER_COMPETING),
        "Elsevier funding": statement_section("Funding", ELSEVIER_FUNDING),
        "Elsevier AI": statement_section(
            "Declaration of generative AI and AI-assisted technologies in the manuscript preparation process",
            ELSEVIER_AI,
        ),
    }
    if spec.get("affiliation_marks") == "letters":
        # Lowercase superscript letters for the affiliations, after the name and before the address.
        front = re.sub(r"\^(\d)(?=[,^])", lambda m: "^" + "abcdefgh"[int(m.group(1)) - 1], front)
    out = [front.rstrip(), ""]
    for name in spec["order"]:
        if name == "display":
            if "Figures" in body:
                out.append(body["Figures"])
        elif name == "Abstract" and spec["abstract"] is not None:
            out.append("## Abstract\n\n" + spec["abstract"].read_text().rstrip() + "\n")
        elif name == "Supporting information":
            if spec.get("plos_labels"):
                out.append(supporting_section())
            elif "Supplementary material" in body:
                out.append(body["Supplementary material"])
        elif name == "Methods":
            out.append(body["Methods"].replace("## Methods", f"## {spec['methods_title']}", 1))
        elif name == "Appendix":
            out.append(
                body["Supplementary material"].replace(
                    "## Supplementary material", "## Appendix A. Supplementary material", 1
                )
            )
        elif name == "Captions":
            out.append(body["Figures"].replace("## Figures", "## Figure captions", 1))
        elif name == "Acknowledgements" and spec.get("plain_acknowledgements"):
            out.append(body["Acknowledgements"])
        elif name == "Acknowledgements" and spec.get("plos_labels"):
            # PLOS's Ethical Publishing Practice policy asks for AI use that generates or revises
            # content to be disclosed in the article body -- Methods, Acknowledgements or a legend.
            text = body["Acknowledgements"].replace("## Acknowledgements", "## Acknowledgments", 1)
            out.append(text.rstrip() + "\n\nUse of AI tools: " + AI_DISCLOSURE + "\n")
        elif name == "Acknowledgements" and not spec.get("separate_statements"):
            # NAR Genomics and Bioinformatics wants the relative contributions of all authors and the
            # AI disclosure under Acknowledgements, so the section carries both.
            text = body["Acknowledgements"].rstrip()
            out.append(
                text + "\n\nThe relative contributions of all authors are stated in the Author"
                " contributions section below.\n\nUse of AI tools: " + AI_DISCLOSURE + "\n"
            )
        elif name in fixed:
            out.append(fixed[name])
        elif name in body:
            out.append(body[name])
    text = "\n".join(out).rstrip() + "\n"
    if spec.get("plos_labels"):
        text = plos_labels(text)
    return text


# The strictest length rule among the journals this manuscript may go to: Protein Science asks that an
# article not exceed about 5,000 words of text, and Communications Biology gives the same figure for the
# main text without the Methods. Counting the Methods in, as here, satisfies both readings, and the
# journals with no limit are satisfied by anything. The detail this displaces is in the supplementary
# note, which carries the Methods and the Limitations in full.
TEXT_ENVELOPE = 5000

# Protein Science's title page carries the page counts, which do not exist until the file is converted.
PAGE_COUNTS = "*(page counts: filled in by paper/export.py when the manuscript is converted.)*"

# Two things a submission needs and a public repository must not carry: the corresponding author's
# telephone number and the suggested reviewers' names and addresses. The tracked files hold these
# markers; paper/export.py fills them from paper/private.toml, which is not committed, into the Word
# and PDF files only.
TELEPHONE_MARKER = "*(telephone: added from paper/private.toml when the manuscript is exported.)*"
REVIEWERS_MARKER = "*(suggested reviewers: added from paper/private.toml when the letter is exported.)*"


def words(text: str) -> int:
    return len(text.split())


def body_words(body: dict[str, str]) -> int:
    """The running text a journal counts: introduction through methods, without captions.

    A citation is not a word, whether it is still a marker or already a number in brackets.
    """
    return sum(
        words(references.without_citations(body[name]))
        for name in ("Introduction", "Results", "Discussion", "Methods")
        if name in body
    )


def cite(manuscript: str, spec: dict) -> str:
    """Number the citations in the order this journal's own sections put them, and write its list.

    The order is the journal's because the sections are: one journal has the Methods before the
    Results, and a source first cited in the Methods is then an early number there and a late one
    elsewhere. The list holds what this manuscript cites, so a source cited only in a statement the
    journal takes outside the manuscript is not in it. The supplementary note goes through here as
    well, and gets a list of its own.
    """
    cited = references.order(manuscript)
    records = references.load()
    references.check(cited, records, complete=False)
    manuscript = references.number(manuscript, cited)
    manuscript = manuscript.replace(
        references.LIST_MARKER, references.listing(cited, records, spec.get("reference_style", "vancouver"))
    )
    if spec.get("citations") == "parentheses":
        manuscript = references.NUMBERED.sub(lambda m: f"({m.group(1)})", manuscript)
    return manuscript


def check(spec: dict, abstract: str, running: int) -> list[str]:
    """Each journal's stated limits, enforced here rather than left to a later read."""
    failures = []
    if running > TEXT_ENVELOPE:
        failures.append(
            f"the running text is {running:,} words; the manuscript is held to {TEXT_ENVELOPE:,} so that"
            " the one file fits every journal it may be sent to"
        )
    cap = spec["abstract_cap"]
    if words(abstract) > cap:
        failures.append(f"the abstract is {words(abstract)} words; {spec['name']} caps it at {cap}")
    if len(SHORT_TITLE) > spec.get("short_title_cap", 70):
        failures.append(
            f"the running title is {len(SHORT_TITLE)} characters; "
            f"{spec['name']} allows {spec.get('short_title_cap', 70)}"
        )
    if spec.get("plos_labels"):
        summary = words(AUTHOR_SUMMARY.replace("## Author Summary", ""))
        if not 150 <= summary <= 200:
            failures.append(f"the Author Summary is {summary} words; PLOS asks for 150-200")
    if "Significance Statement" in spec["order"]:
        statement = words(SIGNIFICANCE.replace("## Significance Statement", ""))
        if not 50 <= statement <= 75:
            failures.append(
                f"the significance statement is {statement} words; Protein Science asks for 50-75"
            )
    low, high = spec.get("keyword_range", (4, 10))
    if "Keywords" in spec["order"] and not low <= len(KEYWORDS) <= high:
        failures.append(f"{len(KEYWORDS)} keywords; {spec['name']} asks for {low} to {high}")
    if "Keywords" in spec["order"] and spec.get("keyword_range") == (1, 7):
        joined = [k for k in KEYWORDS if re.search(r"\b(and|of)\b", k)]
        if joined:
            failures.append(
                f"keywords built with 'and' or 'of', which {spec['name']} asks to avoid: {joined}"
            )
    if spec.get("highlights"):
        points = highlights(json.loads(Path("paper/results.json").read_text()))
        if not 3 <= len(points) <= 5:
            failures.append(f"{len(points)} highlights; {spec['name']} asks for three to five")
        failures += [
            f"a highlight is {len(point)} characters; {spec['name']} allows 85: {point!r}"
            for point in points
            if len(point) > 85
        ]
    return failures


def main() -> None:
    # Built from the template rather than from the rendered manuscript: the rendered file has its
    # citations numbered in its own section order, and each journal needs them numbered in its own.
    registry = json.loads(Path("paper/results.json").read_text())
    text, missing = render.render(Path("paper/manuscript.md").read_text(), registry)
    if missing:
        raise SystemExit(f"the manuscript cites claims the registry does not have: {sorted(set(missing))}")
    title = text.split("\n", 1)[0].lstrip("# ").strip()
    front, body = sections(text)
    quoted = len(set(re.findall(r"\{\{([a-z0-9_]+)", Path("paper/manuscript.md").read_text())))
    today = datetime.date.today().strftime("%-d %B %Y")
    email = "shaopeiye55@gmail.com"
    running = body_words(body)
    outside = statements(body)

    if OUT.exists():
        shutil.rmtree(OUT)
    tables = sorted(TABLES.glob("s*.md"), key=lambda p: int(re.match(r"s(\d+)", p.name).group(1)))
    print(f"title {len(title)} chars, running title {len(SHORT_TITLE)}, running text {running:,} words\n")

    for journal, spec in JOURNALS.items():
        abstract = (
            spec["abstract"].read_text()
            if spec["abstract"] is not None
            else body["Abstract"].replace("## Abstract", "")
        )
        failures = check(spec, abstract, running)
        if failures:
            raise SystemExit(
                f"{spec['name']} would be sent a file that breaks a stated requirement:\n- "
                + "\n- ".join(failures)
            )

        folder = OUT / journal
        (folder / "figures").mkdir(parents=True)
        (folder / "supplementary").mkdir(parents=True)
        (folder / "manuscript.md").write_text(cite(assemble(spec, front, body, len(tables)), spec))
        (folder / "cover_letter.md").write_text(
            COVER.format(
                today=today,
                title=title,
                journal=spec["name"],
                email=email,
                fit=render.render(JOURNAL_FIT.get(journal, ""), registry)[0],
                reviewers=reviewer_block(spec),
                ai="" if spec.get("plos_labels") else AI_IN_LETTER,
            )
        )
        for name in spec["separate_statements"]:
            (folder / name).write_text(outside[name] + "\n")
        if spec.get("plos_labels"):
            # PLOS does not ask for it; the statement is kept in the folder so it is not re-invented if
            # the journal's policy changes or the paper moves.
            (folder / "ai_disclosure.md").write_text(outside["ai_disclosure.md"] + "\n")

        if spec.get("highlights"):
            points = "\n".join(f"- {point}" for point in highlights(registry))
            (folder / "highlights.md").write_text("# Highlights\n\n" + points + "\n")
        if spec.get("declaration_file"):
            (folder / "declaration_of_interest.md").write_text(DECLARATION_FILE)
        if spec.get("graphical_abstract"):
            for suffix in (".pdf", ".png"):
                shutil.copy(
                    FIGURES / f"fig_graphical_abstract{suffix}", folder / f"graphical_abstract{suffix}"
                )

        for label, stem in FIGURE_ORDER:
            name = label
            if spec.get("plos_labels"):
                name = f"S{label[7:]}_fig" if label.startswith("FigureS") else f"Fig{label[6:]}"
            elif spec.get("figure_names") == "underscore":
                name = label.replace("Figure", "Figure_")
            for suffix in (".pdf", ".png"):
                source = FIGURES / f"{stem}{suffix}"
                if source.exists():
                    shutil.copy(source, folder / "figures" / f"{name}{suffix}")

        for table in tables:
            number = int(re.match(r"s(\d+)", table.name).group(1))
            name = f"S{number}_table.md" if spec.get("plos_labels") else table.name
            if spec.get("plos_labels"):
                # a table's title and its note name other supporting items, which PLOS labels its own way
                (folder / "supplementary" / name).write_text(plos_labels(table.read_text()))
            else:
                shutil.copy(table, folder / "supplementary" / name)
        if NOTE.exists():
            # From the template, as the manuscript is: the note carries its own reference list, numbered
            # in the order the note cites and set in this journal's style.
            note, absent = render.render(NOTE.read_text(), registry)
            if absent:
                raise SystemExit(f"the note cites claims the registry does not have: {sorted(set(absent))}")
            note = cite(note, spec)
            if spec.get("plos_labels"):
                (folder / "supplementary" / "S1_text.md").write_text(plos_labels(note))
            else:
                (folder / "supplementary" / "supplementary_note_1.md").write_text(note)

        count = words((folder / "manuscript.md").read_text())
        readme = [
            f"# {spec['name']}",
            "",
            "Built from the template `paper/manuscript.md` and the registry; do not edit here, edit the",
            "template and rerun `paper/export.py`, or the folders will stop agreeing with each other.",
            "",
            f"- manuscript.md — {count:,} words in the file, {running:,} of running text, sections in",
            "  this journal's order",
            f"- cover_letter.md — dated {today}; the {spec['reviewers']} suggested reviewers are in"
            " paper/private.toml and reach "
            + (
                "the exported letter, not this file"
                if spec.get("reviewers_in_letter", spec["reviewers"] >= 6)
                else "reviewers_private.md for the submission system, not the letter"
            ),
            f"- figures/ — {len(FIGURE_ORDER)} files, PDF for submission and PNG for preview",
            f"- supplementary/ — the supplementary note and {len(tables)} tables",
        ]
        if spec.get("highlights"):
            readme.append("- highlights.md — the highlights, exported as an editable Word file")
        if spec.get("declaration_file"):
            readme.append(
                "- declaration_of_interest.md — the declaration of competing interests, exported as the"
                " Word file this journal takes at the upload step"
            )
        if spec.get("graphical_abstract"):
            readme.append("- graphical_abstract.pdf and .png — the graphical abstract, 13 cm wide at 600 dpi")
        if spec["separate_statements"]:
            readme += [
                "- " + ", ".join(spec["separate_statements"]) + " — the statements this journal takes",
                "  in its submission system rather than in the manuscript file",
            ]
        else:
            readme += ["- every statement is inside manuscript.md, which is what this journal asks for"]
        readme += [
            "",
            f"Checked against: {spec['verified']}.",
            "",
            "Applied:",
        ]
        readme += [f"- {note}" for note in spec["notes"]]
        if spec.get("text_budget"):
            readme += [
                "",
                f"Length: the journal asks that an article not exceed about {spec['text_budget']:,} words"
                f" of text. The running text here is {running:,} words, counting the Introduction, the"
                f" Results, the Discussion and the Methods; the figure legends are a further"
                f" {words(body.get('Figures', '')):,} and are not in that count.",
            ]
        if spec.get("tables") == "roman":
            readme += [
                "",
                "This journal numbers main-text tables with Roman numerals. The manuscript has no"
                " main-text table -- the comparison that was one is now a supplementary table -- so"
                " there is nothing to renumber; the supplementary tables keep S1 to S13.",
            ]
        if spec["supply"]:
            readme += ["", "**This journal asks for something the manuscript does not yet carry:**"]
            readme += [f"- {item}" for item in spec["supply"]]
        if spec["unverified"]:
            readme += ["", "**Not verified — check on the journal's own page before submitting:**"]
            readme += [f"- {item}" for item in spec["unverified"]]
        readme += [
            "",
            "Nothing in these files is left to fill in. The author contributions, the AI disclosure and",
            "the competing-interest and funding statements are the authors' own statements and are",
            "published as written, so each author should have read them before the files are sent.",
            "",
            f"The registry holds {len(registry)} numbers; the article quotes {quoted} of them and the",
            "supplementary note and the abstracts the others.",
            "",
        ]
        (folder / "README.md").write_text("\n".join(readme))
        flag = "" if not spec["unverified"] else f"  ({len(spec['unverified'])} unverified)"
        print(f"{spec['name']:34s} {count:6,} words  ->  {folder}{flag}")


if __name__ == "__main__":
    main()
