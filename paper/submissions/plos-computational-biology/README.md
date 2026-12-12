# PLOS Computational Biology

Built from the template `paper/manuscript.md` and the registry; do not edit here, edit the
template and rerun `paper/export.py`, or the folders will stop agreeing with each other.

- manuscript.md — 7,222 words in the file, 4,987 of running text, sections in
  this journal's order
- cover_letter.md — dated 12 December 2026; the 4 suggested reviewers are in paper/private.toml and reach reviewers_private.md for the submission system, not the letter
- figures/ — 7 files, PDF for submission and PNG for preview
- supplementary/ — the supplementary note and 10 tables
- data_availability.md, financial_disclosure.md, competing_interests.md, author_contributions.md — the statements this journal takes
  in its submission system rather than in the manuscript file

Checked against: the submission guidelines, the figure guidelines and the supporting-information guidelines, read in full.

Applied:
- Section order is the journal's: Abstract, Author Summary, Introduction, Results, Discussion, Materials and Methods, Acknowledgments, References, then the supporting information captions last.
- The abstract is capped at 300 words and the Author Summary at 150-200; both are checked when this script runs, and it refuses to write a folder that breaks them.
- Supporting information is labelled the journal's way -- S1 Text, S1 Table, S1 Fig -- and the manuscript's cross-references are relabelled to match. The note becomes S1 Text.
- Funding, competing interests, author contributions (CRediT) and data availability are entered in the submission system rather than the manuscript, so each is a separate file here.
- Figure captions are kept in one block rather than after the paragraph that first cites each figure, which is what the journal asks for in the final file; move them when the manuscript is converted for the revised submission.
- Figures: TIFF or EPS at 300-600 dpi, at most 2250 x 2625 px and 10 MB each, RGB or greyscale, Arial/Times 8-12 pt, named Fig1.tif. The PDFs here are for the single-file initial submission, which the journal accepts; figure formatting is waived until provisional acceptance.
- No length limit applies. The manuscript is the same condensed text every folder carries -- under five thousand words of running text, so that one file fits every journal in the set -- with the Methods and the Limitations in full in S1 Text.
- AI use is disclosed in the Acknowledgments: the Ethical Publishing Practice policy (journals.plos.org/ploscompbiol/s/ethical-publishing-practice) does not forbid AI tools but requires any use that generates or revises content to be disclosed in the article body, in the Methods, the Acknowledgements or a figure legend. ai_disclosure.md is the same text, for the submission form if it asks.
- Double spacing, continuous line numbers and page numbers are applied to the Word and PDF files by paper/export.py. Still to do by hand: four suggested reviewers and suggested editors in the submission system, and a striking image if one is wanted.
- The Methods are summarised in the article and given in full in S1 Text. The submission guidelines, read again for this point on 12 December 2026, ask that the Materials and Methods 'provide enough detail to reproduce the findings' and say that 'Details of algorithms and protocol documents for clinical trials, observational studies, and other non-laboratory investigations may be uploaded as supporting information'.

Nothing in these files is left to fill in. The author contributions, the AI disclosure and
the competing-interest and funding statements are the authors' own statements and are
published as written, so each author should have read them before the files are sent.

The registry holds 501 numbers; the article quotes 162 of them and the
supplementary note and the abstracts the others.
