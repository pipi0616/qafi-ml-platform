# PLOS Computational Biology

Rendered from `paper/manuscript_rendered.md`; do not edit here, edit the source and rerun
`paper/submissions.py`, or the three folders will stop agreeing with each other.

- manuscript.md — 7,176 words in the file, 4,987 of running text, sections in
  this journal's order
- cover_letter.md — dated 11 December 2026; the 4 suggested reviewers are in paper/private.toml and reach the exported letter, not this file, since this journal takes them in its submission system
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
- Still to do by hand: double spacing and continuous line numbers in the final DOC or PDF, four suggested reviewers and suggested editors in the submission system, and a striking image if one is wanted.

**Not verified — check on the journal's own page before submitting:**
- whether a summarised Methods, with the full protocol in the supplementary note, is acceptable here: the article was condensed to fit every journal's length rule after the guidelines were read, and they were not re-read for this point

Still to supply: the archived release DOI in the data availability statement. The author
contributions and the AI disclosure state what was actually done, and each author has to
confirm them before they are sent.

The registry holds 476 numbers; the article quotes 160 of them and the
supplementary note and the abstracts the others.
