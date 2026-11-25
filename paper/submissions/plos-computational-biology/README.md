# PLOS Computational Biology

Rendered from `paper/manuscript_rendered.md`; do not edit here, edit the source and rerun
`paper/submissions.py`, or the three folders will stop agreeing with each other.

- manuscript.md — 10,537 words, sections in this journal's order
- cover_letter.md — replace «date» before sending
- figures/ — 7 files, PDF for submission and PNG for preview
- supplementary/ — the supplementary note and 10 tables
- data_availability.md, financial_disclosure.md, competing_interests.md,
  author_contributions.md — the statements that belong outside the manuscript file

Checked against: the submission-guidelines, figures and supporting-information pages, fetched.

Applied:
- Section order is the journal's: Abstract, Author Summary, Introduction, Results, Discussion, Materials and Methods, Acknowledgments, References, then the supporting information captions last.
- The abstract is capped at 300 words and the Author Summary at 150-200; both are checked when this script runs, and it refuses to write a folder that breaks them.
- Supporting information is labelled the journal's way -- S1 Text, S1 Table, S1 Fig -- and the manuscript's cross-references are relabelled to match. The note becomes S1 Text.
- Funding, competing interests, author contributions (CRediT) and data availability are entered in the submission system rather than the manuscript, so each is a separate file here.
- Figure captions are kept in one block rather than after the paragraph that first cites each figure, which is what the journal asks for in the final file; move them when the manuscript is converted for the revised submission.
- Figures: TIFF or EPS at 300-600 dpi, at most 2250 x 2625 px and 10 MB each, RGB or greyscale, Arial/Times 8-12 pt, named Fig1.tif. The PDFs here are for the single-file initial submission, which the journal accepts; figure formatting is waived until provisional acceptance.
- Still to do by hand: double spacing and continuous line numbers in the final DOC or PDF, four suggested reviewers and suggested editors in the submission system, and a striking image if one is wanted.

Still to supply: the repository URL and the archived release DOI in data_availability.md,
the funders in financial_disclosure.md, the Acknowledgements, and the author
contributions.

The manuscript quotes 359 registered numbers.
