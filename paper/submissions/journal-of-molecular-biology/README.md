# Journal of Molecular Biology

Built from the template `paper/manuscript.md` and the registry; do not edit here, edit the
template and rerun `paper/export.py`, or the folders will stop agreeing with each other.

- manuscript.md — 8,049 words in the file, 4,987 of running text, sections in
  this journal's order
- cover_letter.md — dated 11 December 2026; the 6 suggested reviewers are in paper/private.toml and reach reviewers_private.md for the submission system, not the letter
- figures/ — 7 files, PDF for submission and PNG for preview
- supplementary/ — the supplementary note and 10 tables
- highlights.md — the highlights, exported as an editable Word file
- graphical_abstract.pdf and .png — the graphical abstract, 13 cm wide at 600 dpi
- every statement is inside manuscript.md, which is what this journal asks for

Checked against: the guide for authors, read in full from the copy the authors saved from the journal's site on 11 December 2026.

Applied:
- Article type: Full Length Article. It is 'not limited in length', with a recommendation of no more than 15 printed pages, 10 figures and 4 tables; this manuscript has five figures and no table in the main text.
- A full-length article that discusses a computational method has to follow the journal's Computational Resources guidelines. Those ask for a web server or, where only code is offered, a detailed explanation of why not and of why the code will be used, and for a readme with sample input and output files. The explanation is in the cover letter, and the repository carries the weights and a worked example (examples/).
- The cover letter must state how data leakage was prevented, against a default of no homologue across the training and test sets, or less than 20% identity. The split here is at 30%, so the letter reports what was measured instead: no held-out protein scored against a measurement has a detectable sequence homologue among the fitted sequences, and the proteome-wide test is unchanged without the proteins that do.
- Title page: affiliations are marked with lowercase superscript letters and carry full postal addresses; the corresponding author's e-mail address is on it.
- Abstract of at most 250 words, so this folder uses the 250-word abstract.
- One to seven keywords, none built with 'and' or 'of'.
- Highlights are required as a separate editable file with 'highlights' in its name: three to five points of at most 85 characters each, which is checked when the folder is built.
- A graphical abstract is required as a separate file, landscape and at least 1328 pixels wide. It is drawn from the same artefact as Table S13 by paper/figures/fig_graphical_abstract.py, not by an image model, which Elsevier's policy would require a disclosure for.
- References are numbered in square brackets in order of citation, in Elsevier's style with every author named and journal names abbreviated.
- The declaration of generative AI use is a section of its own before the reference list, under the title the journal prescribes and opening with the sentence it prescribes.
- The funding sentence is the journal's own wording for unfunded work.
- CRediT roles are required and are a section of the manuscript; the Acknowledgements sit directly before the reference list.
- The manuscript must be uploaded as an editable Word file; a PDF is not accepted as the source. Figures are separate files named Figure_1 and so on, with their captions in the manuscript.
- Every supplementary file is cited in the text and captioned in the appendix section.

**This journal asks for something the manuscript does not yet carry:**
- the declaration of competing interests has to be made in Elsevier's declarations tool, which writes a Word file to upload with the submission; the statement in the manuscript is the tool's own wording for authors with nothing to declare
- the journal generally does not consider changes to the author list or its order after submission, so the order in this file is the one to be sure of

**Not verified — check on the journal's own page before submitting:**
- whether a summarised Methods, with the full protocol in the supplementary note, is acceptable here: the guide encourages supplementary material and does not say
- the guide does not say whether suggested reviewers are asked for; six are in reviewers_private.md in case the submission system does

Nothing in these files is left to fill in. The author contributions and the AI disclosure
state what was actually done, and each author has to confirm them before they are sent.

The registry holds 501 numbers; the article quotes 162 of them and the
supplementary note and the abstracts the others.
