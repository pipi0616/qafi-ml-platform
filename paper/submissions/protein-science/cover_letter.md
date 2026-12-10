10 December 2026

Dear Editors,

We are submitting "Two free energies instead of one score: predicting what a mutation costs a protein's fold and its function" for consideration at Protein Science.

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

We are submitting this as a Methods and Applications article: the contribution is an approach that any
predictor with a residue representation could be fitted through, illustrated on specific proteins, with
the software open and available from the repository named in the data availability statement. We would
note that the running text is longer than the journal's guidance of about five thousand words, because
the identifiability result and its controls are what make the two energies interpretable rather than
decorative; we would rather cut at revision, with the editor's view of which parts to keep, than cut
now and be asked to restore them.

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

A large language model assistant (Anthropic Claude) was used to draft and revise the text and to write
and review analysis code. It was not used to generate data or results: every number in the manuscript
is computed by the accompanying code from a stored artefact and inserted by a registry that a test
checks, so no reported value originates from a language model. The manuscript carries the same
disclosure.

We suggest the following 6 reviewers. None has been a co-author or collaborator of ours in the past five years.

1. *(name, e-mail)* — mega-scale or high-throughput folding stability measurement
2. *(name, e-mail)* — machine-learned prediction of protein stability
3. *(name, e-mail)* — deep mutational scanning of enzyme or signalling proteins
4. *(name, e-mail)* — variant effect prediction and its benchmarks
5. *(name, e-mail)* — protein biophysics: the fold and function split, or chaperone pharmacology
6. *(name, e-mail)* — statistical identifiability in biological models

Yours sincerely,

Shaopei Ye, on behalf of the authors
shaopeiye55@gmail.com
