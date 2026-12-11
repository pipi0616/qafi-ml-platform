11 December 2026

Dear Editors,

We are submitting "Two free energies instead of one score: predicting what a mutation costs a protein's fold and its function" for consideration at PLOS Computational Biology.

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

We think the paper suits PLOS Computational Biology because its contribution is a modelling result with
an experimental consequence rather than a leaderboard position, and because it reports a negative
result about the available data beside the positive ones. What we hope
will interest the field is the specification it produces: the experiment that would most improve
mechanism prediction is a particular and cheap one, and it has been done for about sixteen human
proteins.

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
so its text can be read there. We have no competing interests to declare.

Yours sincerely,

Shaopei Ye, on behalf of the authors
shaopeiye55@gmail.com
