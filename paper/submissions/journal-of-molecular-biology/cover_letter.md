12 December 2026

Dear Editors,

We are submitting "Two free energies instead of one score: predicting what a mutation costs a protein's fold and its function" for consideration at Journal of Molecular Biology.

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
nine proteins measured both ways and 218 small domains of
measured stability. Each of the ten held-out proteins on which a prediction
is scored against a measurement was searched against all 227 of those
sequences with MMseqs2 at its most sensitive setting. Of these, none has an
alignment at E < 1e-3, and the most significant alignment found anywhere has an E-value of
1.3. The tests against structural annotation are of a different kind, since
the model is never trained on annotation, but they are run on proteins that include relatives of the
fitted ones; repeated without the 737 proteins that have a detectable homologue among
the fitted sequences, the proteome-wide enrichment is 7.14-fold,
against 7.23-fold with them. Three things fall short of the default and are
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

A large language model assistant (Anthropic Claude) was used to draft and revise the text and to write
and review analysis code. It was not used to generate data or results: every number in the manuscript
is computed by the accompanying code from a stored artefact and inserted by a registry that a test
checks, so no reported value originates from a language model. The manuscript carries the same
disclosure.

Yours sincerely,

Shaopei Ye, on behalf of the authors
shaopeiye55@gmail.com
