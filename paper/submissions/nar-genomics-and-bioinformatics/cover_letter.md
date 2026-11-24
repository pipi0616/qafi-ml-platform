«date»

Dear Editors,

We are submitting "Two free energies instead of one score: predicting what a mutation costs a protein's fold and its function" for consideration at NAR Genomics and Bioinformatics.

Variant effect predictors return one number per substitution, and one number cannot say which part of a
protein a mutation broke. We predict two free energies — the cost to folding and the cost to function —
for proteins with no measurements of their own, by building into the model the fact that an abundance
assay sees folding alone while an activity assay sees folding and function together. The split is
therefore pinned by the measurements rather than fitted freely.

We want to be plain about what the paper does and does not claim, because we think the honest version is
the more useful one. On folding stability our model is behind the specialised architectures it is
benchmarked against, and on predicting one protein's binding a free zero-shot language-model score does
better than our functional energy. What the decomposition adds is an output that can be asked which
mechanism is broken, and we test that on the one protein where both energies have been measured, on that
protein's raw fitness, on three further proteins measured both ways, against structural annotation the
model never saw, and on an approved drug's own response list.

The paper also reports a negative result we believe is worth publishing on its own: we surveyed the whole
public MaveDB corpus and found that only about sixteen human proteins carry both readouts on at least
five hundred of the same variants. The constraint on this method is the experiments that exist, not the
modelling, and we say which experiment would lift it.

Every number in the manuscript is produced from a stored artefact by a single registry that the text is
rendered through; a test fails if the text cites a number the registry does not hold, and the twelve
numbers that are parsed from a notebook's recorded output rather than recomputed are listed in the
supplement as the softest in the paper.

We have no competing interests to declare, and the manuscript is not under consideration elsewhere.

Yours sincerely,

Peng Chen, on behalf of the authors
cpeng960@gmail.com
