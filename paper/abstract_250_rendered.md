Variant effect predictors return one number per substitution, and one number cannot say *which* part
of a protein a mutation broke. We predict two for proteins with no measurements of their own: the
free energy costs to folding and to function. A thermodynamic readout over a shared predictor does
it: an abundance assay reads the folded fraction alone, an activity assay reads folding and function
together, a kcal/mol measurement reads the folding energy itself. Assays of different kinds therefore
train one model, with the split pinned by the measurements rather than fitted freely. We identify what
makes the split recoverable: proteins whose same variants are measured both ways. Trained on every
protein the two energies barely separate (correlated 0.85 on a
held-out protein, against 0.19 for that protein's measured energies);
restricting the readout to paired proteins gives 0.66, the
functional energy intact. On held-out KRAS, with seven free energies in kcal/mol, each energy tracks
its own measurement in all seven comparisons, 6 significantly under
a position-level bootstrap. On 3 further held-out proteins the folding axis
holds in every case and the functional axis in 2, and the two
energies lean opposite ways within one protein, which no single score can do. Positions the functional
energy calls costly are enriched 6.3-fold for annotated functional residues,
and an approved chaperone's response list is ranked at 0.76 AUROC with nothing
fitted. A census of 2,777 public score sets finds
16 such human proteins, making experiments rather than architecture the
binding constraint.
