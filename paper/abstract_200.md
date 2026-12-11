Variant effect predictors return one number per substitution, and cannot say which part of a protein a
mutation broke. We predict two for proteins with no measurements of their own: the free energy costs
to folding and to function. A thermodynamic readout over a shared predictor does it: an abundance
assay reads the folded fraction alone, an activity assay reads both costs together, and a measurement
in kcal/mol reads the folding energy itself. Assays of different kinds therefore train one model, with
the split pinned by the measurements rather than fitted freely. We identify what makes the split
recoverable: proteins whose same variants are measured both ways. Trained on every protein the two
energies collapse together; restricting the readout to those paired proteins separates them with the
functional energy intact. On a held-out protein with seven free energies known in kcal/mol, each
energy tracks its own measurement in every comparison. On {{held_out_paired_proteins:w}} further
held-out proteins the folding axis holds in every case, and within one protein the two energies lean
opposite ways, which no single score can do. A census of {{mavedb_score_sets:,}} public score sets
finds {{paired_proteins_either_side}} such human proteins, making the experiments rather than the
architecture the binding constraint.
