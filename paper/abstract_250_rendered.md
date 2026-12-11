Variant effect predictors return one number per substitution, which cannot say *which* part of a
protein broke. We predict two for proteins with no measurements of their own: the free
energy costs to folding and to function. A thermodynamic readout does it: an abundance assay reads the
folded fraction, an activity assay folding and function together, a kcal/mol measurement the folding
energy itself. Assays of different kinds therefore train one model, the split pinned by
measurement rather than fitted. What makes it recoverable is proteins whose same variants are
measured both ways. Trained on every protein the two barely separate (correlated
0.85 on a held-out protein, against
0.19 for its measured energies); restricting the readout to paired proteins
gives 0.66, the functional energy intact. On held-out KRAS, with
seven free energies in kcal/mol, each energy tracks its own in all seven,
six significantly under
a position-level bootstrap. On three further held-out proteins the folding axis
holds every time and the functional axis in two, and the two energies
lean opposite ways within one protein, which no single score can do. Scored over the whole
human proteome, positions the functional energy calls costly are enriched
7.2-fold for annotated functional residues across 20,516
proteins that gave no label or threshold, beating a burial-and-conservation control's
5.3, and an approved chaperone's response list is ranked at
0.76 AUROC with nothing fitted. A census of 2,777 public
score sets finds 16 such human proteins and
none elsewhere, making experiments rather than architecture the binding
constraint.
