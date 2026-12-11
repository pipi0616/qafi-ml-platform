Variant effect predictors return one number per substitution, which cannot say *which* part of a
protein broke. We predict two for proteins with no measurements of their own: the free
energy costs to folding and to function. A thermodynamic readout does it: an abundance assay reads the
folded fraction, an activity assay folding and function together, a kcal/mol measurement the folding
energy itself. Assays of different kinds therefore train one model, the split pinned by
measurement rather than fitted. What makes it recoverable is proteins whose same variants are
measured both ways. Trained on every protein the two barely separate (correlated
{{identifiability_all_correlation:.2f}} on a held-out protein, against
{{measured_collinearity:.2f}} for its measured energies); restricting the readout to paired proteins
gives {{identifiability_paired_correlation:.2f}}, the functional energy intact. On held-out KRAS, with
seven free energies in kcal/mol, each energy tracks its own in all seven,
{{kras_significant_of_seven:w}} significantly under
a position-level bootstrap. On {{held_out_paired_proteins:w}} further held-out proteins the folding axis
holds every time and the functional axis in {{held_out_functional_significant:w}}, and the two energies
lean opposite ways within one protein, which no single score can do. Scored over the whole
human proteome, positions the functional energy calls costly are enriched
{{proteome_functional:.1f}}-fold for annotated functional residues across {{proteome_proteins:,}}
proteins that gave no label or threshold, beating a burial-and-conservation control's
{{proteome_functional_control:.1f}}, and an approved chaperone's response list is ranked at
{{gla_auroc_functional:.2f}} AUROC with nothing fitted. A census of {{mavedb_score_sets:,}} public
score sets finds {{paired_proteins_either_side}} such human proteins and
{{census_nonhuman_usable:w}} elsewhere, making experiments rather than architecture the binding
constraint.
