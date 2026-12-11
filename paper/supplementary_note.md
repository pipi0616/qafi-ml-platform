# Supplementary Note 1

Every analysis the Results summarises is given here in full, with the comparisons that bound it. The
Results states what each analysis supports; this note states how far it can be pushed, which arm or
threshold or subset the figure depends on, and what the alternative readings are. Nothing here is a
different result from the main text — the numbers are the same registered numbers, rendered from the
same artefacts. The last four sections, N1.12 to N1.15, give in full what the main text condenses: the
chaperone analysis, the comparison with the other published decomposition, the Limitations and the
Methods. Sources are cited where each section first names them and are listed at the end of the note,
numbered separately from the article's references.

---

## N1.1 The identifiability comparison, arm by arm

### The whole KRAS exam for every arm

The configuration this paper ships was chosen on KRAS, a locked test protein, so a configuration
preferred there has been chosen with the exam in view. We cannot undo that, so the whole exam is
reported for every arm rather than the winner's score alone. Of the seven measured KRAS energies [@weng2024], the
matching energy wins significantly on {{identifiability_paired_significant}} under the published
readout, {{identifiability_all_significant}} with every protein in it,
{{identifiability_unpinned_significant}} with the two-step fit undone and
{{identifiability_l1_significant}} under the L1 penalty. The ranking is not close, and the collinearity
half of it is reproduced on held-out *training* proteins, under "Separation statistics on the training
side" below, which is the part of the argument that owes nothing to KRAS.

The headline is nonetheless sensitive to the choice of arm. Refitting on the
{{paired_training_proteins_published}} published paired proteins plus the {{added_paired_proteins}}
further training proteins that have two assays attached — a set that is *not* the census's
{{paired_both_ways}}, since three of the seven share too few variants to meet the rule and SRC shares
none — gives {{identifiability_sixteen_significant}} of the seven rather than
{{identifiability_paired_significant}}, a difference of one significant test.

That same arm predicts KRAS's measured folding better than the shipped one
({{sixteen_folding_accuracy:.3f}} against {{published_folding_accuracy:.3f}}), and in the
cross-validation it separates marginally better. On how often both axes point the right way at once the
published readout is {{published_both_axes_rank}}th of the {{cv_configurations}} arms, getting
{{cv_both_axes_right}} of {{cv_folds}} where the best arm gets {{best_both_axes_right}}; the
{{added_paired_proteins}}-protein arm gets {{sixteen_both_axes_right}} and the arm trained on everything
{{everything_both_axes_right}}. What the
published readout wins on is the collinearity of the two energies and the KRAS exam; what it loses on is
accuracy, a small margin of separation, and that tally. It was chosen for the first and the paper's
claims are about the first, but a reader who wants the most accurate folding energy should take a
different arm, and Table S2 gives all {{cv_configurations}}.

### What the collinearity criterion can and cannot establish

Two things keep the restriction from being a clean win, and both are measurable.

The first is that lower collinearity is only better down to the truth, and on this protein the truth is
known: KRAS's *measured* folding and binding energies correlate at {{measured_collinearity:.2f}}. The
configuration we ship sits at {{identifiability_paired_correlation:.2f}}, still some three times more
collinear than the quantities it is estimating, so what the restriction buys is a move towards the right
answer and not an arrival at it.

The second is that across the {{cv_configurations}} arms this criterion tracks how many proteins the
readout sees almost perfectly (Spearman {{collinearity_size_rho:.2f}}, p = {{collinearity_size_p:.3f}}),
and the arm we keep is the smallest. "Least degenerate" and "least fitted" cannot be separated with
seven points, and a reader should hold the choice that loosely: the restriction is defensible because
the alternative collapses the two energies into one, not because the criterion has been validated
against anything.

Two summaries of KRAS binding appear in this work and they are not interchangeable. The identifiability
comparison uses the correlation with the *mean* of KRAS's six partner energies, which is one number per
variant and so can be compared between configurations; elsewhere the paper reports the median of the six
per-partner correlations, which is the per-measurement quantity Fig. 2a plots. Each is used consistently
within its own comparison and neither is quoted against the other.

### How far the choice of arm reaches

The rival arm's weights are cached, so the question of how much the restriction changes the results that
follow can be answered rather than argued. Rescoring the {{arm_positions:,}} positions of the pocket
proteins under the {{arm_other}}-protein readout agrees with the shipped readout at Spearman
{{arm_rank_agreement:.3f}} on which positions are functionally costly, and puts
{{arm_quarter_agreement:.1%}} of them in the same costliest quarter — the quantity the position classes
and the pocket ranks are both built from. The chaperone list moves as little: AUROC
{{gla_auroc_functional:.3f}} under the shipped arm against {{gla_auroc_other_arm:.3f}} under the rival.

### An abundance-only protein is identifiable and still does not help

One further configuration sharpens what the requirement is. An abundance assay reads the folded fraction
directly, so an abundance-only protein is not degenerate the way an activity-only protein is: it pins
the folding energy and is merely silent about the other, and it should therefore be safe to add. It is
not. Adding the {{cv_abundance_only_proteins}} abundance-only proteins to the paired ones gives the worst
configuration we tried on both counts at once — the two energies correlate
{{cv_collinearity_abundance_only:.3f}}, the highest of any arm, and the separation falls to
{{cv_separation_abundance_only:.3f}} from {{cv_published_separation:.3f}}
(p = {{cv_separation_abundance_only_p:.3f}}). Being identifiable in principle is not the same as being
informative in a fit: a protein the readout only ever sees through an abundance assay lets the network
explain it with the folding head alone, leaving the functional head unconstrained there. What the method
needs is not two assays attached to a protein but the same variants read both ways.

### The accuracy trade

Neither arm is accurate in absolute terms. On the identifiability comparison's own metric — the
correlation with the mean of KRAS's six measured binding energies — a zero-shot ESM-2 [@lin2023] log-odds score
reaches {{identifiability_esm2_binding:.3f}} and AlphaMissense [@cheng2023] {{identifiability_am_binding:.3f}}, both
ahead of every configuration here. The comparison inverts on the folding axis, where we reach
{{identifiability_paired_fold:.3f}} against ESM-2's {{identifiability_esm2_fold:.3f}} and
AlphaMissense's {{identifiability_am_fold:.3f}}. A single score is the better predictor of KRAS binding
and the worse predictor of KRAS folding, and it cannot be both at once for a protein where you do not
already know which question to ask.

The restriction is also paid for on the folding axis, and the price is not small: against KRAS's
measured folding energy the shipped configuration reaches {{identifiability_paired_fold:.3f}} where
every other one reaches about {{identifiability_all_fold:.3f}}. We take that trade because the
decomposition is the point, but a reader who only wants folding should use the model trained on
everything.

### Separation statistics on the training side

Holding out one paired training protein at a time asks the same question without the locked test
protein, and gives the collinearity result the Results reports: with the readout as published the two
energies correlate {{cv_collinearity_published:.3f}} on a held-out training protein, and with every one
of the {{cv_proteins_everything}} entries in the training table allowed into the readout — the
{{corpus_human_proteins}} human proteins and the {{mega_scale_domains}} mega-scale domains [@tsuboyama2023], which every
arm keeps in any case — they correlate {{cv_collinearity_everything:.3f}}
(p = {{cv_collinearity_everything_p:.4f}} paired over the {{cv_folds}} proteins). The collapse is not a
KRAS accident. The same exam does not support the stronger statement. The separation the two configurations achieve on a held-out protein differs by only
{{cv_separation_everything:.3f}} against {{cv_published_separation:.3f}}, which is not significant
(p = {{cv_separation_everything_p:.2f}}), and the unrestricted readout is slightly the more accurate of
the two on both axes. So the case for restricting the readout is a case about collinearity and about
what the functional energy predicts on KRAS, not a case about separation statistics.

The same exam also cannot separate its candidates on the quantity it was built to compare. The shipped
configuration does not separate best ({{cv_published_separation:.3f}}): the leading alternative is ahead
by {{cv_best_alternative_difference:.3f}}, which is not significant
(p = {{cv_best_alternative_p:.2f}}).

The numbers behind the exam are these. It covers {{cv_configurations}} readout
configurations with {{cv_seeds}} models averaged per fold, on training proteins only, so the locked test
set plays no part in it. The whole spread between configurations ({{cv_configuration_spread:.3f}}) is
smaller than the standard deviation between *proteins* under the published readout
({{cv_protein_spread:.3f}}), and no configuration differs from any other on the functional axis: the
smallest p any of them reaches against the published readout is {{cv_functional_gap_min_p:.2f}}
(Fig. 5c). Averaged over held-out proteins the folding gap is {{cv_mean_gap_fold:.3f}} and the
functional gap {{cv_mean_gap_func:.3f}}; the folding axis holds across folds
(p = {{cv_gap_fold_p:.4f}}) and the functional axis does not (p = {{cv_gap_func_p:.2f}}), which with
{{cv_folds}} proteins is as much a statement about power as about the axis. Adding the four qualifying
training-side proteins makes the two energies measurably more collinear,
{{cv_collinearity_published:.3f}} to {{cv_collinearity_qualifying:.3f}}
(p = {{cv_collinearity_qualifying_p:.3f}}). Adding the activity-only proteins of ProteinGym [@notin2023] does not improve
the separation either, although it does lift the functional energy's accuracy on KRAS binding (from
{{binding_accuracy_baseline:.3f}} to {{binding_accuracy_with_activity:.3f}}) while making the two
energies slightly more collinear ({{energies_correlation_baseline:.2f}} to
{{energies_correlation_with_activity:.2f}}).

### A simulation on energies that are known

Everything above is an argument from data whose true energies nobody knows. A simulation knows them, and
we ran one to see whether the degeneracy is forced by the readout's structure. It is not, and what that
rules out is worth more than what it would have confirmed.

Per variant the arithmetic is not in doubt: a variant measured by an activity assay alone gives one
observation for two unknowns, so its split is undetermined. What the paper relies on is that a model
*shared across proteins* can bridge that — a variant's two energies come from its features, and
proteins measured both ways teach the shared map. The simulation is built that way: features determine
two energies, one network with two heads predicts them, each protein's assay type decides which readout
its rows pass through, and recovery is scored on proteins the fit never saw.

Given {{simulation_supplied_paired}} paired proteins out of sixty and ample data, the shared predictor
recovers the two energies on held-out proteins at {{simulation_supplied_fold_paired:.2f}} and
{{simulation_supplied_func_paired:.2f}} Spearman — and with **no** paired protein at all it reaches
{{simulation_supplied_fold_none:.2f}} and {{simulation_supplied_func_none:.2f}}. The two recovered
energies are not collinear either way ({{simulation_supplied_corr_none:.2f}} against
{{simulation_supplied_corr_paired:.2f}}). Paired proteins buy nothing there. Starve the fit instead —
{{simulation_sparse_paired}} training proteins and a fifth of the variants, nearer this paper's own
corpus — and they begin to matter for the folding energy ({{simulation_sparse_fold_none:.2f}} to
{{simulation_sparse_fold_paired:.2f}}) while the functional energy
({{simulation_sparse_func_none:.2f}} to {{simulation_sparse_func_paired:.2f}}) and the collinearity
({{simulation_sparse_corr_none:.2f}} to {{simulation_sparse_corr_paired:.2f}}) barely move. In the
well-supplied regime the two true energies correlate {{simulation_supplied_truth:.2f}}.

The sparse regime also shows the failure mode a collinearity criterion cannot see. There the two
energies really are correlated at {{simulation_sparse_truth:.2f}}, and the fit recovers them at
{{simulation_sparse_corr_none:.2f}} — it *understates* the collinearity by half. A rule that prefers the
arm with the lowest correlation would prefer that fit, and would be preferring the one that has lost the
structure rather than the one that has found it.

Neither regime reproduces what the real model does, where restricting the readout takes the collinearity
from {{cv_collinearity_everything:.2f}} to {{cv_collinearity_published:.2f}}. What the simulation
localises is therefore the source of the problem: the collinearity is not forced by the readout's
structure, which a well-specified model escapes without any paired protein. It comes from fitting that
structure to real features and real assays, where the shared map is approximate and the data are thin.
The case for restricting the readout rests on the measurements and not on a principle. Table S9 reports
both regimes.

### The scope of the negative result

The configuration comparison bounds what "adding paired data does not help" can mean. The architecture,
width and depth are the same in every arm, but the weights are not held fixed: each arm is a fresh fit
on a different set of rows, and the arms differ by as much as a sixty-fold change in training data. The
claim is therefore the narrow one — within this model, adding the paired proteins that exist does not
help — and not a statement about what a different architecture could extract from them.

---

## N1.2 The KRAS measurements

### How independent the seven are

The Bonferroni correction over the seven KRAS gaps is arithmetic within one protein and should be read
as such. The seven measurements [@weng2024] are six partners of one library plus its folding energy; their measured
values correlate with one another at a median {{kras_all_pairs_correlation:.2f}} over all twenty-one
pairs and {{kras_partner_correlation:.2f}} among the six binding ones, so the number of independent
experiments behind them is nearer two — one abundance-type readout and one binding-type — than seven.
The same standard this paper applies to the other decomposition's measurements applies here, and with
the protein as the unit KRAS is n = 1. What the seven buy is not seven validations but a check that the
result does not depend on which partner is asked.

The inferred energies also share a model family with the readout: they were fitted by MoCHI [@faure2024] under a
thermodynamic model of the same kind, which is why the raw-fitness test matters more than the count of
seven does.

### Scoring against raw fitness, and what a free score does there

The same MaveDB release [@rubin2025] deposits the library's *raw* fitness alongside the inferred energies — KRAS's
abundancePCA and the six bindingPCA assays, in three sequence blocks each — and each test below runs on
a median of {{kras_fitness_variants:,}} variants. The correlations are lower than in Fig. 2a, as they
should be, because fitness carries the assay's noise, which MoCHI's fit removes.

The raw-fitness table supports {{kras_fitness_tests}} tests and not more. The abundance assay is one
experiment and is scored once; each of the {{kras_fitness_partners_binding}} binding assays contributes
one test of whether what it shows beyond abundance follows the functional energy. Scoring the abundance
assay again inside each partner's shared variants would report one number
{{kras_fitness_partners_binding}} times, which is the pseudo-replication this paper objects to
elsewhere.

Winning {{kras_fitness_right_direction}} of the {{kras_fitness_tests}} means each energy beats *the
other energy*, which is a statement about coherence. The folding energy reaches
{{kras_fitness_folding_median:.3f}} against measured abundance where the functional energy reaches
{{kras_fitness_folding_wrong:.3f}}, and the functional energy reaches
{{kras_fitness_functional_median:.3f}} against the binding residual where the folding energy reaches
{{kras_fitness_functional_wrong:.3f}}, over {{kras_substitutions:,}} scored substitutions; the matching
energy is ahead of a free score in {{kras_fitness_beats_esm2}} of the {{kras_fitness_tests}} tests, and
across the inferred energies the right energy wins {{kras_right_energy_wins}} of
{{kras_fitness_partners}} partner comparisons.

On accuracy the two axes differ, as they do throughout. Our folding energy beats a free ESM-2 [@lin2023] score on
the abundance assay ({{kras_fitness_folding_median:.3f}} against {{kras_fitness_esm2_folding:.3f}},
p = {{kras_fitness_folding_esm2_p:.3f}}), and ESM-2 is ahead of our functional energy on
{{kras_fitness_esm2_ahead}} of the {{kras_fitness_partners_binding}} binding assays. Table S7 has the
full table.

On the inferred energies the same pattern holds: AlphaMissense [@cheng2023] predicts KRAS's measured binding better
than our functional energy does ({{alphamissense_binding:.3f}} against
{{kras_binding_func_energy:.3f}}), and ESM-2's log-odds correlate {{kras_esm2_folding:.3f}} with
measured folding and {{kras_esm2_binding:.3f}} with measured binding. Accuracy on a single measurement
is not what the decomposition buys.

### Each axis against a free score, protein by protein

Our folding energy ranks abundance better than ESM-2 on {{paired_folding_beats_esm2}} of the
{{paired_proteins_tested}} proteins measured both ways, and on KRAS as well — four of four — but only
{{paired_folding_beats_esm2_significantly}} of those margins survive the position-level test, and the
KRAS one is a coin flip ({{kras_folding_vs_esm2_gap:+.3f}}, p = {{kras_folding_vs_esm2_p:.2f}}). The
statement to carry is that the folding energy is reliably ahead of a zero-shot score on two of four
proteins and indistinguishable from it on the other two. Of the tests available on the proteins
measured both ways, our two energies pass {{paired_tests_passed}}.

On the functional axis our energy ranks the activity residual better than ESM-2 on
{{paired_functional_beats_esm2}} of the three proteins (median {{paired_functional_median:.3f}} against
{{paired_esm2_functional_median:.3f}}), and on KRAS binding it is behind. The folding axis is therefore
ahead of a free score and the functional axis is not.

### Calibration in kcal/mol

Regressing predicted on measured folding energy on KRAS gives a slope of
{{kras_calibration_slope:.2f}} and a root-mean-square distance from the diagonal of
{{kras_calibration_rmse:.2f}} kcal/mol, where predicting a flat zero for every variant scores
{{kras_calibration_rmse_zero:.2f}} and the *best* constant, the measured mean, scores
{{kras_calibration_rmse_best_constant:.2f}} (Fig. 2d). In absolute units, on a protein outside its
training distribution, the model loses to a constant by a wider margin than the comparison with zero
suggests. We therefore make no claim for the absolute scale beyond the benchmark it was fitted on, where
the error is {{stability_ours_rmse:.2f}} kcal/mol (Table S11).

---

## N1.3 CRX and the homology split

CRX is in the held-out set because the census found it, which means it joined the test side after the
split had been written and was never re-grouped with its relatives. Under the same homology rule used
for the split, {{crx_relatives_in_training}} proteins in the training *table* are related to CRX — other
homeodomain transcription factors — so the hole in the split is real.

What saves the result is narrower and more absolute than a homology argument: the model is fitted on the
{{paired_training_proteins_published}} paired proteins and the mega-scale domains [@tsuboyama2023] only, and
{{crx_relatives_in_readout}} of CRX's relatives is among them. Those seven proteins never enter the fit
at all, so there is nothing about CRX to remove. We confirmed this by refitting with them excluded and
obtained the same rows and, to within run-to-run noise, the same numbers
({{crx_folding_published:.3f}} against {{crx_folding_refitted:.3f}} on the folding axis, and
{{crx_functional_published:.3f}} against {{crx_functional_refitted:.3f}} on the functional one), which
is a check on the plumbing rather than an ablation. The {{crx_relatives_in_training}} relatives would
matter to a model fitted on the whole table, and this one is not.

### Sequence similarity to what the fit saw

The homology rule decides which proteins are held out together; it does not say how far a held-out
protein is from what the model was fitted on, and the fit sees much less than the training table holds.
So that was measured. Each of the {{leakage_heldout_proteins:w}} held-out proteins a prediction is scored
against a measurement on — KRAS, CYP2C9, G6PD, CRX, α-galactosidase A, the four further proteins of
the head-to-head and the viral protease — was searched with MMseqs2 [@steinegger2017] at its most sensitive setting against
all {{leakage_fitted_sequences}} sequences the published fit sees: the {{leakage_fitted_paired:w}} paired
proteins and the {{leakage_fitted_domains}} mega-scale domains left after decontamination. Of these,
{{leakage_confident_hits:w}} has an alignment at E < 1e-3. The most significant alignment found
between any of them and any fitted sequence has an E-value of {{leakage_lowest_evalue:.1f}}, which is
what chance gives, so no pair comes near the 20% identity some journals take as their default.

Two limits belong with that. A sequence search does not see a shared fold that has lost its sequence
similarity, and structural superfamilies were not compared. And the stability benchmark of Table S11 is
a different model on a different split: it keeps the split published with ThermoMPNN [@dieckhaus2024], which clusters
domains at 25% identity, because its purpose is to sit beside the published numbers.

---

## N1.4 Two numbers leaning apart: the control in full

That a decomposition's two numbers can lean in opposite directions is, on its own, cheap. Relative
solvent accessibility and the language model's positional entropy are untrained, require no paired data
and no identifiability argument, and on KRAS they lean apart further than our energies do
({{trivial_pair_burial:+.3f}} and {{trivial_pair_entropy:+.3f}}, a spread of
{{trivial_pair_spread:.3f}} against our {{preference_spread:.3f}}). The claim has to be about whether
each number tracks the measurement it is supposed to, which the held-out exam answers one axis at a
time, with different answers.

On the folding axis the decomposition is clearly ahead: burial passes {{trivial_pair_folding_passes}} of
the three tests where the folding energy passes all three, and reaches a median
{{trivial_pair_folding_median:.3f}} against measured abundance where the folding energy reaches
{{paired_folding_median:.3f}}. On the functional axis it is not ahead. Untrained positional entropy
passes {{trivial_pair_functional_passes}} of three where our functional energy passes two, at a median
{{trivial_pair_functional_median:.3f}} against {{paired_functional_median:.3f}}; on CYP2C9, the protein
where our functional axis fails, entropy succeeds. Of the {{trivial_pair_tests}} tests in the pair, the
untrained pair passes {{trivial_pair_passes}}.

So two numbers leaning apart is cheap, two numbers that each predict their own measurement is not — and
the half of our decomposition that earns that description is the folding half. The functional energy's
case rests on being the term a thermodynamic readout *defines*, with the units and the additivity that
follow and with an axis a conservation score does not have, not on being more accurate than one.

The single scores need the same care in the other direction. The near-zero preference of ESM-2 [@lin2023] on KRAS is a
coincidence of that protein and not a property of single scores: across the four held-out proteins where a preference can be measured its one
preference runs from {{esm2_preference_low:+.3f}} to {{esm2_preference_high:+.3f}}. What holds for every
single score on every protein is only this — the one number it gives is the one answer it has.

---

## N1.5 Additivity: the link function and the benchmark's rows

### Where the library's fitness comes from

The fitness values of the PDZ3 library [@faure2022] used here are not the tables deposited with it. They are computed
from the library's deposited sequencing reads (GEO GSE184042) by the repository's own pipeline, which
runs DiMSum [@faure2020] on them with the settings and the double-mutant filter of the published analysis. The two
agree on the variants both hold: over {{pdz3_reads_shared_abundance:,}} abundance variants the two
fitness values correlate at {{pdz3_reads_pearson_abundance:.6f}} (Pearson), and over
{{pdz3_reads_shared_binding:,}} binding variants at {{pdz3_reads_pearson_binding:.6f}}. The recomputed
tables are the ones in the archive.

### What the inversion assumes

Inverting the readout needs the library's wild-type folding and functional energies, which its scores
cannot supply because they carry no absolute anchor. We assume 0.8 and 1.0 kcal/mol. The result is not
flat in that choice — at 2.0 kcal/mol, where the model's own parameter initialises, the two figures fall
to {{doubles_r2_abundance_at_two:.3f}} and {{doubles_r2_binding_at_two:.3f}} — while the fitness route
it is compared with does not move at all, because a monotone link is fitted either way. The comparison
therefore reads one way only in the assumption's favour, and Table S10 is the sweep, so a reader can see
where it turns.

### Why the raw contrast is not the claim

Summing the *measured* single-mutant fitnesses gives R² {{doubles_r2_abundance_fitness:.3f}} and
{{doubles_r2_binding_fitness:.3f}}, worse than predicting the mean, and that contrast is not worth much:
adding two fitness values roughly doubles their magnitude, while the energies pass through a readout
that ends in a saturating curve, so the two routes differ by a link function and not only by a scale.
The comparison that isolates the link is to give the fitness sum a monotone one, fitted out of fold so
that no double mutant is scored by a curve that saw it. Given that, the fitness sum reaches
{{doubles_r2_abundance_fitness_monotone:.3f}} and {{doubles_r2_binding_fitness_monotone:.3f}} — ahead of
the energies on both assays (Supplementary Fig. S1b). Rescaled onto the fitness scale the energies reach
{{doubles_r2_abundance_fitness_rescaled:.3f}} and {{doubles_r2_binding_fitness_rescaled:.3f}}.

Ordering settles it more simply, because a monotone link cannot change a rank correlation and so neither
side needs one. The summed energies against the summed measured fitness, each as it comes, give
{{doubles_spearman_abundance_energies:.3f}} against {{doubles_spearman_abundance_fitness:.3f}} on
abundance and {{doubles_spearman_binding_energies:.3f}} against
{{doubles_spearman_binding_fitness:.3f}} on binding: indistinguishable, with the fitness sum marginally
ahead both times. The claim this supports is that the thermodynamic form is a good monotone link and
that what it provides is a *pre-specified* one, fixed by the physics before any double mutant is seen,
where the alternative has to be learned from double mutants of the protein in question.

### The published benchmark's rows

Our pooled figure on the published double-mutant benchmark [@li2026] is comparable with the published ones because
it is scored on the rows they are scored on, and those rows are not all double mutants:
{{doubles_synonymous:,}} of them ({{doubles_synonymous_share:.1%}}) carry a synonymous second
substitution, which the benchmark counts and which is easier to predict. On the rows that really are
double mutants our summed singles reach {{doubles_ours_genuine:.3f}}.

One caveat belongs with that table. The row usually quoted as the additive ceiling,
{{doubles_ceiling:.3f}} from summing measured singles, is computed on the {{doubles_ceiling_rows:,}}
doubles whose components were both measured, while every predictor is scored on all
{{doubles_total:,}}; on the matched subset ours scores {{doubles_ours_matched:.3f}}, so the distance to
the ceiling is larger than the column suggests.

The published entries, for reference, are SPURS at
{{doubles_published_spurs_doubles_directly:.2f}} predicting doubles directly, MutateEverything [@ouyang2023] at {{doubles_published_mutateeverything:.2f}}, SPURS
summed at {{doubles_published_spurs_additive:.2f}}, ThermoMPNN [@dieckhaus2024] summed at
{{doubles_published_thermompnn_additive:.2f}}, ProteinMPNN [@dauparas2022] summed at
{{doubles_published_proteinmpnn_additive:.2f}}, ESM-2 [@lin2023] summed at
{{doubles_published_esm2_additive:.2f}}, DDGun3D [@montanucci2019] at {{doubles_published_ddgun_3d:.2f}} and DDGun
sequence-only at {{doubles_published_ddgun_seq:.2f}}. Our margin over the entries we beat is
{{doubles_margin_abundance:.3f}} on abundance and {{doubles_margin_binding:.3f}} on binding.

---

## N1.6 The annotation enrichment: thresholds, controls and curation

The annotation the classes are judged against is that of Swiss-Prot [@uniprot2025]: the {{uniprot_annotated_active}} active
sites, {{uniprot_annotated_binding}} non-metal binding sites and {{uniprot_annotated_site}} other
annotated residues that fall inside the {{site_map_proteins}} proteins on which the position classes
were first drawn and the quartile chosen — the *site map* of this note — none of which the model sees.

### The quartile is a choice

A position counts as costly when it is in the worst quarter of an energy within its own protein, and a
quarter is a default. Tightening it to a tenth raises the functional enrichment to
{{quantile_tight:.1f}}-fold and loosening it to a median split lowers it to {{quantile_loose:.2f}}; the
tightest cut where the enrichment is still measurable on the available annotation is
{{quantile_tight_at:.2f}}. The *direction* survives up to a cut of {{quantile_direction_holds:.1f}},
which is the claim to keep; the figure of {{enrichment_functional:.1f}} is tied to the quarter and
should be read that way. The structural class's depletion is thinner still than the enrichment: it rests
on {{annotated_in_structural}} annotated positions.

### The unit of the test

Fisher's test treats the {{site_map_positions:,}} positions as independent and they are
{{site_map_proteins}} proteins' worth, so the figure to weigh is not its p-value but how far the effect
moves when any one protein is dropped. The annotations sit on only
{{enrichment_jackknife_proteins}} of those proteins — dropping any of the rest cannot change anything —
so the jackknife is over those {{enrichment_jackknife_proteins}}: the functional enrichment stays
between {{enrichment_functional_low:.2f}} and {{enrichment_functional_high:.2f}} and the structural
class stays depleted throughout ({{enrichment_structural_low:.2f}} to
{{enrichment_structural_high:.2f}}). No single protein carries it.

### Metal-binding annotation is excluded

Metal-binding positions are excluded here, as they are from the structural evidence, and for the same
reason: a residue holding a structural zinc is annotated as a binding site and is not a statement about
function. It is not a small choice, because almost half the annotation these proteins carry is metal —
{{uniprot_metal_in_map}} of the {{uniprot_annotated_total_in_map}} annotated positions inside the map,
{{uniprot_zinc_in_map}} of them zinc, out of {{uniprot_annotated_positions:,}} annotated positions in
the pinned release as a whole. Keeping them would move the strongest class from the functional
one to the mixed one ({{enrichment_functional_with_metals:.2f}}-fold functional against
{{enrichment_both_with_metals:.2f}}-fold mixed), which is a fact about what UniProt annotates rather
than about the decomposition.

### The untrained baseline, class by class and axis by axis

Classes built the same way from burial and a language model's log-odds [@tsishyn2025], on the same
{{site_map_positions:,}} positions and judged against the same annotations, get the functional half of
the four-class pattern and not the structural one: the baseline's functional class is enriched
{{control_trivial_functional:.2f}}-fold against ours at {{control_ours_functional:.2f}}, and its
structural class is not significantly depleted ({{control_trivial_structural:.2f}}-fold) where ours is
({{control_ours_structural:.2f}}-fold). Those p-values come from a within-protein permutation that keeps
each protein's class sizes and shuffles which positions carry them, rather than from the Fisher test:
ours is depleted at the smallest p two thousand draws can return, below {{permutation_floor:.4f}}, and
the baseline's at p = {{permuted_trivial_structural_p:.2f}} ({{permuted_ours_structural_p:.4f}} and
{{permuted_trivial_functional_p:.4f}} for the remaining two), while both functional classes are enriched
below that same floor ({{permuted_ours_functional_p:.4f}}). The margins between the two methods are
{{control_functional_margin:.2f}} on the functional class and {{control_structural_margin:.2f}} on the
structural one, at p = {{control_ours_structural_p:.4f}} and
{{control_trivial_structural_p:.2f}} respectively.

That comparison flatters the decomposition, and the reason is in how the classes are built. A position
is *structural* when the folding axis calls it costly **and the functional axis does not**, so the class
is a subtraction and a method whose two axes overlap more will subtract more. Asking the same question of
each axis whole — the entire folding-costly quartile, and the entire functionally costly one — removes
that interaction and gives the comparison the Results reports: our functionally costly quartile is
enriched {{axis_ours_functional:.2f}}-fold against the baseline's {{axis_trivial_functional:.2f}}, while
our folding-costly quartile is enriched {{axis_ours_folding:.2f}}-fold against burial's
{{axis_trivial_folding:.2f}}. The depletion of the structural class is real as a property of the classes
and should not be read as the folding axis being specifically structural.

### How much the classes cover

The enrichment rests on sparse evidence: of the {{uniprot_annotated_in_map}} annotated positions that
fall inside the mapped proteins at all, only {{annotated_in_functional_class}} are in the functional
class, which is why the co-crystal contacts are the denser check. And the clean single-axis classes are a
minority of what the model calls costly: {{positions_both_energies:,}} of {{positions_costly:,}} costly
positions are costly on *both* axes. The decomposition sorts the extremes; it does not claim every
position has one mechanism.

### The co-crystal contacts, protein by protein

The denser check is the set of ligand, peptide and nucleic-acid contact residues taken from co-crystal
structures [@yang2013; @zhang2024] — {{biolip_contacts:,}} residues across {{biolip_proteins}} proteins, metals excluded because
a structural zinc is not function. Pooled, they are enriched {{biolip_functional:.2f}}-fold among
functionally costly positions and depleted among structural ({{biolip_structural:.2f}}) and tolerant
ones ({{biolip_tolerant:.2f}}); protein by protein, the direction holds in {{biolip_agree}} of the
{{biolip_tested}} proteins with enough contacts to test (Fig. 3b).

---

## N1.7 Drug pockets under conventional tests

Five of the pocket proteins — BRAF, HMGCR, BTK, PPARG and ABL1 — are on the training side of the split,
though as the Methods sets out the fit never sees them either, and no training label anywhere marks a
pocket.

Taking only the pockets named before the analysis was run, the conventional residue-level test gives
{{pockets_active_significant}} of {{pockets_active}} active-site pockets sitting significantly among the
positions the model calls functionally costly, and {{pockets_allosteric_prelisted_significant}} of
{{pockets_allosteric_prelisted}} allosteric ones. Those are {{pockets_prelisted}} tests of one
hypothesis, so the uncorrected tally overstates them: controlling the false discovery rate across the
pre-listed family at 5% leaves {{pockets_prelisted_significant_bh}}, and Bonferroni leaves
{{pockets_prelisted_significant_bonferroni}}.

We do not believe those tallies, which is why the compact-patch null in the Results is the test to read.
That test compares a pocket's residues with the rest of its protein as though they were that many
independent positions, and a pocket is the most spatially correlated set of residues one could choose.
Against the patch null, {{pockets_spatial_significant}} of the {{pockets_spatial_tested}} pre-listed
pockets remain significant where the residue-level test called {{pockets_spatial_as_published}}
significant. No correction is applied to the patch family and none can be: the smallest p the null can
return is one patch in a protein's length, {{pockets_spatial_best_p:.3f}} here, which no procedure over
{{pockets_prelisted}} tests would pass. The two families are therefore reported separately and neither is
combined with the other — the comparison to read is pocket against patch, uncorrected, and the
residue-level tallies stand only as what the usual test would have claimed. Table S8 gives both for every
pocket.

The patch null draws every compact set of the same size in the same protein — a seed residue with its
nearest neighbours by alpha-carbon distance, enumerated rather than sampled — because a pocket's members
touch each other and share a burial regime. That null is also what shows the test is needed, since a
random patch sits at percentile {{pockets_spatial_patch_median:.2f}} in every one of the
{{pockets_spatial_tested}} proteins: a compact set of residues is more functionally costly than a
scattered one before any pocket is considered. Where a single score can be compared directly on this
task, the functional energy places the pocket ahead of the log-odds of ESM-2 [@lin2023] in {{pockets_beating_esm2}} of
{{pockets_compared_with_esm2}} pockets.

A further {{pockets_exploratory}} pockets were examined after the fact, two of them significant;
including those would raise the allosteric tally to {{pockets_allosteric_significant}} of
{{pockets_allosteric}}, which is why they are kept separate and drawn in italics in Fig. 3.

SHP2 is the clearest failure among them and is also the wrong test rather than a clean one. Its
allosteric tunnel sits at percentile {{pocket_shp2_percentile:.3f}} where random is 0.5, at
p = {{pocket_shp2_p:.2f}} on the residue-level test; its protein has no deposited structure here, so the
patch null could not be built for it. The tunnel maintains an autoinhibited conformation rather than
performing chemistry, SHP099 binds that state, and mutations there *activate* SHP2, so a readout trained
on loss of function has no term for what is being asked.

---

## N1.8 The census: thresholds and blind spots

### The threshold step is a change of object, not a filter

The chain of counts behind the headline is this: of the human, current, protein-coding score sets,
{{proteins_both_readouts}} proteins carry both an abundance and an activity assay,
{{proteins_after_curation}} survive curation on what the assay actually measured, and
{{paired_proteins_either_side}} carry at least 500 variants under both readouts. The rule rejects
proteins for two different reasons, and only one of them is scale: a protein whose two assays cover
different domains contributes nothing however large they are, and one of them, SRC, shares no variant at
all between its two assays.

The last step of the census is not a filter on the step above it but a change of object: the earlier
counts come from the release's metadata and this one from the model's label tables, which see different
proteins. Counted the census's own way the answer is the same number, {{survey_paired_both_ways}} of
{{survey_curated}}, but not the same proteins — the census's set contains KRAS, whose fitness it can
read, and not PTEN, whose activity assay it cannot. The threshold itself is a choice:
{{threshold_at_200}} proteins clear 200 variants and {{threshold_at_1000}} clear 1,000, so the headline
is not perched on a cliff, but it is not derived from anything either. We use 500 because a few hundred
shared variants is where a per-protein readout stops being fitted on noise, and the sweep is reported so
that a reader can take a different view.

### Two proteins the census cannot pair, and why the count is conservative

The census's listing is built from the release's own target mappings and keeps only the current version
of each set, so a score set that carries no UniProt mapping there is invisible to it. The PTEN activity
assay this model trains on, the lipid-phosphatase screen, is one of those: it is not among the {{mavedb_human_current}} sets
the census can see at all. PTEN does reach the candidate list, through its abundance assays and two
further sets *titled* as activity, and is then correctly dropped at curation because those two turn out
to be imaging of GFP-tagged protein, which is an abundance readout under an activity title. The net
effect is that the census cannot pair a protein the model does pair. Fig. 5b shows PTEN above the
threshold because that panel is counted from the model's own label tables rather than from the census.

KRAS is the mirror image and we count it no better. Its abundancePCA and six bindingPCA assays are in
the release, share thousands of variants, and are what the held-out test is scored against — but they
are deposited in three sequence blocks each, and only the energies MoCHI [@faure2024] fitted to them were ever
ingested into the label tables the threshold step counts from. So KRAS clears the rule and does not
appear in the figure either.

Between the two, the true number of usable paired proteins is at least two higher than the figure we
give, and still small enough that the conclusion stands.

Adding the four qualifying training-side proteins (ASPA, DLG4, KCNE1 and MLH1) is reported in the
Results as a change in separation
that is not significant. Weighting each added protein equally with the published ones rather than by its
row count gives {{cv_separation_qualifying_equal:.3f}} (p = {{cv_separation_qualifying_equal_p:.2f}}),
so the conclusion does not depend on how the extra rows are weighed.

### The census outside human

The count in the Results is of human proteins, because the labels are human; the readout is not.
Repeating the census over the whole release required grouping targets by their own sequence, since
MaveDB [@rubin2025] maps a UniProt accession only to human targets, and it required one correction the human part
never meets: {{census_proteolysis_share:.0%}} of current protein-coding sets are proteolysis assays,
which digest a library and read how much survives. Those measure folding, but read as activity assays
— their titles name no abundance word — so they pair with an abundance assay on the same domain and
manufacture identifiable proteins out of two readings of one energy. Counted correctly, the whole corpus
offers {{census_nonhuman_paired}} non-human candidate, {{census_nonhuman_name}}, with more variants
measured both ways than KRAS carries.

### The three deposit conditions, applied to our own proteins as well

Counting shared variants is necessary and not sufficient, and the conditions that decide whether a pair
is readable sit in free-text methods rather than in any field a query can reach. The target sequence
MaveDB stores for both arms of the one non-human candidate is the same open reading frame, because the
fusion partner belongs to the vector and not to the target. We wrote down three conditions before
applying any, and applied all three to the paper's own paired proteins as well, on the grounds that a
rule which disqualifies someone else's deposit and not our own is not a rule. That these conditions sit
where no database query reaches is why a census of titles and counts, including the first version of
ours, over-counts.

The first, that both assays read the same molecule, did not survive that test. Abundance in this field
is measured almost entirely by fusion — to a fluorescent protein in VAMP-seq [@matreyek2018], to a DHFR fragment in the
domainome's complementation assay [@beltran2025] — while activity is measured on the protein itself, so the arms
differ in reporter for {{census_reporter_mismatch}} targets, {{census_reporter_mismatch_ours}} of our own
{{census_reporter_mismatch_total}} among them. The rule would remove CYP2C9 and CRX, which pass their
held-out tests, so a reporter mismatch is a standing property of paired deep mutational scanning rather
than a defect of one deposit. We record it per target and leave it out of the verdict.

The two conditions that did survive are that the deposited scores be final rather than raw pipeline
output the depositors describe as superseded, and that the activity arm not need another deposited set
to be read as activity. Together they fire on {{census_deposit_fails}} target and on
{{census_deposit_fails_ours}} of ours. The one non-human candidate, over {{census_nonhuman_sets}} score
sets with {{census_nonhuman_variants:,}} variants measured both ways, fails both: its deposit directs
the reader to the publication for normalised data, and its activity arm is confounded by variants that
express without induction, which the depositors measured and offer as a correction. Subtracting that
leak removes more than half of the resulting error without removing it
({{plpro_func_gap_deposited:.2f}} to {{plpro_func_gap_corrected:.2f}} on the functional arm), which is
what one expects if the right normalisation is the one their publication applies and the deposit does
not.

The folding arm needs no such correction, and on it the transfer is clean: over {{plpro_positions}}
positions and {{plpro_mutations:,}} variants of a viral protease with no human relative, on a predicted
structure, abundance follows the folding energy at {{plpro_fold_right:.2f}} against the functional
energy's {{plpro_fold_wrong:.2f}} and {{plpro_fold_esm2:.2f}} for ESM-2 [@lin2023].

### Assay curation and its effect on the fit

{{assay_arguable_dropped}} of the paired training proteins are supervised in part by
conformation-dependent antibody selections. The inconsistency between the census and the model's own
training table is worth naming: the census applies this rule and excludes the insulin receptor's
equivalent antibody sets (Table S1), while the model's training table, assembled earlier, keeps CCR5's
and CXCR4's. We did not rebuild the model to match, because refitting the readout without them leaves
the held-out results where they were — {{assay_significant_as_published}} of {{assay_tests}} KRAS gaps
significant as published, {{assay_significant_dropped}} without them, with the binding axis at
{{assay_binding_as_published:.3f}} and {{assay_binding_dropped:.3f}} respectively — which is a
robustness check and not a validation of the assumption.

### What would move this forward

The census makes the next step concrete rather than aspirational, and what it names is a kind of
experiment rather than a species. Nothing in the readout requires a human protein, and the mega-scale
rows [@tsuboyama2023] that supply its kcal/mol anchor are not human; the corpus outside human is nevertheless unusable
— overwhelmingly proteolysis, and, where a genuine pair exists, disqualified by its own deposit. So the missing experiments are not "more deep mutational scans" but
activity assays on proteins whose abundance has already been mapped, as ddPCA [@faure2022] does both at once. A
dozen of those on unrelated proteins would do more for this method than any amount of architecture.

Two incidental findings may be useful to others working with the same data. First, orienting an assay
whose scores have no anchors by the skew of its distribution — an appealing shortcut — agrees with the
anchors on only {{skew_rule_agreement:.1%}} of the sets that have them, and fails exactly where most
variants are damaging, because then the bulk of the distribution sits at the damaged end and the tail
points the other way. Second, a non-trivial number of public score sets are not what a title suggests: a
predictor's output deposited beside real measurements, columns that merge two readouts, gain-of-function
screens filed among loss-of-function ones. We list the ones we excluded and why (Table S1).

---

## N1.9 Folding stability in kcal/mol

### Table S11 · Folding stability on the published mega-scale split

{{mega_test_mutations:,}} mutations of {{mega_test_domains}} held-out domains, scored with the split
published alongside ThermoMPNN [@dieckhaus2024] so that the rows sit beside the published ones without re-running them.
"Decontaminated" additionally removes the mega-scale domains [@tsuboyama2023] homologous to this work's own locked test
proteins; the two-energy model's kcal/mol rows come from that decontaminated set, so every result
elsewhere in this paper inherits it. The two fitted rows of ours are fitted on the published training
and validation domains and on nothing else, which is the material the published rows are fitted on too;
the first row, burial multiplied by the language model's log-odds [@tsishyn2025], has no parameters to fit. The published figures are quoted rather than re-measured:
ThermoMPNN's pooled Spearman and RMSE from its own table, its median per domain from the re-run of
it published with SPURS [@li2026], and SPURS' two figures from its supplement, which reports no RMSE.

| Model | Spearman | Median per domain | RMSE (kcal/mol) |
|---|---|---|---|
| Burial × language-model log-odds, zero parameters | {{stability_baseline_spearman:.3f}} | {{stability_baseline_median:.3f}} | not in kcal/mol |
| Ours, comparable training set | {{stability_ours_comparable_spearman:.3f}} | {{stability_ours_comparable_median:.3f}} | {{stability_ours_comparable_rmse:.3f}} |
| **Ours, decontaminated** | **{{stability_ours_spearman:.3f}}** | **{{stability_ours_median:.3f}}** | **{{stability_ours_rmse:.3f}}** |
| ThermoMPNN (published) | {{thermompnn_spearman:.3f}} | {{thermompnn_median_per_domain:.2f}} | {{thermompnn_rmse:.3f}} |
| SPURS (published) | {{spurs_spearman:.3f}} | {{spurs_median_per_domain:.2f}} | not published |

The model is behind both specialised architectures on every metric all three report, and well ahead of
the zero-parameter baseline. Predicting folding stability accurately is not what the method is for; the
table is here so that the rest of the paper can be read against a known reference point, and because the
kcal/mol anchor the two-energy model inherits comes from this fit. Keeping the exam clean costs
{{decontamination_cost_pooled:.3f}} Spearman ({{decontamination_cost_median:.3f}} on the
median-per-domain metric).

---

## N1.10 Putting a new protein's energies on its own kcal/mol scale

The two axes are miscalibrated in opposite directions, which is why they need different corrections. The
folding energies are spread {{calibration_fold_spread:.2f}} times wider than the measurements, so a
slope repairs them and an offset cannot: twenty measured variants beat the best constant in
{{calibration_fold_affine_share:.0%}} of {{calibration_draws}} draws. The functional energy is
under-dispersed instead, at {{calibration_bind_spread:.2f}} times the spread of KRAS's six measured
binding energies [@weng2024], so it sits near the best constant with no calibration at all and an offset alone moves
it past. Twenty measured variants, one at each of twenty positions with every other position held out,
put the folding energy at {{calibration_cell_fold_affine_20:.2f}} kcal/mol against the best constant's
{{calibration_cell_fold_constant_20:.2f}}, near the {{calibration_cell_fold_affine_ceiling:.2f}} a fit
on every variant at once would reach. That matters for the proteome-wide scores of N1.11, whose
{{proteome_substitutions:,}} substitutions are otherwise readable as ranks within a protein and not as
energies across proteins.

Two caveats travel with the recipe. Two variants are not enough, since two points fix a line exactly and
the worst tenth of such calibrations lands at {{calibration_fold_tail:.1f}} kcal/mol. And the recipe is
not a property of this decomposition: a free ESM-2 [@lin2023] log-odds score calibrated from the same twenty
reaches {{calibration_cell_fold_esm_20:.2f}} where ours reaches
{{calibration_cell_fold_affine_20:.2f}}, and our ceiling is the lowest of the three predictors on
{{calibration_ours_best}} of the seven measurements, by margins of a few hundredths.

### Table S12 · How many measured variants a calibration needs

Root-mean-square error in kcal/mol against KRAS's measured free energies, median over
{{calibration_draws}} draws. Each draw takes *k* positions at random, one measured variant at each,
fits on those and scores every variant at a position it did not draw; holding out the position and not
merely the variant matters, because substitutions at one position share a structural environment and a
calibration fitted there would otherwise be scored partly on itself. The folding column is the one
measured folding free energy; the binding column is the mean over the six measured binding free
energies. "Every variant" is the ceiling a fit on all of them at once would reach, which no *k* can
beat. The three calibrated predictors are given the same draws and the same held-out rows.

| | *k* = 2 | 5 | 20 | 50 | every variant |
|---|---|---|---|---|---|
| **Folding free energy** | | | | | |
| Our folding energy, read as kcal/mol | {{calibration_cell_fold_raw_2:.3f}} | {{calibration_cell_fold_raw_5:.3f}} | {{calibration_cell_fold_raw_20:.3f}} | {{calibration_cell_fold_raw_50:.3f}} | — |
| Our folding energy, offset from *k* | {{calibration_cell_fold_offset_2:.3f}} | {{calibration_cell_fold_offset_5:.3f}} | {{calibration_cell_fold_offset_20:.3f}} | {{calibration_cell_fold_offset_50:.3f}} | — |
| **Our folding energy, offset and slope from *k*** | **{{calibration_cell_fold_affine_2:.3f}}** | **{{calibration_cell_fold_affine_5:.3f}}** | **{{calibration_cell_fold_affine_20:.3f}}** | **{{calibration_cell_fold_affine_50:.3f}}** | **{{calibration_cell_fold_affine_ceiling:.3f}}** |
| ESM-2 log-odds, offset and slope from *k* | {{calibration_cell_fold_esm_2:.3f}} | {{calibration_cell_fold_esm_5:.3f}} | {{calibration_cell_fold_esm_20:.3f}} | {{calibration_cell_fold_esm_50:.3f}} | {{calibration_cell_fold_esm_ceiling:.3f}} |
| Burial × ESM-2 log-odds, offset and slope from *k* | {{calibration_cell_fold_burial_2:.3f}} | {{calibration_cell_fold_burial_5:.3f}} | {{calibration_cell_fold_burial_20:.3f}} | {{calibration_cell_fold_burial_50:.3f}} | {{calibration_cell_fold_burial_ceiling:.3f}} |
| Best constant from *k* | {{calibration_cell_fold_constant_2:.3f}} | {{calibration_cell_fold_constant_5:.3f}} | {{calibration_cell_fold_constant_20:.3f}} | {{calibration_cell_fold_constant_50:.3f}} | — |
| **Binding free energies, mean of six** | | | | | |
| Our functional energy, read as kcal/mol | {{calibration_cell_bind_raw_2:.3f}} | {{calibration_cell_bind_raw_5:.3f}} | {{calibration_cell_bind_raw_20:.3f}} | {{calibration_cell_bind_raw_50:.3f}} | — |
| Our functional energy, offset from *k* | {{calibration_cell_bind_offset_2:.3f}} | {{calibration_cell_bind_offset_5:.3f}} | {{calibration_cell_bind_offset_20:.3f}} | {{calibration_cell_bind_offset_50:.3f}} | — |
| **Our functional energy, offset and slope from *k*** | **{{calibration_cell_bind_affine_2:.3f}}** | **{{calibration_cell_bind_affine_5:.3f}}** | **{{calibration_cell_bind_affine_20:.3f}}** | **{{calibration_cell_bind_affine_50:.3f}}** | **{{calibration_cell_bind_affine_ceiling:.3f}}** |
| ESM-2 log-odds, offset and slope from *k* | {{calibration_cell_bind_esm_2:.3f}} | {{calibration_cell_bind_esm_5:.3f}} | {{calibration_cell_bind_esm_20:.3f}} | {{calibration_cell_bind_esm_50:.3f}} | {{calibration_cell_bind_esm_ceiling:.3f}} |
| Burial × ESM-2 log-odds, offset and slope from *k* | {{calibration_cell_bind_burial_2:.3f}} | {{calibration_cell_bind_burial_5:.3f}} | {{calibration_cell_bind_burial_20:.3f}} | {{calibration_cell_bind_burial_50:.3f}} | {{calibration_cell_bind_burial_ceiling:.3f}} |
| Best constant from *k* | {{calibration_cell_bind_constant_2:.3f}} | {{calibration_cell_bind_constant_5:.3f}} | {{calibration_cell_bind_constant_20:.3f}} | {{calibration_cell_bind_constant_50:.3f}} | — |

Four things are worth reading off it. The uncalibrated rows do not move with *k*, because nothing is
fitted in them, and they are where the two axes differ: the folding energy sits far behind the best
constant and the functional energy beside it, which is over-dispersion against under-dispersion rather
than one axis being better than the other. An offset alone never rescues the folding axis, at any *k*
tried here, while on the functional axis it is ahead of the best constant at every *k* — the difference
the two dispersions predict, and the reason the recipe is not one recipe. At *k* = 2 every two-parameter
calibration, ours and both controls, is behind the best constant on both axes, because two points fix a
line exactly and the line can be absurd; ours passes the best constant between two and five variants on
the folding axis and between five and twenty on the functional one, and from twenty variants on it is
the best row on both. And the two calibrated controls track our two energies within a few hundredths at
every *k*, the language model ahead of our functional energy at two and five variants and behind it from
twenty on. That last row is the honest limit of the
result: what twenty measured variants buy is kcal/mol out of any monotone predictor, and what the
decomposition adds is that there are two of them to calibrate, each landing on the measurement it was
built for, where a single score has one calibration and must choose which energy to be.

## N1.11 The site classes on the proteins that built nothing

The enrichment in N1.6 is measured on the {{site_map_proteins}} proteins the site map covers, which are
also the proteins the quartile threshold was chosen on. Both energies were therefore scored for every
possible substitution of the human reference proteome [@uniprot2025] — {{proteome_substitutions:,}} substitutions over
{{proteome_positions:,}} positions — so that the same classes, the same Swiss-Prot annotations and the
same curation rule could be applied to proteins that contributed nothing to any of them.
{{proteome_excluded}} proteins are removed: the {{site_map_proteins}} of the site map, the held-out
benchmark, and every protein behind a paired training assay. What is left is
{{proteome_proteins:,}} proteins and {{proteome_held_out_positions:,}} positions.

Three quantities are reported for each class rather than one. The pooled odds ratio is the statistic
N1.6 uses, and at this scale it is the least informative of the three, because eleven million positions
are not eleven million independent observations: they are twenty thousand proteins' worth, and a
protein's positions share its annotation density and its own two thresholds. So the interval is a
percentile interval over proteins resampled with replacement. The p-value is the within-protein
permutation N1.6 uses, drawn from its exact distribution instead of by shuffling — with each protein's
class sizes and annotation count held fixed, the annotated count in a class is hypergeometric, which
makes {{proteome_draws:,}} draws over eleven million positions cheap. That the fast form agrees with the
published permutation is checked on the site map itself before it is used here, and the check is a
command-line flag on the script rather than a claim.

Contributing nothing to the fit is not the same as being unrelated to it. Of these proteins,
{{proteome_related}} have a detectable homologue among the fitted sequences by the search described in
N1.3: {{proteome_related_via_paired}} through a paired protein, {{proteome_related_via_families}} of
those through the two chemokine receptors or the LDL receptor, whose families are large, and
{{proteome_related_via_domains}} through a mega-scale domain [@tsuboyama2023]. Leaving them out as well leaves
{{proteome_unrelated_proteins:,}} proteins and the pattern where it was. The functional class is
enriched {{proteome_unrelated_functional:.2f}}-fold ({{proteome_unrelated_functional_low:.2f}} to
{{proteome_unrelated_functional_high:.2f}}), the mixed class {{proteome_unrelated_mixed:.2f}}-fold, and
the structural and tolerant classes are depleted to {{proteome_unrelated_structural:.2f}} and
{{proteome_unrelated_tolerant:.2f}}; the control reaches {{proteome_unrelated_functional_control:.2f}},
{{proteome_unrelated_mixed_control:.2f}}, {{proteome_unrelated_structural_control:.2f}} and
{{proteome_unrelated_tolerant_control:.2f}} on the same four. The result does not rest on relatives of
what was fitted.

### Table S13 · Annotation enrichment on the held-out proteome

| Class | Positions | Odds ratio | 95% interval | Control | Control's interval | *p* |
|---|---|---|---|---|---|---|
| Functionally costly | {{proteome_functional_positions:,}} | {{proteome_functional:.2f}} | {{proteome_functional_low:.2f}} – {{proteome_functional_high:.2f}} | {{proteome_functional_control:.2f}} | {{proteome_functional_control_low:.2f}} – {{proteome_functional_control_high:.2f}} | {{proteome_p:.4f}} |
| Costly on both axes | {{proteome_mixed_positions:,}} | {{proteome_mixed:.2f}} | {{proteome_mixed_low:.2f}} – {{proteome_mixed_high:.2f}} | {{proteome_mixed_control:.2f}} | {{proteome_mixed_control_low:.2f}} – {{proteome_mixed_control_high:.2f}} | {{proteome_p:.4f}} |
| Structurally costly | {{proteome_structural_positions:,}} | {{proteome_structural:.2f}} | {{proteome_structural_low:.2f}} – {{proteome_structural_high:.2f}} | {{proteome_structural_control:.2f}} | {{proteome_structural_control_low:.2f}} – {{proteome_structural_control_high:.2f}} | {{proteome_p:.4f}} |
| Tolerant | {{proteome_tolerant_positions:,}} | {{proteome_tolerant:.2f}} | {{proteome_tolerant_low:.2f}} – {{proteome_tolerant_high:.2f}} | {{proteome_tolerant_control:.2f}} | {{proteome_tolerant_control_low:.2f}} – {{proteome_tolerant_control_high:.2f}} | {{proteome_p:.4f}} |

Odds of carrying a Swiss-Prot active or non-metal binding annotation in each class against every other
position, on the {{proteome_proteins:,}} proteins that gave no label, parameter or threshold. The
interval is over proteins, not positions. The control column builds the same four classes from relative
solvent accessibility and a language model's log-odds in place of the two energies, on the same
positions and judged against the same annotations.

The control is the row that carries the argument. A single score cannot put two classes on opposite
sides of 1, so the direction of this pattern is structural rather than empirical — but burial and
conservation are two scores, and two scores can. They do, and less far: the functional class reaches
{{proteome_functional_control:.2f}} against our {{proteome_functional:.2f}}, and the structural class is
depleted only to {{proteome_structural_control:.2f}} against our {{proteome_structural:.2f}}, and in none of the four
classes does the control's interval reach ours. What the decomposition adds over the two features it could
have been replaced by is therefore a sharper separation of annotated function from annotated structure,
measured where neither the classes nor the threshold had anything to learn from.

---

## N1.12 The chaperone list in full

Migalastat is an approved pharmacological chaperone for Fabry disease, and the variants of
α-galactosidase A that respond to it were measured, one at a time, in a cell assay [@benjamin2017]. The protein is
absent from every split and unrelated to any training protein under the alignment rule used throughout.
Ranking its {{gla_labelled_substitutions}} labelled substitutions ({{gla_rescued}} of them rescued) by
the functional energy alone, with nothing fitted, separates responders from non-responders at an AUROC
of {{gla_auroc_functional:.3f}}, against {{gla_auroc_esm2:.3f}} for a zero-shot language model,
{{gla_auroc_baseline:.3f}} for the zero-parameter baseline (burial × language-model log-odds [@tsishyn2025]) and {{gla_auroc_folding:.3f}} for our own
folding energy (Fig. 4). Resampling whole positions and scoring every predictor on the same draws, the
functional energy beats the zero-parameter baseline (gap {{gla_gap_over_baseline:.3f}},
p = {{gla_gap_baseline_p:.3f}}) and our own folding energy (gap {{gla_gap_over_folding:.3f}},
p = {{gla_gap_folding_p:.3f}}), and is ahead of the language model by {{gla_gap_over_esm2:.3f}} AUROC at
p = {{gla_gap_p:.3f}}, which is not significant. Matching a language model of this size on an external
clinical list, with nothing fitted, is what the data support.

What this ranking is *not* is a demonstration that the decomposition identified the mechanism, and the
distinction is worth keeping because the pharmacology predicts the opposite of what we find. Migalastat
works by stabilising the fold, so the axis that should separate responders is the folding one, and our
folding energy is the worst of the four scores tested. Rescued variants are milder on every axis at once
— folding energy {{gla_fold_energy_rescued:.2f}} against {{gla_fold_energy_not_rescued:.2f}} kcal/mol,
functional energy {{gla_func_energy_rescued:.2f}} against {{gla_func_energy_not_rescued:.2f}}, and more
solvent-exposed ({{gla_rsa_rescued:.2f}} against {{gla_rsa_not_rescued:.2f}}) — and the contrast between
the two energies, the only quantity that isolates mechanism rather than severity, separates responders
at an AUROC of {{gla_mechanism_contrast_auroc:.2f}}: chance. On this list the functional energy is the
best single severity score we tested. A mechanistic claim would need a drug whose responders are severe
on one axis and intact on the other, which these are not.

---

## N1.13 The other published decomposition, in full

Several methods separate stability from function: Cagiada et al. [@cagiada2023] classify positions with a trained model
over an evolutionary score and a Rosetta ΔΔG, FunC-ESMs [@cagiada2025] with two fixed thresholds over two language
models and no training at all, DETANGO [@ding2026] by decomposing language-model representations directly, and
Otwinowski's three-state model [@otwinowski2018] is the direct ancestor of the readout used here. One of them, Galpern et
al. [@galpern2026], publishes precomputed per-variant values for a set of cancer genes, so it can be scored on our
held-out proteins without reimplementation: five of its proteins are locked test proteins here with
measurements attached, giving {{galpern_measurements}} measurements on {{galpern_proteins}} proteins.
Their paper does not run this test, so this is a new comparison rather than a failure to reproduce them.

On the {{galpern_folding_measurements}} measurements that see folding alone the two methods are
comparable — we are closer on {{galpern_folding_wins}} of them, they on the rest. On the activity and
binding measurements our functional energy is closer in **{{galpern_functional_wins}} of
{{galpern_functional_measurements}}**, with a median correlation of {{galpern_functional_ours:.3f}}
against {{galpern_functional_theirs:.3f}} for their second term, whose per-protein medians never exceed
{{galpern_their_dark_max:.2f}} and are negative on two of the five (Supplementary Fig. S2); with the
protein as the unit all {{galpern_functional_proteins}} go our way, a sign test p of
{{galpern_functional_protein_p}}. The likely reason is supervision: their decomposition subtracts a
physical folding term from an evolutionary score with nothing pinning the remainder, while the
functional energy here is pinned by activity assays.

Two comparisons temper that. Their second term is a residual and is not meant to be read on its own, so
what belongs beside our functional energy is their *combined* prediction; against that the median is
{{galpern_functional_ours:.3f}} to {{galpern_total_functional:.3f}} and we are closer on
{{galpern_total_wins}} of {{galpern_functional_measurements}}, which is a draw. And a single ESM-2 [@lin2023]
log-odds score, which costs nothing and is not a decomposition at all, reaches a median
{{galpern_esm2_functional:.3f}} on those same measurements against our
{{galpern_functional_ours:.3f}}, and is ahead of our functional energy on {{galpern_esm2_ahead}} of
them. So the claim that survives is specific: their second term cannot be read alone where ours can, and
on accuracy against these measurements the three are close. The case for the decomposition is what a
single score cannot do — answer the two questions differently — which is the argument the rest of
this paper makes.

---

## N1.14 Limitations in full

**Accuracy is not where the contribution lies.** On folding stability the model is behind the
specialised architectures it can be benchmarked against (N1.9, Table S11), and on the
functional axis a free zero-shot language-model score is level with ours or ahead of it, on KRAS binding
and on the shared measurements with the other decomposition. The decomposition's value is the question
it can be asked, not the number it returns on either axis alone.

**The absolute scale does not transfer without calibration.** On a protein outside the training
distribution the folding energy read straight off in kcal/mol loses to the best constant, so the units
are the training set's units and every claim here is about ordering. Results names the failure —
over-dispersion by a factor of {{calibration_fold_spread:.2f}} on the folding axis, the reverse on the
functional one — and shows that twenty measured variants fix it; what has not been shown is that twenty
variants of *any* protein would, since the recipe was measured on the one protein whose two energies are
both available in kcal/mol.

**The functional axis is the weaker of the two.** Leaving out each of the {{cv_folds}} paired training
proteins in turn, the folding axis points the right way on {{cv_gap_fold_positive}} of them and holds
across them at p = {{cv_gap_fold_p:.4f}}; the functional axis points the right way on
{{cv_gap_func_positive}} and does not, at p = {{cv_gap_func_p:.2f}}. Two of the folds with negative
separation are CCR5 and CXCR4, the two proteins supervised in part by conformation-dependent antibody
selections; excluding them on that ground leaves {{cv_folds_without_antibody}} folds, a mean functional
gap of {{cv_gap_func_mean_without_antibody:.3f}} and p = {{cv_gap_func_p_without_antibody:.3f}}. Both
numbers are reported because the exclusion is defensible but was not decided in advance. With
{{cv_folds}} proteins either test has little power. The same weakness shows in the specific cases: the
functional axis is not significant on CYP2C9, and on the chaperone list it works as a severity score
rather than as a mechanism detector.

**Two assumptions in the readout are untested here.** The first is two-state folding: a protein that
populates a partly folded intermediate, depends on an obligate partner, or must traffic to a membrane
does not have one folded fraction, and the readout attributes whatever that costs to whichever energy
the assay happens to see. Several of the paired training proteins are membrane receptors, so this is not
hypothetical. The second concerns the activity term. {{assay_arguable_dropped}} of the paired training
proteins are supervised in part by conformation-dependent antibody selections, which the readout treats
as activity assays although they report surface presentation as much as function, so for those proteins
the second energy partly absorbs something the first should carry. Refitting the readout without them
leaves the held-out results where they were ({{assay_significant_as_published}} of {{assay_tests}} KRAS
gaps significant as published, {{assay_significant_dropped}} without them), which is a robustness check
and not a validation of the assumption.

**Conformational switching is outside the model.** SHP099 binds SHP2's autoinhibited state and mutations
in that tunnel *activate* the protein, so a readout trained on loss of function is being asked the wrong
question there. A three-state readout of the kind Otwinowski fitted [@otwinowski2018] could represent it; this one cannot,
and allosteric sites are where the pre-listed hit rate is lowest.

**The splits control label leakage and not representation leakage.** Every residue enters the model
through ESM-2's representation, and ESM-2 [@lin2023] was pretrained on UniRef, which contains the test proteins'
sequences and in most cases their close homologues. No sequence-based predictor built on a pretrained
protein language model escapes this, including the published decompositions compared against here, but
it means the held-out numbers describe performance on a protein whose family the representation has
seen, which is the realistic case and not the hardest one.

---

## N1.15 Methods in full

### Measurements

Training uses four sources, each pinned to a release in `config/sources.toml` and fetched from the
publisher into object storage before use.

**Deep mutational scans.** The MaveDB bulk release of 25 June 2026 [@rubin2025] (Zenodo 20840937, CC0), which holds
{{mavedb_score_sets:,}} score sets. Of these, {{mavedb_human_current}} are human, current (not superseded) and
protein-coding with a UniProt mapping.

**Abundance scans of human domains.** The Domainome AbundancePCA experiment [@beltran2025], which
MaveDB distributes as {{domainome_sets}} current score sets covering {{domainome_proteins}} proteins,
is used as ordinary training data split by protein rather than held aside as a benchmark.

**Stability in kcal/mol.** The mega-scale folding stability dataset of Tsuboyama et al. [@tsuboyama2023] (Zenodo
7992926), using the train/validation/test split published with ThermoMPNN [@dieckhaus2024] so that results sit beside
theirs without re-running anything.

**Reference sequences and structures.** UniProt human reference proteome 2026_03 [@uniprot2025]; AlphaFold DB human
structures v4 [@varadi2022].

### Labels

Each score set is put on a common scale before use. A MaveDB set's variants are classified from the
HGVS protein description as synonymous, nonsense, missense or other; nonsense is tested before missense,
because "Ter" parses as an amino acid. Assay positions are mapped onto UniProt numbering by trying
three candidate mappings — the target sequence aligned to the reference, UniProt numbering directly, and
MaveDB's recorded offset — and keeping whichever makes the most reference residues agree with UniProt.
A set is used only if at least 95% of its located variants have the reference residue UniProt has there,
and only if it carries more than 50 missense variants.

The direction of a set — whether a high score means the protein still works — is taken from measurement,
never from a model. Sets with synonymous and nonsense variants are oriented by those anchors. Sets
without them are oriented against an anchored assay of the same protein over the variants the two share,
requiring at least 50 shared variants and a Spearman correlation of at least 0.2 in absolute value, and
are dropped if no anchored sibling exists. A tempting alternative — orienting a set by the skew of its
missense distribution, on the argument that a loss-of-function assay is a bulk of tolerated variants
with a tail of damaged ones — was tested against every anchored set, agrees with the anchors on only
{{skew_rule_agreement:.1%}} of them, and fails exactly where most variants are damaging; it is not used.

Which energies an assay can see is decided by what it measured, from the title: assays whose titles name
abundance, VAMP-seq, protein stability, cell-surface expression, surface localisation, trafficking or
membrane proximity see the folded fraction alone; the rest see folding and function together. The
description is not used for this decision, because a description names the detection mechanism and
misleads — "carboxylation activity of VKOR variants by substrate surface expression" is an activity
assay that matches an abundance word.

Score sets whose readout is not a loss of function of the protein itself are excluded by hand, with the
reason recorded: a predictor's output deposited beside real assays, score sets that merge an abundance
and an activity column, gain-of-function toxicity and oncogenic-transformation screens, no-selection
control arms, and antibody-epitope assays used in their own papers as surface-display controls.

### Splits

Proteins are held out whole, together with their relatives. Pairs are related when a local alignment
gives E < 1e-5, at least 30% identity and at least 50% coverage of the shorter sequence. Groups are
formed by greedy set cover — the longest remaining protein becomes a representative and takes every
protein related to *it*, rather than by single linkage, which chains multi-domain proteins into
unusable 200-member groups. Each group is assigned to the training or the test side by a hash of its
representative's accession, giving a 20% test share. The assignment is written to a seed file, is
append-only, and was opened once.

Nothing on the test side reaches training: counted over the proteins the fit actually sees rather
than over the contents of a file, {{test_proteins_in_training}} locked test proteins appear in them. A
test injects one and confirms the count rises, because a check that filters out the thing it looks for
cannot fail.

What that grouping guarantees is narrower than "every relative on one side". Set cover does not follow
chains: a protein related to a group's representative joins it, but two proteins can be relatives of
each other without sharing a representative. Measured against an independent MMseqs2 clustering [@steinegger2017] at the
same identity threshold, {{clusters_spanning_split}} clusters contain proteins from both sides, covering
{{test_proteins_with_a_training_relative}} of the {{test_proteins_total}} locked test proteins. We keep
the grouping because single linkage chains multi-domain proteins into unusable groups of hundreds, but
the guarantee is "no test protein's own group reaches training", not "no test protein has a relative
there". Of the proteins this paper's results rest on, KRAS clusters only with HRAS and CYP2C9 only with
CYP2C19 — both on the test side — G6PD and GLA with no split protein at all, and CRX with several
training proteins, which N1.3 treats in full: none of CRX's relatives is among the
proteins the fit sees, and refitting without them reproduces the result.

For the mega-scale stability data the published split is kept. Domains homologous to a locked test
protein are removed from its training and validation sides ({{decontaminated_removed}} of the
{{decontaminated_found}} found; the other four are on the mega-scale test side, where removing them
would change the benchmark rather than clean the training set).

The two models in this paper have separate training sets. The folding-stability model behind Table S11
is fitted on the published mega-scale training and validation domains and on nothing else, which is the
same material ThermoMPNN and SPURS [@li2026] are fitted on, so that row is comparable with theirs. The two-energy
model draws on the human corpus described above but is fitted on a small part of it, for the reason the
readout section gives. {{mega_test_related_to_training}} of the {{mega_test_domains}} mega-scale test
domains do have a relative in that human corpus — small domains of large signalling proteins, mostly —
but no result in this paper evaluates the two-energy model on a mega-scale domain, so the overlap does
not reach any number reported here.

### Features

Each residue is represented by ESM-2 650M's embedding [@lin2023] (1,280 dimensions) at a pinned Hugging Face
revision, read in half-overlapping windows of 1,022 residues with each residue taken from the window
where it is most central. Nine further features enter the model: relative solvent accessibility,
pLDDT, contact counts within 8 Å and 12 Å, half-sphere exposure up and down, and three quantities from
the same language model — the log-odds of the substitution against the wild type, the wild type's own
log-probability, and the position's entropy.

Inverting the readout on a library's own measured fitness, which the additivity section does, requires
that library's wild-type folding and functional energies; its scores carry no absolute anchor, so these
are assumed at 0.8 and 1.0 kcal/mol and the sensitivity is reported in Table S10.

### What the two energies are, and what they are not

Throughout, *folding energy* means the quantity the readout places in the folded-fraction term and
*functional energy* the quantity it places in the second term. The first is a free energy of folding in
the usual sense. The second is not a free energy of catalysis, and the name is a convenience: it absorbs
whatever makes a folded protein score worse in the activity assay used to supervise it, which depending
on the protein is substrate turnover, partner binding, localisation, or a growth rate downstream of all
three. Where a specific mechanism is meant we name the assay. A reader should take the second energy as
*the cost beyond folding, as this assay reads it*, with the units of that assay's training data.

### The two-energy model

A mutation changes two free energies. The network predicts both from one residue representation:
layer-normalised embedding and features pass through two hidden layers (512 then 128 units, ReLU,
dropout 0.2) into two linear heads of twenty outputs each, one per amino acid, giving ΔΔG_fold and
ΔΔG_func in kcal/mol.

What an assay reads is then a thermodynamic function of those energies rather than a free parameter.
Writing *f* for the folded fraction and *g* for the functional fraction of folded molecules, an
abundance assay reads *f*, an activity assay reads *f·g*, a kcal/mol measurement reads ΔΔG_fold itself,
and a stability score reads an affine function of it. Each protein carries a learned wild-type folding
stability and each dataset a learned wild-type functional energy together with a scale and an offset, so
a dataset's units are absorbed rather than assumed.

Activity rows do not move a variant's folding energy: the per-variant ΔΔG_fold head is detached for
them, so only assays that see folding alone decide it, and the functional energy is left to explain
whatever activity shows beyond that. The detach is on that head only — each protein's learned wild-type
folding stability still receives gradient from activity rows, because the folded fraction they read
depends on it. This is MoCHI's two-step fit [@faure2024] expressed as one network, with that one exception.

### Which rows the readout is fitted on

From an assay that sees only the product of the two energies, a low reading can mean "did not fold" or
"folded but inactive", and any split giving the same product fits equally well. The decomposition is
identifiable only for a protein measured **both** ways, so the label rows are restricted to such
proteins, alongside all kcal/mol rows. Identifiability comes from a *variant* measured both ways, not
merely from a protein with two assays attached, so a protein counts only when at least 500 of its
variants carry both readouts.

That rule is the criterion this paper defends, and it is not the criterion that produced the published
model. The model was fitted before the census existed, on the
{{paired_training_proteins_published}} proteins whose two assays had been ingested by then; the rule,
applied afterwards to the whole corpus, identifies {{paired_training_proteins}} on the training side. The
{{paired_training_proteins_published}} are a subset of the {{paired_training_proteins}} and all of them
meet the rule, but which {{paired_training_proteins_published}} they are is a matter of ingestion order
rather than of the criterion. The four the model does not use are compared with it directly in Results,
where adding them does not help, and no shipped fit implements the rule over all
{{paired_training_proteins}} — the cross-validation does, in two of its arms, and neither is the model
the rest of this paper uses.

The rows left after the restriction are the rows the model is trained on — not a separate readout layer
fitted over a network trained on everything, but the whole fit — so the published model sees
{{fitted_human_rows:,}} human measurements from {{paired_training_proteins_published}} proteins, which is
{{fitted_human_share:.1%}} of the {{corpus_human_rows:,}} human measurements on
{{corpus_human_proteins}} proteins the training table holds, together with all
{{mega_scale_rows:,}} mega-scale kcal/mol rows, for {{fitted_total_rows:,}} rows in all. Every
configuration compared in Results differs in exactly this way: they are different training sets, not
different output layers. Throughout this paper *readout* means the thermodynamic link function — which
energy each kind of assay is allowed to see — and never the set of rows or the output layer; where we
mean the rows we say so.

### Training

Weighted mean squared error on the readout's output. Every dataset weighs the same regardless of size,
each dataset's labels are divided by their own 2nd-to-98th-percentile spread so that scales do not
compete, and the kcal/mol rows take a fixed quarter of the loss. AdamW, learning rate 3e-4 for the
network and 3e-2 for the per-protein and per-dataset parameters (which are few and need larger steps),
weight decay 0.01 on the network only, batches of 4,096, four epochs, chosen on the mega-scale
validation domains. Three seeds are trained and their predictions averaged.

### Evaluation

Correlations are Spearman's throughout. Where the question is whether the matching energy tracks a
measurement better than the other energy, the gap between the two correlations is resampled over whole
**positions**, not mutations: the nineteen substitutions at one position share most of their effect, and
resampling mutations overstates significance. Two thousand resamples; the reported p is one-sided.

Comparisons across proteins use sign tests whose unit is the protein. Enrichment of annotated sites uses
Fisher's exact test with one row per position, over the pinned Swiss-Prot release; because that test
treats positions as independent when they are many proteins' worth, the comparisons in Results are also
run as within-protein permutations that keep each protein's class sizes and shuffle which positions
carry them, and as a jackknife over the annotated proteins (N1.6). A feature that
annotates a range of residues contributes every residue in it; keeping only the first position of each
range, as a naive parse does, discards a third of the human annotation and does so unevenly across site
types. Whether a drug's pocket ranks ahead of the rest of its protein is tested against every compact
patch of the same size in that protein — each residue seeds one patch, taking its nearest neighbours by
alpha-carbon distance — because a pocket's residues touch one another and a test that treats them as
independent positions is over-confident. The one-sided Mann–Whitney within the protein, which does treat
them that way, is reported beside it as what a conventional analysis would give. Agreement between
predicted and measured position classes is tested by permuting the predicted labels 10,000 times.

### The proteome atlas

Both energies were scored for every possible single substitution of every protein in the UniProt human
reference proteome: {{proteome_substitutions:,}} substitutions over {{proteome_positions:,}} positions
of {{atlas_proteins:,}} sequences. The features are the ones the model was trained on, with geometry
from the AlphaFold human proteome and log-odds from the same pinned language model, and the energies
come from the network body alone, which carries no per-protein parameter and so applies to a sequence
it has never seen. Structure features are read from the pinned residue table; the language model's
log-probabilities and residue vectors are computed per batch, on whichever accelerator is present.
Proteins are batched by residue budget and each batch is written as it finishes, so an interrupted run
resumes rather than restarts; the whole pass takes a few hours on one machine.

The enrichment in Results is measured on this atlas after removing every protein that contributed to
building the classes: the {{site_map_proteins}} of the site map, on which the quartile threshold was
chosen, the held-out benchmark proteins, and every protein behind a paired training assay
({{proteome_excluded}} in total). Position classes are formed exactly as in the site map, by averaging
each position's nineteen substitutions and taking the top quarter of each energy within the protein.
The annotations are the same pinned Swiss-Prot release under the same curation rule, metal-binding
residues excluded. Three statistics are reported per class: the pooled odds ratio, a percentile
interval over proteins resampled with replacement, and a p-value from the within-protein null. That
null holds each protein's class sizes and annotation count fixed, which makes the annotated count in a
class hypergeometric, so it is drawn from that distribution rather than by shuffling eleven million
labels; it is checked against the published permutation on the site map before being used here. The
control replaces the two energies with relative solvent accessibility and the language model's
log-odds [@tsishyn2025], and is run through the identical pipeline.

### Reproducibility

Every number in this paper is read from an artefact in the repository, produced from files pinned in
`config/sources.toml`, by a single registry that the manuscript is rendered through: the text holds named
placeholders, rendering fails if a name is missing, and a test fails if the text cites a number the
registry does not hold. That is weaker than re-deriving every number from raw input on every run, and the
difference is worth naming. Of the {{claims_total}} numbers in the registry, {{claims_computed}} are
recomputed from stored artefacts whenever the registry is rebuilt, {{claims_published}} are quoted from
other papers with the table they come from, and {{claims_notebook}} are parsed out of the recorded output
of a notebook that takes hours to run. Those last {{claims_notebook}} are reproducible by re-running that
notebook, but they are not re-derived by the test suite, and a reader auditing this paper should treat
them as the softest numbers in it. They are listed in Table S6 with their notebook and the line of output
each is read from. The repository strips a notebook's outputs when it is committed, so those lines are
also kept as text beside the registry, which reads them from there, so that these numbers too can be
rebuilt from the archived release.

The distinction between the two routes is softer than the words suggest. A *recomputed* number is one
layer of arithmetic over a Parquet file, and those files are written by the same scripts and notebooks;
what separates the {{claims_notebook}} is only that the last step is a pattern match over printed text
instead of a column of a table. Neither route re-derives anything from raw input on every run. What the
machinery guarantees is narrower and still worth having: the number in the text is the number in the
artefact, every time, and a number with no artefact behind it cannot be printed at all.

Two sources of drift were found and removed during this work: a live UniProt REST query, which returns
whatever is annotated on the day it runs — re-running it five weeks after the original analysis gave the
same position counts and a different enrichment — now replaced by the pinned Swiss-Prot release listed
above; and figures drawn from numbers typed by hand, now computed from the artefacts they describe.

---

## References

<!-- the reference list is written here by paper/references.py -->
