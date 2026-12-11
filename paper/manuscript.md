# Two free energies instead of one score: predicting what a mutation costs a protein's fold and its function

Peng Chen^1^, Lan Wang^2^, Shaopei Ye^3,\*^

^1^ Department of Otorhinolaryngology, The Second People's Hospital of Meishan, No. 288 Dongpo Avenue
South Section 4, Dongpo District, Meishan 620020, Sichuan Province, China

^2^ Department of Otorhinolaryngology Head and Neck Surgery, Chengdu Fifth People's Hospital, No. 33
Mashi Street, Wenjiang District, Chengdu 611130, Sichuan Province, China

^3^ Faculty of Biology, Universitat de Barcelona, Av. Diagonal 643, 08028 Barcelona, Spain

\* Corresponding author: Shaopei Ye, shaopeiye55@gmail.com

ORCID: Peng Chen 0009-0001-1105-6638; Shaopei Ye 0009-0006-3598-0469

---

## Abstract

Variant effect predictors return one number per substitution, which cannot say *which* part of a
protein a mutation broke. We predict two for proteins with no measurements of their own: the free
energy costs to folding and to function. A thermodynamic readout does it: an abundance assay reads
the folded fraction, an activity assay folding and function together, a kcal/mol measurement the
folding energy itself. Assays of
different kinds therefore train one model, with the split pinned by the measurements rather than
fitted freely. What makes it recoverable is proteins whose same variants are measured both ways. Trained on every protein the two are barely distinguishable (correlated
{{identifiability_all_correlation:.2f}} on a held-out protein, against {{measured_collinearity:.2f}}
for its measured energies); restricting the readout to paired proteins gives
{{identifiability_paired_correlation:.2f}} with the functional energy intact, where two standard
remedies fail. On held-out KRAS, whose seven free energies are in kcal/mol, the matching energy
tracks its own in all seven comparisons, {{kras_significant_of_seven:w}} significantly
under a position-level bootstrap, and wins all {{kras_fitness_tests:w}} tests on its raw fitness. On {{held_out_paired_proteins:w}} further held-out
proteins the folding axis holds in every case and the functional axis in
{{held_out_functional_significant:w}}, and the two energies lean opposite ways on the same protein,
which no single score can do. Scored over the whole human proteome, positions the functional energy
calls costly are enriched {{proteome_functional:.1f}}-fold for annotated functional residues across
{{proteome_proteins:,}} proteins that gave no label or threshold, against a burial-and-conservation
control's {{proteome_functional_control:.1f}}; co-crystal contacts are enriched
{{biolip_functional:.1f}}-fold, drug pockets beat compact patches of their own protein in
{{pockets_spatial_significant}} of {{pockets_spatial_tested}} cases, and an approved chaperone's
response list is ranked at {{gla_auroc_functional:.2f}} AUROC with nothing fitted. A census of
{{mavedb_score_sets:,}} public score sets finds {{paired_proteins_either_side}} human proteins
measured both ways and {{census_nonhuman_usable:w}} elsewhere, making the experiments rather than the
architecture the binding constraint.

---

## Introduction

Deep mutational scanning has made it routine to measure thousands of substitutions in one protein, and
a generation of predictors now turns a sequence into a per-variant score: a probability of
pathogenicity, a fitness, a stability change. These scores answer a question narrower than the one most projects ask. A score says *how bad*; it
does not say *what broke*.

A variant that destabilises a fold and a variant that leaves the fold
intact but removes a catalytic contact can have identical scores and call for opposite experiments. The
first might be rescued by a chaperone or a stabilising second mutation; the second will not be, and a
protein engineer needs to know which positions pay for structure and which for function. A single
number cannot distinguish them, and in the one place where both answers have been measured we show that
it does not.

Thermodynamics suggests the decomposition. A mutation changes the free energy of folding and, separately,
the free energy of the folded protein doing its job; what an experiment reads depends on which of the
two it is sensitive to. Abundance assays such as VAMP-seq and AbundancePCA count how much protein the
cell keeps, which depends on folding alone. Activity and binding assays require the
protein to be folded *and* working. This is the model behind MoCHI and ddPCA, which fit such energies to
one protein's own measurements, typically using double mutants to resolve them.

We ask a different question: can the two energies be *predicted* for a protein with no measurements at
all? That requires learning across proteins, and this paper makes four contributions towards it.

**A readout that lets incompatible assays train one model.** The model predicts two energies and
converts them into whatever a given experiment would have read, so abundance scans, activity assays and
kcal/mol stability measurements train a single predictor, each through the term it is sensitive to, and
the decomposition is a consequence of the readout rather than a separate objective.

**An identifiability result that says which experiments are needed.** An activity assay sees only the
product of the two quantities, so on its own it cannot separate them. We show the resulting degeneracy
is not a tuning problem — the two predicted energies come out as nearly the same number — that it is
resolved by fitting the readout on proteins measured *both* ways, and that neither a sparsity penalty
nor a larger training set substitutes for that.

**External validation that each energy tracks the measurement it should.** The decomposition is tested
on proteins the fit never saw: against free energies in kcal/mol, raw fitness, structural annotation
and co-crystal contacts, the pockets of marketed drugs, an approved drug's own response list, and the
other published decomposition on the measurements they share. The annotation test is then repeated where sample size stops being the limitation: both
energies for all {{proteome_substitutions:,}} possible substitutions of the human reference proteome,
with the enrichment measured on the {{proteome_proteins:,}} proteins that supplied no label, no
parameter and no threshold.

**A census of the experiments that make this possible.** Because the identifiability result makes
paired data the binding constraint, we surveyed the entire public corpus for it. The answer —
{{paired_proteins_either_side}} human proteins and {{census_nonhuman_usable:wno}} others — is a result
about the field rather than about this model, and part of what decides it sits in free-text methods
that no database query can reach.

---

## Results

### A thermodynamic readout lets assays of different kinds train one model

The model predicts two energies per substitution from a protein language model's residue representation
and structural features, and then converts them into whatever a given experiment would have read:
the folded fraction for an abundance assay, folded-and-functional for an activity assay, the folding
energy itself for a measurement already in kcal/mol (Fig. 1a). Each dataset carries its own learned
scale and offset, so assays on arbitrary units train together without being put on a common scale
(Methods).

The separation is therefore forced by the data rather than suggested by the architecture: an abundance
assay pins the folding energy, and whatever an activity assay shows beyond that is what the functional
energy has to explain.

### Proteins measured both ways are what make the split identifiable

Trained on every protein, the two predicted energies are not two: on held-out KRAS they correlate
{{identifiability_all_correlation:.2f}} with each other (Fig. 1b). Two standard remedies fail.
An L1 penalty on the functional energy appears to work — the correlation falls to
{{identifiability_l1_correlation:.2f}} — but it has bought that by deleting one of the two energies: the functional
energy's standard deviation falls to {{identifiability_l1_spread:.3f}} kcal/mol and its correlation with
measured binding to {{identifiability_l1_func_binding:.2f}}, so a separation statistic alone would have
called this the best configuration. Letting activity rows move the folding energy, which the fit otherwise prevents (Methods), leaves the
two energies correlated at {{identifiability_unpinned_correlation:.2f}}.

What works is restricting the readout's training to proteins measured *both* ways. The correlation
falls to {{identifiability_paired_correlation:.2f}} with the functional energy intact, and it is this
configuration — not the one with the lowest correlation — that predicts measured binding best
({{identifiability_paired_func_binding:.2f}} against {{identifiability_all_func_binding:.2f}} when every
protein is used). Holding out one paired training protein at a time, which owes nothing to the locked
test protein, gives the same answer: the two energies correlate {{cv_collinearity_published:.3f}} under
the readout as published and {{cv_collinearity_everything:.3f}} with every training protein admitted
(p = {{cv_collinearity_everything_p:.4f}} paired over the {{cv_folds}} proteins).

What the method needs is the same variants read both ways. Adding the
{{cv_abundance_only_proteins}} abundance-only proteins, which pin the folding energy and ought to be
safe, gives the most collinear configuration of that cross-validation
({{cv_collinearity_abundance_only:.3f}}). Supplementary Note 1 gives every configuration (Table S2) and
three things that bound the result: KRAS's *measured* folding and binding energies correlate at
{{measured_collinearity:.2f}}, so the restriction buys a move towards the right answer rather than an
arrival at it; collinearity also tracks how many proteins the readout sees, and ours sees the fewest, so with
{{cv_configurations:w}} configurations "least degenerate" and "least fitted" cannot be told apart; and a
simulation on energies that are known (Table S9) places the problem in fitting thin real data rather
than in the readout's structure. The choice barely changes what is called functionally costly: rescored
with {{added_paired_proteins:w}} more two-assay proteins admitted to the readout, the pocket proteins' positions
agree with the published ones at Spearman {{arm_rank_agreement:.3f}}.

### On held-out proteins, each energy tracks the measurement it should

KRAS is the strongest available test: it is held out together with its only close relative, and its
folding free energy and its binding free energies to six partners are available in kcal/mol, inferred
from double-mutant fitness by MoCHI under a thermodynamic model of the same family as the readout here.
Across all seven, the matching predicted energy correlates better with the measurement than the other
one does — the folding energy with measured folding ({{kras_folding_fold_energy:.3f}} against
{{kras_folding_func_energy:.3f}}), and the functional energy with each measured binding free energy
(median {{kras_binding_func_energy:.3f}} against {{kras_binding_fold_energy:.3f}}). Resampling whole
positions, {{kras_significant_of_seven:w}} of the seven gaps remain
significant and {{kras_significant_bonferroni:w}} survive a Bonferroni correction (Fig. 2a, Table S3).
The seven are six partners of one library plus its folding energy: a check that the result does not
depend on which partner is asked, not seven validations.

A second test carries no inferred quantity at all. Scored against the library's deposited *raw*
fitness, the matching energy wins {{kras_fitness_right_direction:w}} of {{kras_fitness_tests:w}} tests —
one for the abundance assay and one for what each binding assay shows beyond abundance — and wins
{{kras_fitness_significant:w}} of them significantly (Table S7), so the result does not depend on sharing
a model family with the thing it is scored against.

Three further held-out proteins are measured both ways without their energies being inferred: CYP2C9,
G6PD and CRX. Here the test is whether abundance follows the folding energy, and whether what activity
shows beyond abundance follows the functional one. The folding axis holds in all three; the functional
axis holds in CRX and G6PD and fails in CYP2C9 (Fig. 2b, Table S4). Each test asks whether an energy
beats the other one, which is coherence rather than accuracy, so the same panel carries a zero-shot
ESM-2 log-odds score. Our folding energy ranks abundance better than ESM-2 does on {{paired_folding_beats_esm2:w}} of
the {{paired_proteins_tested:w}} proteins and on KRAS as well, with
{{paired_folding_beats_esm2_significantly:w}} of those margins surviving the position-level test; our
functional energy is ahead of ESM-2 on {{paired_functional_beats_esm2:w}} of the three and behind it on
KRAS binding. The folding axis is therefore ahead of a free score and the functional axis is not.

The ordering transfers to a new protein and the absolute scale does not: read straight off in kcal/mol,
the predicted folding energies of KRAS lie a root-mean-square {{kras_calibration_rmse:.2f}} kcal/mol
from the diagonal, where the best constant scores {{kras_calibration_rmse_best_constant:.2f}} (Fig. 2d). The error is
specific enough to fix: the folding energies are over-dispersed, spread
{{calibration_fold_spread:.2f}} times wider than the measurements, and the functional energy is
under-dispersed. Twenty measured variants put both axes of a new protein on its own kcal/mol scale, the
folding energy at an error of {{calibration_cell_fold_affine_20:.2f}} kcal/mol against the best
constant's
{{calibration_cell_fold_constant_20:.2f}} (Table S12). A free ESM-2 score calibrated from the same
twenty lands in the same place, so the recipe is not a property of this decomposition; what two
energies add is two axes to calibrate.

### Two energies answer two questions; one score has one answer

The claim is not that these energies are more accurate than a good single predictor; it is that a single
predictor cannot be asked the question at all. Call a predictor's *preference* on a protein how much
better it tracks the folding measurement than the functional one. A single score has one preference per protein; a decomposition has two, and they can
differ. On KRAS ours are {{preference_folding_energy:+.3f}} for the folding energy and
{{preference_functional_energy:+.3f}} for the functional one — opposite directions — against ESM-2's
single preference of {{preference_esm2:+.3f}} and AlphaMissense's {{preference_alphamissense:+.3f}} on
the same substitutions. Across the {{preference_proteins:w}} held-out proteins where this can be measured
the two energies lean opposite ways on {{preference_opposite:w}}; on CYP2C9 they both lean towards
folding, and the two questions are told apart there by a margin rather than by a sign (Fig. 2c).

Two numbers that lean apart are, on their own, cheap: relative solvent accessibility and the language
model's positional entropy are untrained and lean apart further on KRAS than our energies do. The claim
has to be that each number tracks the measurement it is supposed to, and the two axes answer that
differently. On the folding axis the decomposition is clearly ahead: burial passes
{{trivial_pair_folding_passes:w}} of the three held-out tests where the folding energy passes all three.
On the functional axis it is not: untrained positional entropy passes
{{trivial_pair_functional_passes:w}} of the three tests where our functional energy passes two, and we are
ahead only on the median ({{paired_functional_median:.3f}} against
{{trivial_pair_functional_median:.3f}}), so the two are level at best. The functional energy's case is therefore that it is the term a thermodynamic
readout *defines*, with the units and the additivity that follow, rather than that it is the more
accurate number.

### The energies are additive, so the decomposition predicts combinations

Free energy is additive on its own scale; a fitness readout is not, because an assay saturates. The
first claim concerns the readout, not the network. On PSD95's PDZ3 domain, where one
variant library was measured both for abundance and for binding, each single mutant's two energies are
obtained by inverting the readout on its *measured* fitness, under assumed wild-type energies, and the
doubles are then
predicted by adding the two singles' energies and pushing the sums back out through the readout. That
reaches R² {{doubles_r2_abundance_energies:.3f}} on {{doubles_n_abundance:,}} held-out abundance doubles
and {{doubles_r2_binding_energies:.3f}} on {{doubles_n_binding:,}} binding ones, where summing the
measured single-mutant fitnesses directly gives {{doubles_r2_abundance_fitness:.3f}} and
{{doubles_r2_binding_fitness:.3f}}. What that establishes is narrower than the gap suggests: a
monotone link fitted on the data does at least as well, and on rank correlation, where no link matters,
the two routes are indistinguishable (Supplementary Note 1, Table S10). But the readout's link is
*pre-specified*, fixed by the physics before any double mutant is seen, where the alternative has to be
learned from double mutants of the protein in question. For a protein nobody has measured twice over,
that is the whole difference.

The second claim is about the model. On the published double-mutant benchmark of {{doubles_domains}}
held-out domains our summed singles reach {{doubles_ours_additive:.3f}} Spearman pooled over all
doubles, which is {{doubles_our_rank}}th of {{doubles_entries}} entries: behind SPURS'
{{spurs_doubles:.2f}} predicting doubles directly, MutateEverything's
{{mutate_everything_doubles:.2f}} and SPURS' {{spurs_doubles_additive:.2f}} summed, ahead of
ThermoMPNN's {{thermompnn_doubles_additive:.2f}} (Supplementary Fig. S1a). Without the
{{doubles_synonymous_share:.1%}} of benchmark rows whose second substitution is synonymous, our summed
singles reach {{doubles_ours_genuine:.3f}}.

### The functional energy finds residues the model was never trained on

Averaging each position's nineteen substitutions and taking the top quarter of each energy sorts every
position into structural, functional, both, or tolerant. Against Swiss-Prot's annotated active sites,
non-metal binding sites and other annotated residues, none of which the model sees, functionally costly
positions are enriched {{enrichment_functional:.2f}}-fold and positions costly on both axes
{{enrichment_both:.2f}}-fold, while structurally costly positions are *depleted* to
{{enrichment_structural:.2f}} and tolerant ones to {{enrichment_tolerant:.2f}} (Fig. 3a). A single score
cannot produce that pattern: with one ranking there is only one direction to move in, so two classes
cannot sit on opposite sides of 1.

The control is two scores that could. Classes built the same way from burial and a language model's
log-odds get the functional half and not the structural one, and with each
axis taken whole our functionally costly quartile is enriched {{axis_ours_functional:.2f}}-fold against
the conservation baseline's {{axis_trivial_functional:.2f}}. Our folding-costly quartile is enriched as
well ({{axis_ours_folding:.2f}}-fold against burial's {{axis_trivial_folding:.2f}}), so the depletion of
the structural class is a property of how the classes are defined, not evidence that the folding axis
is specifically structural. The same split holds against a denser and independent truth:
ligand, peptide and nucleic-acid contacts from co-crystal structures — {{biolip_contacts:,}} residues
across {{biolip_proteins}} proteins, metals excluded — are enriched {{biolip_functional:.2f}}-fold
among functionally costly positions and depleted among structural ({{biolip_structural:.2f}}) and
tolerant ones ({{biolip_tolerant:.2f}}) (Fig. 3b).

Those enrichments are statements about {{site_map_proteins}} proteins, and the quartile that defines a
costly position was chosen while looking at them. Scoring both energies for every possible substitution
of the human reference proteome, {{proteome_substitutions:,}} in all, makes the harder version of the
test available. Removing every protein that contributed a label, a parameter or a threshold
({{proteome_excluded}} of them) leaves {{proteome_proteins:,}} proteins and
{{proteome_held_out_positions:,}} positions on which nothing was fitted or chosen. The pattern is the
same, and three of its four classes are sharper: the functionally costly class
is enriched {{proteome_functional:.2f}}-fold for annotated active and binding sites
({{proteome_functional_low:.2f}} to {{proteome_functional_high:.2f}}, bootstrapped over proteins), the
mixed class {{proteome_mixed:.2f}}-fold, and the structural and tolerant classes are depleted to
{{proteome_structural:.2f}} and {{proteome_tolerant:.2f}}, every class at the floor of a within-protein
null (p = {{proteome_p:.4f}}). The control built from burial and log-odds reaches
{{proteome_functional_control:.2f}} on the functional class and depletes the structural one only to
{{proteome_structural_control:.2f}}, and in none of the four classes does its interval overlap ours
(Table S13). This is the one result in the paper whose sample size is not a limitation.

It holds, less strongly, for the pockets that marketed drugs occupy. A pocket's residues touch one
another, so the null that respects it draws compact patches of the same size from the same protein.
Against it, {{pockets_spatial_significant}} of the {{pockets_spatial_tested}} pockets listed before
the analysis remain significant — all of them active-site pockets except MEK1's allosteric one —
where a conventional residue-level test would have called {{pockets_spatial_as_published}} significant
(Fig. 3c, d; Table S8). Allosteric pockets are where the method is weakest (Limitations).

### Ranking the variants an approved chaperone rescues

Migalastat is an approved pharmacological chaperone for Fabry disease, and the variants of
α-galactosidase A that respond to it were measured in a cell assay. The protein is
absent from every split and unrelated to any training protein. Ranking its
{{gla_labelled_substitutions}} labelled substitutions ({{gla_rescued}} of them rescued) by the
functional energy alone, with nothing fitted, separates responders at an AUROC of
{{gla_auroc_functional:.3f}}, against {{gla_auroc_esm2:.3f}} for a zero-shot language model,
{{gla_auroc_baseline:.3f}} for a zero-parameter baseline (burial × language-model log-odds) and {{gla_auroc_folding:.3f}} for our own
folding energy (Fig. 4). On the same position-level resamples the functional energy beats the baseline
(gap {{gla_gap_over_baseline:.3f}}, p = {{gla_gap_baseline_p:.3f}}) and our own folding energy (gap
{{gla_gap_over_folding:.3f}}, p = {{gla_gap_folding_p:.3f}}); its lead over the language model
({{gla_gap_over_esm2:.3f}}, p = {{gla_gap_p:.3f}}) is not significant.

What this ranking is *not* is a demonstration that the decomposition identified the mechanism.
Migalastat works by stabilising the fold, so the axis that should separate responders is the folding
one, and our folding energy is the worst of the four scores tested. Rescued variants are milder on every
axis at once — folding energy {{gla_fold_energy_rescued:.2f}} against
{{gla_fold_energy_not_rescued:.2f}} kcal/mol, functional energy {{gla_func_energy_rescued:.2f}} against
{{gla_func_energy_not_rescued:.2f}}, and more solvent-exposed ({{gla_rsa_rescued:.2f}} against
{{gla_rsa_not_rescued:.2f}}) — and the contrast between the two energies, the only quantity that
isolates mechanism rather than severity, separates responders at an AUROC of
{{gla_mechanism_contrast_auroc:.2f}}: chance.

### A census of the paired experiments that exist

Since identifiability rests on proteins measured both ways, we counted them. Of
{{mavedb_score_sets:,}} score sets in the public MaveDB release, {{mavedb_human_current}} are human,
current and protein-coding, and {{paired_proteins_either_side}} proteins carry at least 500 variants
under *both* readouts once curation on what each assay actually measured is applied (Table S1) —
{{paired_training_proteins}} of them on the training side, the rest the held-out proteins tested above
(Fig. 5a, b). Over the whole release one correction is needed that the human part never meets: {{census_proteolysis_share:.0%}} of current
protein-coding sets are proteolysis assays, which measure folding but, with no abundance word in their
titles, are read as activity assays, and so manufacture identifiable proteins out of two readings of
one energy. Counted correctly the whole corpus
offers {{census_nonhuman_paired:w}} non-human candidate, {{census_nonhuman_name}}, and it fails on its
deposit rather than on its size, for reasons that sit in free-text methods rather than in any field a
query can reach: the deposited scores are raw pipeline output the depositors say is superseded, and the
activity arm needs a second deposited set before it can be read as activity. So the corpus supplies
{{census_nonhuman_usable:wno}} usable non-human proteins. The candidate's folding arm needs no second set, and on it the transfer is
clean: over {{plpro_mutations:,}} variants of a viral protease
with no human relative, abundance follows the folding energy at
{{plpro_fold_right:.2f}} against the functional energy's {{plpro_fold_wrong:.2f}} and ESM-2's
{{plpro_fold_esm2:.2f}}.

The paired proteins that exist and are unused do not help. The published model uses
{{paired_training_proteins_published}} of the {{paired_training_proteins}} on the training side;
adding the other four moves the separation on a held-out protein from {{cv_published_separation:.3f}} to
{{cv_separation_qualifying:.3f}}, which is not a significant change
(p = {{cv_separation_qualifying_p:.2f}}), and of the {{cv_configurations:w}} readout configurations
compared by holding out one training protein at a time, none differs from any other on the functional
axis (Fig. 5c). The experiment that makes the decomposition identifiable — one library measured for
both abundance and activity — has been done for
{{paired_proteins_either_side}} human proteins, {{paired_training_proteins}} of them where a model could
train on it. The constraint on this class of method is the experiments, not the architecture.

### Head-to-head with the other published decomposition

Several methods separate stability from function — Cagiada et al., FunC-ESMs, DETANGO, and Otwinowski's
three-state model, the direct ancestor of the readout used here. Another, Galpern et al., publishes
precomputed per-variant values for a set of cancer genes, five of which are locked test proteins here,
giving {{galpern_measurements}} measurements on {{galpern_proteins}} proteins (Table S5); their paper
does not run this test, so the comparison is new. On the {{galpern_folding_measurements:w}} measurements
that see folding alone
the two methods are comparable — we are closer on {{galpern_folding_wins:w}} of them. On the activity and
binding measurements our functional energy is closer in {{galpern_functional_wins:w}} of
{{galpern_functional_measurements:w}}, with a median correlation of {{galpern_functional_ours:.3f}}
against {{galpern_functional_theirs:.3f}} for their second term, whose per-protein medians never exceed
{{galpern_their_dark_max:.2f}} (Supplementary Fig. S2); with the protein as the unit all
{{galpern_functional_proteins:w}} go our way, a sign test p of {{galpern_functional_protein_p}}.

Two comparisons temper that. Their second term is a residual, not meant to be read on its own, and
against their *combined* prediction the median is {{galpern_functional_ours:.3f}} to
{{galpern_total_functional:.3f}}, with ours closer on {{galpern_total_wins:w}} of
{{galpern_functional_measurements:w}}: a draw. And a single ESM-2 log-odds score reaches a median
{{galpern_esm2_functional:.3f}} and is ahead of our functional energy on {{galpern_esm2_ahead:w}} of
them. The claim that survives is specific: their second term cannot be read alone where ours can, and
on accuracy the three are close.

---

## Figures

**Figure 1 · The readout, and why paired measurements are needed.** (a) What each kind of assay sees:
an abundance assay reads the folded fraction, an activity assay reads folded-and-functional, and a
kcal/mol measurement reads the folding energy itself. (b) Trained on every protein the two predicted
energies are not separated; restricting the readout to proteins measured both ways separates them, while
two standard remedies do not.

**Figure 2 · The decomposition on proteins the model never saw.** (a) KRAS's seven measured free
energies against both predicted energies and against a zero-shot ESM-2 score, with the gap between the
two energies and its position-level bootstrap. (b) Every held-out protein measured both ways, folding
axis and functional axis. (c) How differently each predictor answers "is the fold broken" and "is the
binding broken". (d) Predicted against measured folding energy on KRAS, in kcal/mol, with the diagonal
dashed: the ordering transfers, the absolute scale does not.

**Figure 3 · The position classes against annotations the model was not trained on.** (a) Enrichment
for Swiss-Prot active and binding sites; above 1 is enrichment, below 1 depletion. (b) The same classes
against ligand, peptide and nucleic-acid contacts from co-crystal structures, which are denser and
independently derived. (c) Active-site and (d) allosteric pockets of marketed drugs, each ranked within
its own protein by functional cost, where 0.5 is random. A filled mark is a pocket that beats its own
protein's compact patches at p < 0.05, uncorrected; pockets added after the analysis was run are drawn
in italics, never filled and never counted in the panel titles.

**Figure 4 · Which variants a pharmacological chaperone rescues.** (a) Ranking α-galactosidase A's
labelled substitutions by each score, nothing fitted, with 95% bootstrap intervals over whole positions.
The intervals overlap, so each comparison is made on the same resampled variants for both scores; that
paired difference is printed under the axis. (b) The two predicted energies of the variants the drug
rescues against those it does not, with each group's median marked.

**Figure 5 · How much paired data exists.** (a) What survives from the public corpus, step by step.
(b) Variants carrying both readouts, per candidate protein, against the threshold identifiability
requires — counted from the model's own label tables, which is why PTEN appears here although the survey
in (a) cannot see its activity assay. (c) The {{cv_configurations:w}} readout configurations, each scored
by holding out one paired training protein at a time. Two quantities per configuration: how correlated
the two predicted energies are on the held-out protein, where low is good, and the separation they
achieve there, where high is good. The separation barely distinguishes the configurations; the
correlation distinguishes them cleanly, and the configuration the model uses has the lowest.

**Supplementary Figure S1 · Additivity.** (a) The published double-mutant benchmark, with the ceiling's
row support marked. (b) On one library measured both ways: each single mutant's two energies, obtained
by inverting the readout on its own measured fitness, summed and pushed back through the readout,
against the same doubles predicted by summing the measured fitnesses directly. This panel tests the
readout's functional form, not the network.

**Supplementary Figure S2 · Both decompositions on every measurement they share.** Thirteen
measurements on five proteins. Folding rows compare the two methods' folding terms; activity and
binding rows compare their second terms, which is where they diverge.

---

## Discussion

What this work adds is not a more accurate score but an output that can be *asked which mechanism is
broken*, for a protein nobody has measured, together with the conditions under which that output is
recoverable at all.

The readout is the part that generalises beyond this model: writing down what each kind of experiment
can see, and converting predicted energies into that, turns incompatible assays into training data for
one predictor, and any predictor with a residue representation could be fitted through it.

The identifiability result is the part that says what to measure. An activity assay alone fixes only the
product of the two energies, and the consequence in practice is not a wide posterior but a collapse: the
two predicted energies come out as nearly the same number, a sparsity penalty hides the collapse by
deleting one of them, and proteins with two assays attached do not help unless the same variants carry
both. That turns a modelling question into an experimental specification, and the census makes the next
step concrete: the missing experiments are not more deep mutational scans but activity assays on
proteins whose abundance has already been mapped, as ddPCA does both at once. A dozen of those on
unrelated proteins would do more for this method than any amount of architecture.

The validation is broad rather than deep, by design. No one test is decisive and they fail in different
ways, which is why they are reported together.

### Limitations

Supplementary Note 1 sets out each of these in full.

**Accuracy is not where the contribution lies.** On folding stability the model is behind the
specialised architectures it can be benchmarked against (Table S11), and on the functional axis a free
zero-shot language-model score is level with ours or ahead of it.

**The absolute scale does not transfer without calibration.** The units are the training set's units
and every claim here is about ordering. Twenty measured variants fix the scale on KRAS, the one protein
with both energies in kcal/mol; that they would on any protein has not been shown.

**The functional axis is the weaker of the two.** Leaving out each of the {{cv_folds}} paired training
proteins in turn, the folding axis holds across them (p = {{cv_gap_fold_p:.4f}}) and the functional
axis does not (p = {{cv_gap_func_p:.2f}}), though with {{cv_folds}} proteins either test has little
power. The same weakness shows on CYP2C9, where the functional axis is not significant, and on the
chaperone list, where it works as a severity score rather than as a mechanism detector.

**Two assumptions in the readout are untested here.** Two-state folding does not hold for a protein
with a folding intermediate, an obligate partner or a membrane to reach, and several of the paired
training proteins are membrane receptors. And conformation-dependent antibody selections, which report
surface presentation as much as function, supervise {{assay_arguable_dropped:w}} of the paired training
proteins in part; refitting without them leaves the held-out results where they were, which is a
robustness check and not a validation.

**Conformational switching is outside the model.** Mutations in SHP2's allosteric tunnel *activate* the
protein, so a readout trained on loss of function is being asked the wrong question there; a
three-state readout could represent it and this one cannot.

**The splits control label leakage and not representation leakage.** ESM-2 was pretrained on sequences
that include the test proteins and most of their homologues, as for every predictor built on a
pretrained language model, so the held-out numbers describe a protein whose family the representation
has seen.

---

## Methods

The full Methods are in Supplementary Note 1; this section summarises them.

### Data and labels

Training uses the MaveDB bulk release of 25 June 2026 (Zenodo 20840937), {{mavedb_score_sets:,}} score
sets of which {{mavedb_human_current}} are human, current and protein-coding, including the Domainome
AbundancePCA scans ({{domainome_sets}} score sets covering {{domainome_proteins}} proteins). Stability
in kcal/mol comes from the mega-scale dataset of Tsuboyama et al. (Zenodo 7992926) under the split
published with ThermoMPNN. Sequences are the UniProt human reference proteome 2026_03 and structures
AlphaFold DB v4, each pinned to a release in `config/sources.toml`.

A score set is used when at least 95% of its located variants carry the residue UniProt has at that
position and it holds more than 50 missense variants. Its direction — whether a high score means the
protein still works — is taken from measurement, never from a model: from its own synonymous and
nonsense variants, or from an anchored assay of the same protein. Which
energies an assay can see is decided by what it measured, read from its title: assays of abundance, stability, surface
expression or trafficking see the folded fraction alone, and the rest see folding and function
together. Score sets whose readout is not a loss of function of the protein itself are excluded by
hand, with the reason recorded (Table S1).

### Splits

Proteins are held out whole, together with their relatives: pairs are related when a local alignment
gives E < 1e-5, at least 30% identity and at least 50% coverage of the shorter sequence, groups are
formed by greedy set cover, and each group is assigned by a hash of its representative's accession,
giving a 20% test share. The fit sees {{test_proteins_in_training:wno}} locked test proteins. Set
cover does not follow chains, so the guarantee is that no test protein's own group reaches training,
not that no test protein has a relative there. Supplementary Note 1 measures the difference against an
independent clustering; of the held-out proteins the results rest on only CRX has relatives on the training
side, and none of them is among the proteins the fit sees. The mega-scale data keep their published
split, minus the training and validation domains homologous to a locked test protein.

### Model and readout

Each residue is represented by ESM-2 650M's embedding and nine further features: relative solvent
accessibility, pLDDT, contact counts within 8 Å and 12 Å, half-sphere exposure up and down, and the
language model's log-odds for the substitution, wild-type log-probability and positional entropy. Two
hidden layers (512 then 128 units) feed two linear heads of twenty outputs each,
giving ΔΔG_fold and ΔΔG_func in kcal/mol.

Writing *f* for the folded fraction and *g* for the functional fraction of folded molecules, an abundance assay
reads *f*, an activity assay reads *f·g*, a kcal/mol measurement reads ΔΔG_fold itself, and a stability
score reads an affine function of it. Each protein carries a learned wild-type folding stability and
each dataset a learned wild-type functional energy with a scale and an offset. The per-variant ΔΔG_fold head is detached for activity rows, so only
assays that see folding alone decide it, while each protein's wild-type stability still receives
gradient from activity rows; with that one exception this is MoCHI's two-step fit expressed as one network.

*Functional energy* is a convenience: the second term is not a free energy of catalysis but whatever
makes a folded protein score worse in the activity assay that supervises it — turnover, binding,
localisation or growth — and should be read as the cost beyond folding, as that assay reads it.

### Training rows and fitting

An assay that sees only the product of the two energies cannot separate them, so the label rows are
restricted to proteins with at least 500 variants measured
*both* ways, alongside all kcal/mol rows. The published model was fitted before the census existed, on
the {{paired_training_proteins_published}} such proteins ingested by then, a subset of the
{{paired_training_proteins}} the rule identifies on the training side: {{fitted_human_rows:,}} human
measurements, {{fitted_human_share:.1%}} of those the training table holds, together with
{{mega_scale_rows:,}} mega-scale rows. Every configuration compared in Results is a different training
set. The loss is weighted mean squared error on the readout's output,
with every dataset weighted equally and the kcal/mol rows taking a fixed quarter (three seeds averaged).

### Evaluation

Correlations are Spearman's throughout. Where the question is whether the matching energy tracks a
measurement better than the other energy, the gap between the two correlations is resampled over whole
positions, not mutations, because the nineteen substitutions at one position share most of their
effect; two thousand resamples, one-sided p. Enrichment of annotated sites uses Fisher's exact test
over positions, checked by within-protein permutations that keep each protein's class sizes and by a
jackknife over the annotated proteins; metal-binding residues are excluded.

For the proteome-wide test both energies come from the network body alone, which carries no
per-protein parameter and so applies to a sequence it has never seen. Position classes are the top
quarter of each energy within a protein, as in Results, formed on every protein except the
{{proteome_excluded}} that contributed a label, a parameter or a threshold, and each is reported with a
pooled odds ratio, a percentile interval over resampled proteins and a p-value from the within-protein
null.

### Reproducibility

Every number in this paper is read from a stored artefact by a registry that the manuscript is rendered
through, and a test fails if the text cites a number the registry does not hold. Of its
{{claims_total}} numbers, {{claims_computed}} are recomputed from stored artefacts, {{claims_published}}
are quoted from other papers, and {{claims_notebook}} are parsed from a notebook's recorded output and
are the softest numbers here (Table S6).

---

## Supplementary material

Supplementary Note 1 holds the detailed version of every analysis the Results summarises: the
arm-by-arm account of the identifiability comparison and the simulation behind it, the independence and
calibration of the KRAS measurements, CRX and the homology split, the untrained control for two numbers
leaning apart, the link function and the benchmark rows behind additivity, the control analyses behind
the annotation enrichment and its thresholds, the pocket tallies under conventional tests, the census's
threshold sweep, blind spots and deposit conditions, the folding-stability benchmark (Table S11), and how many measured
variants put a new protein's two energies on its own kcal/mol scale (Table S12), and the annotation
enrichment on every human protein that contributed nothing to building the classes (Table S13). Its
last four sections give in full what this article condenses: the chaperone analysis, the comparison with
the other published decomposition, the Limitations and the Methods.

| | |
|---|---|
| Table S1 | Every score set the census excluded, with the reason it was excluded |
| Table S2 | Leave-one-protein-out comparison of every readout configuration tried |
| Table S3 | KRAS: all seven measured free energies against both predicted energies |
| Table S4 | The held-out proteins measured both ways, both axes |
| Table S5 | Both decompositions on every protein and measurement they share |
| Table S6 | The numbers parsed from a notebook's output rather than re-derived by the tests |
| Table S7 | KRAS against its own raw fitness, with no inferred energies in the comparison |
| Table S8 | Each drug pocket against compact patches of the same size in the same protein |
| Table S9 | Recovering two energies that are known, by how many proteins are measured both ways |
| Table S10 | The additivity panel against the wild-type stability it assumes |
| Table S11 | Folding stability in kcal/mol, on the published mega-scale split |
| Table S12 | How many measured variants a per-protein kcal/mol calibration needs |
| Table S13 | Annotation enrichment on the held-out proteome, against the burial and language-model control |
| Figure S1 | Additivity: the published double-mutant benchmark, and energies against fitness |
| Figure S2 | Both decompositions on all thirteen measurements they share |

---

## References

Each entry below is the source this work actually used, recorded with the release or identifier the
pipeline pins. Page or table numbers are given where a specific value was taken from a specific place.

1. **Tsuboyama, K. et al.** Mega-scale experimental analysis of protein folding stability in biology and
   design. *Nature* (2023). Data: Zenodo 7992926. — the kcal/mol training and benchmark set.
2. **Dieckhaus, H. et al.** Transfer learning to leverage larger datasets for improved prediction of
   protein stability changes. *PNAS* **121**(6):e2314853121 (2024). — ThermoMPNN; its published split is
   reused here. Table S11 quotes its pooled Spearman and its RMSE from this paper's own Table 1, and
   its median-per-domain figure from SPURS, which re-ran it; the two sources are mixed because neither
   paper reports all three.
3. **Li, Y. & Luo, Y.** SPURS. *Nature Communications* **17**:891 (2025), Supplementary Tables 1 and 4.
   — the stronger stability predictor, and the double-mutant benchmark.
4. **Faure, A. J. et al.** Mapping the energetic and allosteric landscapes of protein binding domains.
   *Nature* **604**:175 (2022). GEO GSE184042, SRA PRJNA762874. — ddPCA, and the PSD95 PDZ3 library
   measured both ways.
5. **Faure, A. J. & Lehner, B.** MoCHI: neural networks to fit interpretable models and quantify
   energies, energetic couplings, epistasis and allostery from deep mutational scanning data.
   *Genome Biology* (2024). doi:10.1186/s13059-024-03444-y. — the within-protein version of this
   thermodynamic model.
6. **Weng, C. et al.** The energetic and allosteric landscape for KRAS inhibition. *Nature* (2024).
   MaveDB urn:mavedb:00000115. — the measured folding and binding free energies this paper is tested on.
7. **Beltran, A. et al.** Site-saturation mutagenesis of 500 human protein domains. *Nature* **637**:885
   (2025). — the domainome abundance data.
8. **Cheng, J. et al.** Accurate proteome-wide missense variant effect prediction with AlphaMissense.
   *Science* **381**:eadg7492 (2023). Scores: Zenodo 8360242, CC BY-NC-SA 4.0. — the single-score
   comparison.
9. **Galpern, E. A. et al.** (2026). bioRxiv 2026.07.30.741764; energies on Zenodo
   10.5281/zenodo.21241135. — the other published decomposition.
10. **Benjamin, E. R. et al.** The validation of pharmacogenetics for the identification of Fabry
    patients to be treated with migalastat. *Genetics in Medicine* (2017; published online 2016).
    — the amenability list and the GLP HEK assay behind it.
11. **Tsishyn, M. et al.** Residue conservation and solvent accessibility are (almost) all you need for
    predicting mutational effects in proteins. bioRxiv 2025.02.03.636212. — the zero-parameter baseline
    whose form is reused with a language model in place of the alignment.
12. **Lin, Z. et al.** Evolutionary-scale prediction of atomic-level protein structure with a language
    model. *Science* (2023). — ESM-2; the 650M model at a pinned revision supplies the residue
    representation.
13. **MaveDB.** Bulk release of 25 June 2026, Zenodo 20840937, CC0. — the corpus surveyed here.
14. **ProteinGym.** v1.3 reference tables and assays. — the activity assays added in one configuration.
15. **AlphaFold Protein Structure Database**, human proteome v4. — the structures behind the geometric
    features.
16. **BioLiP.** Ligand–protein binding database. — the contact residues used as independent annotation.
17. **Cagiada, M. et al.** Predicting functionally important residues from sequence and structure.
    *Nature Communications* **14**:4175 (2023). doi:10.1038/s41467-023-39909-0. — a trained two-axis
    classifier over an evolutionary score and a Rosetta stability term; weights are public.
18. **Cagiada, M., Jonsson, N. et al.** FunC-ESMs. *eLife* Reviewed Preprint,
    doi:10.7554/eLife.108160.1 (2025). — the same split with two fixed thresholds over two language
    models and no training.
19. **DETANGO.** bioRxiv 2026.02.03.703560. — decomposes language-model representations into stability
    and function components, validated on overlapping data.
20. **Otwinowski, J.** Biophysical inference of epistasis and the effects of mutations on protein
    stability and function. *Molecular Biology and Evolution* **35**(10):2345–2354 (2018).
    doi:10.1093/molbev/msy141. — the three-state readout this work's two-state form specialises, and
    the measurement-floor effect re-derived here.

*(Volume, page and year fields marked incomplete above should be completed against the publisher record
before submission; each entry is pinned in `config/sources.toml` by release, DOI or accession.)*

---

## Data and code availability

Every input is public. Those that are released in versions are pinned in `config/sources.toml` and
fetched by the repository's own ingestion step: MaveDB's bulk release, ProteinGym, the Tsuboyama
mega-scale stability set with the split published for ThermoMPNN, the AlphaFold human proteome, the
UniProt reference proteome with its Swiss-Prot annotations, ESM-2 650M at a fixed Hugging Face revision,
AlphaMissense's predictions and the supplementary energies of Galpern et al. Three are read where their
publishers keep them, by the notebooks and scripts that use them: BioLiP, which is updated weekly and
carries no version, the Protein Data Bank entries listed with the drug pockets, and the migalastat
amenability table of Benjamin et al. No input is redistributed here.

Every figure, table and number in the manuscript is produced from an intermediate artefact on disk, and
those artefacts — the per-variant predictions, the per-fold cross-validation results, the per-pocket
ranks, the orientation and exclusion tables, the survey's score-set listing — are the layer a reader
needs in order to check a figure without a GPU or a week of compute. They are archived with the code
rather than regenerated on trust: the {{archive_files}} files that rendering the manuscript and
building its figures and tables actually open, {{archive_megabytes:.0f}} MB of which
{{archive_parquet_megabytes:.0f}} MB is Parquet, listed in `paper/artefacts.txt` and deposited at
the release DOI below. The archive is also what fixes the one input that carries no version: the tables
derived from BioLiP in it are the ones the figures were drawn from. One table a build opens is left out,
the AlphaMissense scores for KRAS, because those predictions are distributed under a non-commercial
licence; it is extracted from the pinned release instead.

The code is at https://github.com/pipi0616/qafi-ml-platform under the MIT licence, and the release this manuscript was
produced from, with those artefacts at the paths the scripts read them from, is archived on
Zenodo as release v1.0.0, https://doi.org/10.5281/zenodo.25086471.

The manuscript itself is in the repository as a template whose numbers are placeholders, with the script
that fills them from the registry. Rendering it is the fastest way to check that a number in the text is
the number in the artefact, and it fails rather than guessing if an artefact is missing.

## Acknowledgements

This work rests on public deep mutational scanning data, and we thank the groups who deposited
it and the curators of MaveDB, ProteinGym, Swiss-Prot and BioLiP for making it usable; each
release is cited with the identifier the work actually used.
