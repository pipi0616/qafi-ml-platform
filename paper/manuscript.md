# Two free energies instead of one score: predicting what a mutation costs a protein's fold and its function

Shaopei Ye^1,†^, Lan Wang^2,†^, Peng Chen^3,\*^

^1^ Universitat de Barcelona, Barcelona, Spain

^2^ Department of Otorhinolaryngology Head and Neck Surgery, Chengdu Fifth People's Hospital, Chengdu,
Sichuan, China

^3^ Department of Otorhinolaryngology, The Second People's Hospital of Meishan, No. 288 Dongpo Avenue
South Section 4, Dongpo District, Meishan 620020, Sichuan Province, China

† These authors contributed equally to this work.

\* Corresponding author: Peng Chen, cpeng960@gmail.com

ORCID: Shaopei Ye 0009-0006-3598-0469; Peng Chen 0009-0001-1105-6638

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
tracks its own in all seven comparisons, {{kras_significant_of_seven}} significantly
under a position-level bootstrap, and wins all {{kras_fitness_tests}} tests on its raw fitness. On {{held_out_paired_proteins}} further held-out
proteins the folding axis holds in every case and the functional axis in
{{held_out_functional_significant}}, and the two energies lean opposite ways on the same protein,
which no single score can do. Scored over the whole human proteome, positions the functional energy
calls costly are enriched {{proteome_functional:.1f}}-fold for annotated functional residues across
{{proteome_proteins:,}} proteins that gave no label or threshold, against a burial-and-conservation
control's {{proteome_functional_control:.1f}}; co-crystal contacts are enriched
{{biolip_functional:.1f}}-fold, drug pockets beat compact patches of their own protein in
{{pockets_spatial_significant}} of {{pockets_spatial_tested}} cases, and an approved chaperone's
response list is ranked at {{gla_auroc_functional:.2f}} AUROC with nothing fitted. A census of
{{mavedb_score_sets:,}} public score sets finds {{paired_proteins_either_side}} human proteins
measured both ways and {{census_nonhuman_usable}} elsewhere, making the experiments rather than the
architecture the binding constraint.

---

## Introduction

Deep mutational scanning has made it routine to measure thousands of substitutions in one protein, and
a generation of predictors now turns a sequence into a per-variant score: a probability of
pathogenicity, a fitness, a stability change. These scores are useful and they are improving. They also
answer a question that is narrower than the one most projects ask. A score says *how bad*; it does not
say *what broke*.

The distinction is not academic. A variant that destabilises a fold and a variant that leaves the fold
intact but removes a catalytic contact can have identical scores and call for opposite experiments. The
first might be rescued by a chaperone or a stabilising second mutation; the second will not be. A
protein engineer stacking mutations needs to know which positions pay for structure and which pay for
the function being engineered. A single number cannot distinguish them, and in the one place where both
answers have been measured we show that it does not.

Thermodynamics suggests the decomposition. A mutation changes the free energy of folding and, separately,
the free energy of the folded protein doing its job; what an experiment reads depends on which of the
two it is sensitive to. Abundance assays — VAMP-seq, AbundancePCA, surface-display measurements — count
how much protein the cell keeps, which depends on folding alone. Activity and binding assays require the
protein to be folded *and* working. This is the model behind MoCHI and ddPCA, which fit such energies to
one protein's own measurements, typically using double mutants to resolve them.

We ask a different question: can the two energies be *predicted* for a protein with no measurements at
all? That requires learning across proteins, and this paper makes four contributions towards it.

**A readout that lets incompatible assays train one model.** Instead of putting every experiment on a
common scale by hand, the model predicts two energies and then converts them into whatever a given
experiment would have read. Abundance scans in arbitrary units, growth-rate activity assays and
kcal/mol stability measurements therefore train a single shared predictor, each through the term it is
sensitive to, and the decomposition is a consequence of the readout rather than a separate objective.

**An identifiability result that says which experiments are needed.** An activity assay sees only the
product of the two quantities, so on its own it cannot separate them: any split giving the same product
fits equally well. We show the resulting degeneracy is not a tuning problem — the two predicted energies
come out as nearly the same number — that it is resolved by fitting the readout on proteins measured
*both* ways, and that neither a sparsity penalty nor a larger training set substitutes for that. The
same result says what a protein has to be measured for before it can contribute.

**External validation that each energy tracks the measurement it should.** The decomposition is tested
on proteins the fit never saw: against free energies in kcal/mol, against raw fitness with nothing
inferred in the comparison, against structural annotation and co-crystal contacts the model is never
trained on, against the pockets of marketed drugs, and against an approved drug's own list of which
patients' variants respond. We also run the first head-to-head comparison with the other published
decomposition on measurements they share. The annotation test is then repeated at a scale where sample
size stops being the limitation: both energies for every possible substitution of the human reference
proteome, {{proteome_substitutions:,}} in all, and the enrichment measured on the
{{proteome_proteins:,}} proteins that supplied no label, no parameter and no threshold. The separation
survives intact there, and stays ahead of the burial-and-conservation control it could have been
replaced by.

**A census of the experiments that make this possible.** Because the identifiability result makes paired
data the binding constraint, we surveyed the entire public corpus to say how much of it exists, which
proteins it covers, and what a new experiment of the right shape would add. The answer {D}
{{paired_proteins_either_side}} human proteins and {{census_nonhuman_usable}} others {D} is a result
about the field rather than about this model, and it sets the agenda for anything built this way. Two
of the three conditions that produce it are not in any field a database query can reach, which is why a
census of titles and counts, including the first version of ours, over-counts.

---

## Results

### A thermodynamic readout lets assays of different kinds train one model

The model predicts two energies per substitution from a protein language model's residue representation
and structural features, and then converts them into whatever a given experiment would have read:
the folded fraction for an abundance assay, folded-and-functional for an activity assay, the folding
energy itself for a measurement already in kcal/mol (Fig. 1a). Each dataset carries its own learned
scale and offset, so assays on arbitrary units train together without being put on a common scale by
hand (Methods).

The separation is therefore forced by the data rather than suggested by the architecture: an abundance
assay pins the folding energy, and whatever an activity assay shows beyond that is what the functional
energy has to explain. An activity measurement cannot move a variant's folding cost — that term is
detached for activity rows — though it can still move the protein's wild-type folding stability, which
is a single parameter per protein and which abundance data also sees.

### Proteins measured both ways are what make the split identifiable

Trained on every protein, the two predicted energies are not two: on held-out KRAS they correlate
{{identifiability_all_correlation:.2f}} with each other, close enough that calling them separate
quantities would be a presentation choice rather than a result (Fig. 1b). Two standard remedies fail,
and one of them fails in a way worth recognising. An L1 penalty on the functional energy appears to work
— the correlation between the two energies falls to {{identifiability_l1_correlation:.2f}} — but it has
bought that by deleting one of them: the functional energy's standard deviation falls to
{{identifiability_l1_spread:.3f}} kcal/mol, effectively zero, and its correlation with measured binding
to {{identifiability_l1_func_binding:.2f}}. A separation statistic alone would have called this the best
configuration. Letting activity rows move the folding energy — undoing the two-step fit — simply makes
things worse, leaving the two energies correlated at
{{identifiability_unpinned_correlation:.2f}}.

What works is restricting the readout's training to proteins measured *both* ways. The correlation
falls to {{identifiability_paired_correlation:.2f}} with the functional energy intact, and it is this
configuration — not the one with the lowest correlation — that predicts measured binding best
({{identifiability_paired_func_binding:.2f}} against {{identifiability_all_func_binding:.2f}} when every
protein is used).

The same question can be asked without the locked test protein, by holding out one paired training
protein at a time. It gives the same answer: with the readout as published the two energies correlate
{{cv_collinearity_published:.3f}} on a held-out training protein, and with every one of the
{{cv_proteins_everything}} entries in the training table allowed into the readout — the
{{corpus_human_proteins}} human proteins and the {{mega_scale_domains}} mega-scale domains, which every
arm keeps in any case — they correlate {{cv_collinearity_everything:.3f}}
(p = {{cv_collinearity_everything_p:.4f}} paired over the {{cv_folds}} proteins). The collapse is not a
KRAS accident.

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

How much of this choice reaches the results that follow is answerable, because the rival arm's weights
are cached. Rescoring the {{arm_positions:,}} positions of the pocket proteins under the
{{arm_other}}-protein readout agrees with the shipped one at Spearman {{arm_rank_agreement:.3f}} on
which positions are functionally costly, and puts {{arm_quarter_agreement:.1%}} of them in the same
costliest quarter — the quantity the position classes and the pocket ranks are both built from. The
chaperone list moves as little: AUROC {{gla_auroc_functional:.3f}} under the shipped arm and
{{gla_auroc_other_arm:.3f}} under the rival. The arms differ in how collinear their two energies are;
they do not differ in what they call functionally costly.

Three things bound this section, and Supplementary Note 1 gives each in full with the arm-by-arm
numbers. Lower collinearity is only better down to the truth, and on this protein the truth is known:
KRAS's *measured* folding and binding energies correlate at {{measured_collinearity:.2f}}, so the
restriction buys a move towards the right answer rather than an arrival at it. Across the
{{cv_configurations}} arms the criterion also tracks how many proteins the readout sees (Spearman
{{collinearity_size_rho:.2f}}, p = {{collinearity_size_p:.3f}}) and the arm we keep is the smallest, so
"least degenerate" and "least fitted" cannot be separated with seven points. And a simulation on
energies that are known shows a shared predictor escaping the degeneracy without any paired protein when
its map is well specified, which localises the problem: the collinearity is not forced by the readout's
structure but by fitting that structure to real features and thin real assays. The case for restricting
the readout is therefore empirical, and rests on the measurements that follow.

### On held-out proteins, each energy tracks the measurement it should

KRAS is the strongest available test: it is held out together with its only close relative, and its
folding free energy and its binding free energies to six partners are available in kcal/mol, inferred
from double-mutant fitness by MoCHI under a thermodynamic model of the same family as the readout here.
Across all seven, the matching predicted energy correlates better with the measurement than the other
one does — the folding energy with measured folding ({{kras_folding_fold_energy:.3f}} against
{{kras_folding_func_energy:.3f}}), and the functional energy with each measured binding free energy
(median {{kras_binding_func_energy:.3f}} against {{kras_binding_fold_energy:.3f}}). Resampling whole
positions rather than individual substitutions — the nineteen substitutions at one position are not
independent — {{kras_significant_of_seven}} of the seven gaps remain significant, and
{{kras_significant_bonferroni}} survive a Bonferroni correction over the seven tests (Fig. 2a). The
seven are six partners of one library plus its folding energy rather than seven independent experiments,
so what they buy is not seven validations but a check that the result does not depend on which partner
is asked; Supplementary Note 1 reports how strongly the seven measurements correlate with one another.

A second test on the same protein carries no inferred quantity at all. The same MaveDB release deposits
the library's *raw* fitness alongside the inferred energies — KRAS's abundancePCA and the six
bindingPCA assays, in three sequence blocks each — and scored against those, the decomposition holds.
The experiments support {{kras_fitness_tests}} tests: the abundance assay is one experiment and is
scored once, and each of the {{kras_fitness_partners_binding}} binding assays contributes one test of
whether what it shows beyond abundance follows the functional energy. The matching energy wins
{{kras_fitness_right_direction}} of the {{kras_fitness_tests}} and wins significantly
{{kras_fitness_significant}} times, on a median of {{kras_fitness_variants:,}} variants each. The
correlations are lower than in Fig. 2a, as they should be — fitness carries the assay's noise, which
MoCHI's fit removes — but the result does not depend on sharing a model family with the thing it is
scored against.

Three further held-out proteins are measured both ways without their energies being inferred: CYP2C9,
G6PD and CRX, each with an abundance assay and an activity assay. Here the test is whether abundance
follows the folding energy, and whether what activity shows beyond abundance follows the functional one.
The folding axis holds in all three; the functional axis holds in CRX and G6PD and fails in CYP2C9
(Fig. 2b).

That test asks whether each energy beats the other one, which is a question about coherence rather than
accuracy, so the same panel carries a zero-shot ESM-2 log-odds score, and the picture it gives is
consistent across this paper. Our folding energy ranks abundance better than ESM-2 does on
{{paired_folding_beats_esm2}} of the {{paired_proteins_tested}} proteins and on KRAS as well — four of
four — with {{paired_folding_beats_esm2_significantly}} of those margins surviving the same
position-level test used throughout. Our functional energy ranks the activity residual better than
ESM-2 on {{paired_functional_beats_esm2}} of the three (median {{paired_functional_median:.3f}} against
{{paired_esm2_functional_median:.3f}}), and on KRAS binding it is behind. The folding axis is therefore
ahead of a free score and the functional axis is not, which is stated once here and again under
Limitations; the case for the decomposition is the one the next section makes.

Because the model reports kcal/mol rather than an arbitrary score, it is fair to ask whether they are
the right kcal/mol. The ordering transfers to a new protein and the absolute scale does not: on KRAS,
regressing predicted on measured folding energy gives a slope of {{kras_calibration_slope:.2f}} and a
root-mean-square distance from the diagonal of {{kras_calibration_rmse:.2f}} kcal/mol, where the best
constant scores {{kras_calibration_rmse_best_constant:.2f}} (Fig. 2d).

What is wrong with the scale is specific enough to fix, and the two axes are wrong in opposite
directions. The folding energies are spread {{calibration_fold_spread:.2f}} times wider than the
measurements, so the error is over-dispersion rather than a shift: an offset — the one-parameter
correction a prediction already in kcal/mol ought to need — cannot repair it, and a slope can. Twenty
measured variants, one at each of twenty positions, with every other position held out, put the folding
energy at {{calibration_cell_fold_affine_20:.2f}} kcal/mol against the best constant's
{{calibration_cell_fold_constant_20:.2f}}, past it in {{calibration_fold_affine_share:.0%}} of
{{calibration_draws}} draws and near the {{calibration_cell_fold_affine_ceiling:.2f}} a fit on every variant at once
would reach. The functional energy is *under*-dispersed instead
({{calibration_bind_spread:.2f}} times the spread of KRAS's six measured binding energies), so it
behaves like a shrunk predictor, sits near the best constant with no calibration at all, and an offset
alone moves it past (Table S12). Twenty measured variants therefore put both axes of a new protein on
its own kcal/mol scale. That matters for the atlas below, whose
{{proteome_substitutions:,}} scored substitutions are otherwise readable as ranks within a protein
and not as energies across proteins. Two caveats travel with the recipe. Two variants are not enough, since two points fix a line
exactly and the worst tenth of such calibrations lands at {{calibration_fold_tail:.1f}} kcal/mol. And
the recipe is not a property of this decomposition: a free ESM-2 log-odds score calibrated from the same
twenty reaches {{calibration_cell_fold_esm_20:.2f}} where ours reaches {{calibration_cell_fold_affine_20:.2f}}, and
our ceiling is the lowest of the three predictors on {{calibration_ours_best}} of the seven measurements
by margins of a few hundredths. What the two energies add is that there are two axes to calibrate and
each lands on the measurement it is meant for; a single score has one calibration and must choose which
energy to be.

### Two energies answer two questions; one score has one answer

The claim is not that these energies are more accurate than a good single predictor; it is that a single
predictor cannot be asked the question at all. Call a predictor's *preference* on a protein how much
better it tracks the folding measurement than the functional one. A single score has exactly one
preference per protein, because it has one number per variant; a decomposition has two, and they can
differ.

On KRAS ours are {{preference_folding_energy:+.3f}} for the folding energy and
{{preference_functional_energy:+.3f}} for the functional one — opposite directions, a spread of
{{preference_spread:.3f}} — against ESM-2's single preference of {{preference_esm2:+.3f}} and
AlphaMissense's {{preference_alphamissense:+.3f}} on the same substitutions. Across the
{{preference_proteins}} held-out proteins where this can be measured the two energies lean opposite ways
on {{preference_opposite}}; on CYP2C9 they both lean towards folding, and the decomposition tells the
two questions apart there by a margin rather than by a sign (Fig. 2c). ESM-2's near-zero preference on
KRAS is a coincidence of that protein and not a property of single scores: across the same four its one
preference runs from {{esm2_preference_low:+.3f}} to {{esm2_preference_high:+.3f}}. What holds for every
single score on every protein is only this — the one number it gives is the one answer it has.

Two numbers that lean apart are, on their own, cheap: relative solvent accessibility and the language
model's positional entropy are untrained and lean apart further on KRAS than our energies do
({{trivial_pair_burial:+.3f}} and {{trivial_pair_entropy:+.3f}}, a spread of
{{trivial_pair_spread:.3f}}). The claim has to be that each number tracks the measurement it is supposed
to, and the two axes answer that differently. On the folding axis the decomposition is clearly ahead:
burial passes {{trivial_pair_folding_passes}} of the three held-out tests where the folding energy
passes all three, at a median {{trivial_pair_folding_median:.3f}} against measured abundance where the
folding energy reaches {{paired_folding_median:.3f}}. On the functional axis it is not. Untrained positional
entropy passes {{trivial_pair_functional_passes}} of the three tests where our functional energy passes
two, and we are ahead on the median ({{paired_functional_median:.3f}} against
{{trivial_pair_functional_median:.3f}}), so the two are level at best. The functional energy's case is
therefore that it is the term a thermodynamic readout *defines*, with the units and the additivity that
follow and with an axis a conservation score does not have, rather than that it is the more accurate
number. Supplementary Note 1 gives both comparisons test by test, and the sections that follow are
about what that definition buys.

### The energies are additive, so the decomposition predicts combinations

Free energy is additive on its own scale; a fitness readout is not, because an assay saturates. That
makes combinations the natural use of a decomposition, and two separate claims follow.

The first is about the readout and not about the network. On PSD95's PDZ3 domain, where one variant
library was measured both for abundance and for binding, each single mutant's two energies are obtained
by inverting the readout on its *measured* single-mutant fitness — no network is involved and no double
mutant is used — and the doubles are then predicted by adding the two singles' energies and pushing the
sums back out through the readout. That reaches R² {{doubles_r2_abundance_energies:.3f}} on
{{doubles_n_abundance:,}} held-out abundance doubles and {{doubles_r2_binding_energies:.3f}} on
{{doubles_n_binding:,}} binding ones, where summing the measured single-mutant fitnesses directly gives
{{doubles_r2_abundance_fitness:.3f}} and {{doubles_r2_binding_fitness:.3f}}.

What that establishes is narrower than the gap suggests, and is worth stating precisely because it is
the useful form of the claim. Give the fitness sum a monotone link fitted out of fold and it reaches
{{doubles_r2_abundance_fitness_monotone:.3f}} and {{doubles_r2_binding_fitness_monotone:.3f}}, and on
rank correlation, where no link matters, the two routes are indistinguishable
({{doubles_spearman_abundance_energies:.3f}} against {{doubles_spearman_abundance_fitness:.3f}} on
abundance, {{doubles_spearman_binding_energies:.3f}} against
{{doubles_spearman_binding_fitness:.3f}} on binding). So the thermodynamic form is a good link for
combining mutations and any monotone link fitted on the data is as good — but the readout's link is
*pre-specified*, fixed by the physics before any double mutant is seen, where the alternative has to be
learned from double mutants of the protein in question. For a protein nobody has measured twice over,
that is the whole difference, and it is the reason a decomposition is worth having here.

The second claim is about the model. On the published double-mutant benchmark of {{doubles_domains}}
held-out domains our summed singles reach {{doubles_ours_additive:.3f}} Spearman pooled over all
doubles, the convention that benchmark uses, which is {{doubles_our_rank}}th of {{doubles_entries}}
entries: behind SPURS' {{spurs_doubles:.2f}} predicting doubles directly, MutateEverything's
{{mutate_everything_doubles:.2f}} and SPURS' {{spurs_doubles_additive:.2f}} summed, ahead of
ThermoMPNN's {{thermompnn_doubles_additive:.2f}} (Supplementary Fig. S1a). On the rows that really are
double mutants — {{doubles_synonymous:,}} of the benchmark's rows
({{doubles_synonymous_share:.1%}}) carry a synonymous second substitution, which it counts — our summed
singles reach {{doubles_ours_genuine:.3f}}, and that is the number to hold if the question is double
mutants rather than the leaderboard. Supplementary Note 1 sets out the benchmark's row support,
including that its additive ceiling is computed on a subset.

### The functional energy finds residues the model was never trained on

Averaging each position's nineteen substitutions and taking the top quarter of each energy sorts every
position into structural, functional, both, or tolerant. Against Swiss-Prot's annotated residues — the
{{uniprot_annotated_active}} active sites, {{uniprot_annotated_binding}} non-metal binding sites and
{{uniprot_annotated_site}} other annotated residues that fall inside these proteins, none of which the
model sees — functionally costly positions are enriched {{enrichment_functional:.2f}}-fold and positions
costly on both axes {{enrichment_both:.2f}}-fold, while structurally costly positions are *depleted* to
{{enrichment_structural:.2f}} and tolerant ones to {{enrichment_tolerant:.2f}} (Fig. 3a). A single score
cannot produce that pattern for a structural reason rather than an empirical one: with one ranking there
is only one direction to move in, so two classes cannot sit on opposite sides of 1.

The control this invites is whether the decomposition is needed for the result at all, since burial says
what is structural and a language model's log-odds say what is conserved. Classes built the same way
from those two features, on the same {{site_map_positions:,}} positions and judged against the same
annotations, get the functional half and not the structural one, and asking the same question of each
axis whole — which removes the interaction built into a class defined by subtraction — gives the
cleanest version of the comparison: our functionally costly quartile is enriched
{{axis_ours_functional:.2f}}-fold against the conservation baseline's {{axis_trivial_functional:.2f}},
so the functional axis finds annotated residues better than conservation does. Our folding-costly
quartile is enriched {{axis_ours_folding:.2f}}-fold against burial's {{axis_trivial_folding:.2f}}: it is
enriched rather than depleted, and burial is marginally better at it, so the depletion of the structural
class is a property of how the classes are defined and should not be read as the folding axis being
specifically structural. That axis earns its place against measurements rather than annotations, where
it is far ahead of burial. Supplementary Note 1 gives the permutation tests behind these comparisons,
the sweep over the quartile threshold, the protein-level jackknife, and the rule that excludes
metal-binding annotation.

The same split holds against a denser and independent truth. Ligand, peptide and nucleic-acid contact
residues taken from co-crystal structures — {{biolip_contacts:,}} residues across {{biolip_proteins}}
proteins, metals excluded because a structural zinc is not function — are enriched
{{biolip_functional:.2f}}-fold among functionally costly positions and depleted among structural
({{biolip_structural:.2f}}) and tolerant ones ({{biolip_tolerant:.2f}}); the direction holds in
{{biolip_agree}} of the {{biolip_tested}} proteins with enough contacts to test (Fig. 3b).

The enrichment above is a statement about {{site_map_proteins}} proteins, and the quartile that
defines a costly position was chosen while looking at them. Scoring both energies for every possible
substitution of the human reference proteome — {{proteome_substitutions:,}} substitutions over
{{proteome_positions:,}} positions — makes the harder version of the test available. Removing every protein that contributed a label, a
parameter or a threshold ({{proteome_excluded}} of them: the site map, the held-out benchmark and the
paired training assays) leaves {{proteome_proteins:,}} proteins and
{{proteome_held_out_positions:,}} positions on which nothing was fitted or chosen. The pattern is the
one the site map showed, and three of its four classes are sharper there than on the proteins the
threshold was chosen on: the functionally costly class is enriched
{{proteome_functional:.2f}}-fold for annotated active and binding sites
({{proteome_functional_low:.2f}} to {{proteome_functional_high:.2f}}, bootstrapped over proteins
because the protein and not the position is the unit that varies), the mixed class
{{proteome_mixed:.2f}}-fold, and the structural and tolerant classes are depleted to
{{proteome_structural:.2f}} and {{proteome_tolerant:.2f}} (every class at the floor of a null that
holds each protein's class sizes and annotation count fixed, p = {{proteome_p:.4f}} over
{{proteome_draws:,}} draws). The control built from burial
and a language model's log-odds reaches {{proteome_functional_control:.2f}} on the functional class and
depletes the structural one only to {{proteome_structural_control:.2f}}, so at this scale the
decomposition separates annotated function from annotated structure further than the two features it
could have been replaced by, by a margin that holds in all four classes with no interval overlapping
its control's. This is the one result in the paper whose sample size is not a limitation; Table S13
gives the four classes with both sets of intervals.

It holds, less strongly, for the pockets that marketed drugs occupy, each ranked inside its own protein.
A pocket is the most spatially correlated set of residues one could choose — its members touch each
other and share a burial regime — so the null that respects it draws *patches* instead: every compact
set of the same size in the same protein, a seed residue with its nearest neighbours by alpha-carbon
distance, enumerated rather than sampled. That null is also what shows the test is needed, since a
random patch sits at percentile {{pockets_spatial_patch_median:.2f}} in every one of the
{{pockets_spatial_tested}} proteins: a compact set of residues is more functionally costly than a
scattered one before any pocket is considered. Against it, {{pockets_spatial_significant}} of the
{{pockets_spatial_tested}} pre-listed pockets remain significant, where a conventional residue-level
test would have called {{pockets_spatial_as_published}} significant (Fig. 3c, d). The survivors are the
active-site pockets and MEK1's allosteric one. Where a single score can be compared directly on this
task, the functional energy places the pocket ahead of ESM-2's log-odds in {{pockets_beating_esm2}} of
{{pockets_compared_with_esm2}} pockets.

Allosteric pockets are where the method is weakest and SHP2 is the clearest case: its allosteric tunnel
sits at percentile {{pocket_shp2_percentile:.3f}}, and the reason is structural rather than statistical
— the tunnel maintains an autoinhibited conformation rather than performing chemistry, and a
folded-and-functional readout has no term for that. Supplementary Note 1 reports the residue-level
tallies, their multiplicity corrections, and the pockets examined after the fact.

### Ranking the variants an approved chaperone rescues

Migalastat is an approved pharmacological chaperone for Fabry disease, and the variants of
α-galactosidase A that respond to it were measured, one at a time, in a cell assay. The protein is
absent from every split and unrelated to any training protein under the alignment rule used throughout.
Ranking its {{gla_labelled_substitutions}} labelled substitutions ({{gla_rescued}} of them rescued) by
the functional energy alone, with nothing fitted, separates responders from non-responders at an AUROC
of {{gla_auroc_functional:.3f}}, against {{gla_auroc_esm2:.3f}} for a zero-shot language model,
{{gla_auroc_baseline:.3f}} for the zero-parameter baseline and {{gla_auroc_folding:.3f}} for our own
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

### A census of the paired experiments that exist

Since identifiability rests on proteins measured both ways, the obvious improvement is more of them, so
we measured how many there are. Of {{mavedb_score_sets:,}} score sets in the public MaveDB release,
{{mavedb_human_current}} are human, current and protein-coding; {{proteins_both_readouts}} proteins carry
both an abundance and an activity assay; {{proteins_after_curation}} survive curation on what the assay
actually measured; and {{paired_proteins_either_side}} proteins carry at least 500 variants under *both*
readouts, which is what identifiability needs — a protein whose two assays cover different domains
contributes nothing, and one of them, SRC, shares no variant at all between its two assays (Fig. 5a, b).
{{paired_training_proteins}} of those are on the training side; the rest are the held-out proteins the
previous sections tested on, and so are unavailable for training by construction. The threshold is a
choice rather than a derivation — {{threshold_at_200}} proteins clear 200 variants and
{{threshold_at_1000}} clear 1,000 — and Supplementary Note 1 reports the sweep, together with two
proteins the survey's own machinery cannot pair although the model does.

The count above is of human proteins, because the labels are human; the readout is not. Repeating the
census over the whole release required grouping targets by their own sequence, since MaveDB maps a
UniProt accession only to human targets, and it required one correction the human part never meets:
{{census_proteolysis_share:.0%}} of current protein-coding sets are proteolysis assays, which digest a
library and read how much survives. Those measure folding, and read as activity assays — their titles
name no abundance word — they pair with an abundance assay on the same domain and manufacture
identifiable proteins out of two readings of one energy. Counted correctly, the whole corpus offers
{{census_nonhuman_paired}} non-human candidate: {{census_nonhuman_name}}, over
{{census_nonhuman_sets}} score sets, with {{census_nonhuman_variants:,}} variants measured both ways,
more than KRAS carries.

Counting shared variants turns out to be necessary and not sufficient, and the conditions that decide a
pair are not in any field a query can reach. We wrote down three before running them. The first, that
both assays read the same molecule, we had to discard: abundance in this field is measured almost
entirely by fusion — to a fluorescent protein in VAMP-seq, to a DHFR fragment in the domainome's
complementation assay — while activity is measured on the protein itself, so the two arms differ in
reporter for {{census_reporter_mismatch}} targets, {{census_reporter_mismatch_ours}} of them among our
own {{census_reporter_mismatch_total}}. A rule that removes CYP2C9 and CRX removes two proteins that
pass their held-out tests, so a reporter mismatch is a standing property of paired deep mutational
scanning and not a defect of one deposit. The two conditions that did survive being applied to our own
proteins fire on {{census_deposit_fails}} target and on {{census_deposit_fails_ours}} of ours: the
deposited scores must be the final ones rather than raw pipeline output the depositors say is
superseded, and the activity arm must not need a separate deposited set to be read as activity. The one
non-human candidate fails both. Its deposit directs the reader to the publication for normalised and
filtered data, and its activity arm is confounded by variants that express without induction, which the
depositors measured and offer as a correction. Subtracting that measured leak removes more than half of
the resulting error without removing it ({{plpro_func_gap_deposited:.2f}} to
{{plpro_func_gap_corrected:.2f}} on the functional arm), which is what one would expect if the right
normalisation is the publication's own. So the number of non-human proteins the public corpus can
currently supply to a two-energy readout is {{census_nonhuman_usable}}. The folding arm needs no such
correction, and on it the transfer is clean: over {{plpro_positions}} positions and
{{plpro_mutations:,}} variants of a viral protease with no human relative, scored on a predicted
structure, abundance follows the folding energy at {{plpro_fold_right:.2f}}, against the functional
energy's {{plpro_fold_wrong:.2f}} and ESM-2's {{plpro_fold_esm2:.2f}}.

The model here already uses {{paired_training_proteins_published}} of them, and adding the rest does not
help. The four training-side proteins that meet the rule and are not used (ASPA, DLG4, KCNE1 and MLH1)
can simply be added, and doing so moves the separation on a held-out protein from
{{cv_published_separation:.3f}} to {{cv_separation_qualifying:.3f}}, which is not a significant change
(p = {{cv_separation_qualifying_p:.2f}} paired over the {{cv_folds}} proteins), while making the two
energies measurably more collinear, {{cv_collinearity_published:.3f}} to
{{cv_collinearity_qualifying:.3f}} (p = {{cv_collinearity_qualifying_p:.3f}}). Adding ProteinGym's
activity-only proteins does not improve the separation either, though it does lift the functional
energy's accuracy on KRAS binding (from {{binding_accuracy_baseline:.3f}} to
{{binding_accuracy_with_activity:.3f}}) while making the two energies slightly more collinear
({{energies_correlation_baseline:.2f}} to {{energies_correlation_with_activity:.2f}}).

The comparison that establishes this is a leave-one-protein-out exam over {{cv_configurations}} readout
configurations, {{cv_seeds}} models averaged per fold, on training proteins only — an assessment the
locked test set plays no part in. It is informative about what the available data can and cannot settle.
The whole spread between configurations ({{cv_configuration_spread:.3f}}) is smaller than the standard
deviation between *proteins* under the published readout ({{cv_protein_spread:.3f}}), and no
configuration differs from any other on the functional axis — the smallest p any of them reaches against
the published readout is {{cv_functional_gap_min_p:.2f}} (Fig. 5c). The exam also shows which axis
carries the decomposition: averaged over held-out proteins the folding gap is {{cv_mean_gap_fold:.3f}}
and the functional gap {{cv_mean_gap_func:.3f}}, the folding axis holds across folds
(p = {{cv_gap_fold_p:.4f}}) and the functional axis does not (p = {{cv_gap_func_p:.2f}}), which with
{{cv_folds}} proteins is as much a statement about power as about the axis.

We take this as a useful negative result, and state it narrowly: within this model, adding the paired
proteins that exist does not help, because the experiment that makes the decomposition identifiable —
one library measured for both abundance and activity — has been done for {{paired_proteins_either_side}}
human proteins, {{paired_training_proteins}} of them where a model could train on it.
The constraint on this class of method is the experiments, not the architecture.

### Head-to-head with the other published decomposition

Several methods separate stability from function. Cagiada et al. classify positions with a trained
model over an evolutionary score and a Rosetta ΔΔG, FunC-ESMs does the same with two fixed thresholds
over two language models and no training at all, DETANGO decomposes language-model representations
directly, and Otwinowski's three-state model is the direct ancestor of the readout used here. One of
them — Galpern et al. — publishes precomputed per-variant values for a set of cancer genes, so it can be
scored on our held-out proteins without reimplementation, and five of its proteins are locked test
proteins here with measurements attached, giving {{galpern_measurements}} measurements on
{{galpern_proteins}} proteins. Their paper does not run this test, so this is a new comparison rather
than a failure to reproduce them.

On the {{galpern_folding_measurements}} measurements that see folding alone the two methods are
comparable — we are closer on {{galpern_folding_wins}} of them, they on the rest. On the activity and
binding measurements our functional energy is closer in **{{galpern_functional_wins}} of
{{galpern_functional_measurements}}**, with a median correlation of {{galpern_functional_ours:.3f}}
against {{galpern_functional_theirs:.3f}} for their second term, whose per-protein medians never exceed
{{galpern_their_dark_max:.2f}} and are negative on two of the five (Supplementary Fig. S2). With the
protein as the unit the direction is unanimous but small: all {{galpern_functional_proteins}} go our
way, a sign test p of {{galpern_functional_protein_p}}. The likely reason is supervision — their
decomposition subtracts a physical folding term from an evolutionary score with nothing pinning the
remainder, while the functional energy here is pinned by activity assays.

Two comparisons temper that. Their second term is a residual and is not meant to be read on its own, so
what belongs beside our functional energy is their *combined* prediction; against that the median is
{{galpern_functional_ours:.3f}} to {{galpern_total_functional:.3f}} and we are closer on
{{galpern_total_wins}} of {{galpern_functional_measurements}}, which is a draw. And a single ESM-2
log-odds score, which costs nothing and is not a decomposition at all, reaches a median
{{galpern_esm2_functional:.3f}} on those same measurements against our
{{galpern_functional_ours:.3f}}, and is ahead of our functional energy on {{galpern_esm2_ahead}} of
them. So the claim that survives is specific: their second term cannot be
read alone where ours can, and on accuracy against these measurements the three are close. The case for
the decomposition is what a single score cannot do — answer the two questions differently — which is the
argument the rest of this paper makes.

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
in (a) cannot see its activity assay. (c) The {{cv_configurations}} readout configurations, each scored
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

The readout is the part that generalises beyond this model. Writing down what each kind of experiment
can see, and converting predicted energies into that rather than putting experiments on a common scale,
turns incompatible assays into training data for one predictor and makes the decomposition a consequence
of the physics rather than an extra objective. Any predictor with a residue representation could be
fitted through the same readout.

The identifiability result is the part that says what to measure. An activity assay alone fixes only the
product of the two energies, and the consequence in practice is not a wide posterior but a collapse: the
two predicted energies come out as nearly the same number, a sparsity penalty hides the collapse by
deleting one of them, and proteins with two assays attached do not help unless the same variants carry
both. That turns a modelling question into an experimental specification, and the census says how far
the field currently is from meeting it.

The validation is broad rather than deep, by design. One protein has both energies in kcal/mol and the
decomposition holds on it and on its raw fitness; three more are measured both ways; annotation and
co-crystal contacts the model never saw are enriched on the axis that should carry them; the pockets of
marketed drugs rank above compact patches of their own protein; an approved drug's own response list is
ranked with nothing fitted. No one of these is decisive and they fail in different ways, which is why
they are reported together.

### Limitations

**Accuracy is not where the contribution lies.** On folding stability the model is behind the
specialised architectures it can be benchmarked against (Supplementary Note 1, Table S11), and on the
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
question there. A three-state readout of the kind Otwinowski fitted could represent it; this one cannot,
and allosteric sites are where the pre-listed hit rate is lowest.

**The splits control label leakage and not representation leakage.** Every residue enters the model
through ESM-2's representation, and ESM-2 was pretrained on UniRef, which contains the test proteins'
sequences and in most cases their close homologues. No sequence-based predictor built on a pretrained
protein language model escapes this, including the published decompositions compared against here, but
it means the held-out numbers describe performance on a protein whose family the representation has
seen, which is the realistic case and not the hardest one.

### What would move this forward

The census makes the next step concrete rather than aspirational. More *human* proteins will not come
from the existing corpus — we counted, and the count is of the {{mavedb_human_current}} human sets of
the {{mavedb_score_sets:,}} in the release. Nothing in the readout requires a human protein, and the
mega-scale rows that supply its kcal/mol anchor are not human, so we counted the rest of the corpus too,
and the answer is {{census_nonhuman_usable}}. One target comes close — {{census_nonhuman_name}}, over
{{census_nonhuman_sets}} deposited score sets, with {{census_nonhuman_variants:,}} variants carrying both
readouts, more than KRAS has — and what disqualifies it is its own deposit rather than its size. The
reason the answer is zero is itself the point, and it has two parts. The corpus outside human is
overwhelmingly proteolysis: assays that digest a library with trypsin or chymotrypsin and read how much
survives. Those measure folding, so pairing one with an abundance assay gives two readings of the same
energy and identifies nothing. And where a genuine pair does exist, whether it can be used is recorded
in free text rather than in any queryable field, so a census run on titles and sequences alone —
including the first version of ours — will over-count. The missing experiments are therefore not "more
deep mutational scans" but activity assays on proteins whose abundance has already been mapped, as ddPCA
does both at once. A dozen of those on unrelated proteins would do more for this method than any amount
of architecture.

Two incidental findings may be useful to others working with the same data. First, orienting an assay
whose scores have no anchors by the skew of its distribution — an appealing shortcut — agrees with the
anchors on only {{skew_rule_agreement:.1%}} of the sets that have them, and fails exactly where most
variants are damaging, because then the bulk of the distribution sits at the damaged end and the tail
points the other way. Second, a non-trivial number of public score sets are not what a title suggests: a
predictor's output deposited beside real measurements, columns that merge two readouts, gain-of-function
screens filed among loss-of-function ones. We list the ones we excluded and why (Table S1).

---

## Methods

### Measurements

Training uses four sources, each pinned to a release in `config/sources.toml` and fetched from the
publisher into object storage before use.

**Deep mutational scans.** The MaveDB bulk release of 25 June 2026 (Zenodo 20840937, CC0), which holds
{{mavedb_score_sets:,}} score sets. Of these, {{mavedb_human_current}} are human, current (not superseded) and
protein-coding with a UniProt mapping.

**Abundance scans of human domains.** The Domainome AbundancePCA experiment (Beltran et al. 2025), which
MaveDB distributes as {{domainome_sets}} current score sets covering {{domainome_proteins}} proteins,
is used as ordinary training data split by protein rather than held aside as a benchmark.

**Stability in kcal/mol.** The mega-scale folding stability dataset of Tsuboyama et al. (2023, Zenodo
7992926), using the train/validation/test split published with ThermoMPNN so that results sit beside
theirs without re-running anything.

**Reference sequences and structures.** UniProt human reference proteome 2026_03; AlphaFold DB human
structures v4.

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
each other without sharing a representative. Measured against an independent mmseqs clustering at the
same identity threshold, {{clusters_spanning_split}} clusters contain proteins from both sides, covering
{{test_proteins_with_a_training_relative}} of the {{test_proteins_total}} locked test proteins. We keep
the grouping because single linkage chains multi-domain proteins into unusable groups of hundreds, but
the guarantee is "no test protein's own group reaches training", not "no test protein has a relative
there". Of the proteins this paper's results rest on, KRAS clusters only with HRAS and CYP2C9 only with
CYP2C19 — both on the test side — G6PD and GLA with no split protein at all, and CRX with several
training proteins, which Supplementary Note 1 treats in full: none of CRX's relatives is among the
proteins the fit sees, and refitting without them reproduces the result.

For the mega-scale stability data the published split is kept. Domains homologous to a locked test
protein are removed from its training and validation sides ({{decontaminated_removed}} of the
{{decontaminated_found}} found; the other four are on the mega-scale test side, where removing them
would change the benchmark rather than clean the training set).

The two models in this paper have separate training sets. The folding-stability model behind Table S11
is fitted on the published mega-scale training and validation domains and on nothing else, which is the
same material ThermoMPNN and SPURS are fitted on, so that row is comparable with theirs. The two-energy
model draws on the human corpus described above but is fitted on a small part of it, for the reason the
readout section gives. {{mega_test_related_to_training}} of the {{mega_test_domains}} mega-scale test
domains do have a relative in that human corpus — small domains of large signalling proteins, mostly —
but no result in this paper evaluates the two-energy model on a mega-scale domain, so the overlap does
not reach any number reported here.

### Features

Each residue is represented by ESM-2 650M's embedding (1,280 dimensions) at a pinned Hugging Face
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
depends on it. This is MoCHI's two-step fit expressed as one network, with that one exception.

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
carry them, and as a jackknife over the annotated proteins (Supplementary Note 1). A feature that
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
log-odds, and is run through the identical pipeline.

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
each is read from.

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

## Supplementary material

Supplementary Note 1 holds the detailed version of every analysis the Results summarises: the
arm-by-arm account of the identifiability comparison and the simulation behind it, the independence and
calibration of the KRAS measurements, CRX and the homology split, the control analyses behind the
annotation enrichment and its thresholds, the pocket tallies under conventional tests, the census's
threshold sweep and blind spots, the folding-stability benchmark (Table S11), and how many measured
variants put a new protein's two energies on its own kcal/mol scale (Table S12), and the annotation
enrichment on every human protein that contributed nothing to building the classes (Table S13).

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

Every input is public and is fetched by the repository's own ingestion step from the version pinned in
`config/sources.toml`: MaveDB's release, ProteinGym, the Tsuboyama mega-scale stability set, AlphaFold
structures, a Swiss-Prot release, BioLiP, the Protein Data Bank entries listed with the drug pockets, and
ESM-2 650M at a fixed Hugging Face revision. No input is redistributed here and none needs to be, since
the pinned version is what the scripts fetch.

Every figure, table and number in the manuscript is produced from an intermediate artefact on disk, and
those artefacts — the per-variant predictions, the per-fold cross-validation results, the per-pocket
ranks, the orientation and exclusion tables, the survey's score-set listing — are the layer a reader
needs in order to check a figure without a GPU or a week of compute. They are archived with the code
rather than regenerated on trust: about 200 MB of Parquet, deposited at the release DOI below.

*(to fill in: repository URL, archived release DOI)*

The manuscript itself is in the repository as a template whose numbers are placeholders, with the script
that fills them from the registry. Rendering it is the fastest way to check that a number in the text is
the number in the artefact, and it fails rather than guessing if an artefact is missing.

## Acknowledgements

*(to fill in)*
