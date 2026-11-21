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

Variant effect predictors return one number per substitution, and one number cannot say *which* part of
a protein a mutation broke. We predict two: the free energy cost to folding and the cost to function,
for a protein with no measurements of its own. The architecture encodes which energy each kind of
experiment can see — an abundance assay reads the folded fraction alone, an activity assay reads folding
and function together — so the split is pinned by the measurements rather than fitted freely, and it is
identifiable only from proteins measured both ways. On held-out KRAS,
whose folding and six binding free energies were inferred in kcal/mol under a related thermodynamic
model, the matching energy tracks
its own measurement in all seven comparisons, {{kras_significant_of_seven}} significantly when whole
positions are resampled and {{kras_significant_bonferroni}} after correcting for the seven tests, while
a single score answers both questions the same way. Across
{{held_out_paired_proteins}} held-out proteins measured both ways the folding axis holds in every case
and the functional axis in {{held_out_functional_significant}}. Positions the model calls functionally
costly are enriched {{enrichment_functional:.1f}}-fold for annotated active and binding sites while
structurally costly ones are depleted, and on an approved chaperone's own response list the functional
energy is the best single score we tested ({{gla_auroc_functional:.2f}} against
{{gla_auroc_esm2:.2f}}). The ordering transfers to new proteins; the absolute kcal/mol scale does not,
and we report where it fails. We then measure what
limits the method rather than asserting it: of {{mavedb_score_sets:,}} public score sets, only
{{paired_proteins_either_side}} human proteins carry both readouts on at least 500 of the same variants,
{{paired_training_proteins}} of them on the training side, where the model already uses
{{paired_training_proteins_published}}; adding the others changes nothing measurable. The limit is the experiments that exist, not the modelling.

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
all? That requires learning across proteins, and it introduces a problem the within-protein setting does
not have. An assay that sees only the product of the two quantities cannot separate them: any split
giving the same product fits equally well. We show this is not a tuning problem, that it is resolved by
fitting the readout only on proteins measured both ways, and — because that resolution makes paired data
the binding constraint — we then survey the entire public corpus to say exactly how much of it exists.

---

## Results

### Assays of different kinds train one model, because the assay type decides which energy is visible

The model predicts two energies per substitution from a protein language model's residue representation
and structural features, and then converts them into whatever a given experiment would have read:
the folded fraction for an abundance assay, folded-and-functional for an activity assay, the folding
energy itself for a measurement already in kcal/mol. Each dataset carries its own learned scale and
offset, so assays on arbitrary units train together without being put on a common scale by hand
(Methods).

The separation is therefore forced by the data rather than suggested by the architecture: an abundance
assay pins the folding energy, and whatever an activity assay shows beyond that is what the functional
energy has to explain. An activity measurement cannot move a variant's folding cost — that term is
detached for activity rows — though it can still move the protein's wild-type folding stability, which
is a single parameter per protein and which abundance data also sees. The channel is narrowed, not
closed.

### The decomposition is identifiable only from proteins measured both ways

Trained on every protein, the two predicted energies are not two: on held-out KRAS they correlate
{{identifiability_all_correlation:.2f}} with each other, which is close enough that calling them
separate quantities would be a presentation choice rather than a result (Fig. 1b). Two standard remedies
fail, and one of them fails in a way worth recognising. An L1 penalty on the
functional energy appears to work — the correlation between the two energies falls to
{{identifiability_l1_correlation:.2f}} — but it has bought that by deleting one of them: the functional
energy's standard deviation falls to {{identifiability_l1_spread:.3f}} kcal/mol, effectively zero, and
its correlation with measured binding to {{identifiability_l1_func_binding:.2f}}. A separation statistic
alone would have called this the best configuration. Letting activity rows move the folding energy —
undoing the two-step fit — simply makes things worse, leaving the two energies correlated at
{{identifiability_unpinned_correlation:.2f}}.

What works is restricting the readout's training to proteins measured *both* ways. The correlation
falls to {{identifiability_paired_correlation:.2f}} with the functional energy intact, and it is this
configuration — not the one with the lowest correlation — that predicts measured binding best
({{identifiability_paired_func_binding:.2f}} against {{identifiability_all_func_binding:.2f}} when every
protein is used).

It is paid for on the other axis, and the price is not small: against KRAS's measured folding energy
this configuration reaches {{identifiability_paired_fold:.3f}} where every other one reaches about
{{identifiability_all_fold:.3f}}. We take that trade because the decomposition is the point, but a
reader who only wants folding should use the model trained on everything.

### On held-out proteins, each energy tracks the measurement it should

KRAS is the strongest available test: it is held out together with its only close relative, and its
folding free energy and its binding free energies to six partners are available in kcal/mol. They were
not measured directly — they were inferred from double-mutant fitness by MoCHI, under a thermodynamic
model of the same family as the readout here, which is a caveat a reader should carry through this
section. Across
all seven, the matching predicted energy correlates better with the measurement than the other one does
— the folding energy with measured folding ({{kras_folding_fold_energy:.3f}} against
{{kras_folding_func_energy:.3f}}), and the functional energy with each measured binding free energy
(median {{kras_binding_func_energy:.3f}} against {{kras_binding_fold_energy:.3f}}). Resampling whole
positions rather than individual substitutions — the nineteen substitutions at one position are not
independent — {{kras_significant_of_seven}} of the seven gaps remain significant, and
{{kras_significant_bonferroni}} survive a Bonferroni correction over the seven tests, which is the
number a cautious reader should hold on to (Fig. 2a).

Because the model reports kcal/mol rather than an arbitrary score, it is fair to ask whether they are
the right kcal/mol. On KRAS they are not. Regressing predicted on measured folding energy gives a slope
of {{kras_calibration_slope:.2f}} and a root-mean-square distance from the diagonal of
{{kras_calibration_rmse:.2f}} kcal/mol — and predicting a flat zero for every variant would score
{{kras_calibration_rmse_zero:.2f}} (Fig. 2d). In absolute units, on a protein outside its training
distribution, the model loses to a constant.

We therefore make no claim for the absolute scale beyond the benchmark it was fitted on, where the error
is {{stability_ours_rmse:.2f}} kcal/mol (Table 1). Everything else in this paper is a claim about
*ordering*, and the energies should be read as two ranked axes carrying the units of the dataset they
were trained on, not as calibrated free energies for a new protein. Calibrating them — per protein,
against a handful of measured variants — is the obvious next piece of work and we have not done it.

Three further held-out proteins are measured both ways without their energies being inferred: CYP2C9,
G6PD and CRX, each with an abundance assay and an activity assay. Here the test is whether abundance
follows the folding energy, and whether what activity shows beyond abundance follows the functional one.
The folding axis holds in all three; the functional axis holds in CRX and G6PD and fails in CYP2C9
(Fig. 2b). CRX is there because the survey described below found it; it is a third protein measured
both ways, and nothing about it entered training.

### One score answers both questions the same way

The claim is not that these energies are more accurate than a good single predictor; it is that a single
predictor cannot be asked the question at all. On the same KRAS substitutions, ESM-2's log-odds
correlate {{kras_esm2_folding:.3f}} with measured folding and {{kras_esm2_binding:.3f}} with measured
binding: the same answer twice, a preference of {{preference_esm2:+.3f}} for one question over the
other. AlphaMissense, taken from its own public release, leans a little the other way
({{preference_alphamissense:+.3f}}) — a single score *can* have a preference; what it cannot have is two.
Our two outputs lean in opposite directions, {{preference_folding_energy:+.3f}} for the folding energy
and {{preference_functional_energy:+.3f}} for the functional one, so the model answers the two questions
differently by {{preference_spread:.3f}}, where any single score answers them identically by
construction (Fig. 2c).

Stated plainly, and visible in the same figure: AlphaMissense predicts KRAS's measured binding better
than our functional energy does ({{alphamissense_binding:.3f}} against {{kras_binding_func_energy:.3f}}).
Accuracy on a single measurement is not what the decomposition buys.

### Energies add, which is why the decomposition is worth having for combinations

Free energy is additive on its own scale; a fitness readout is not, because an assay saturates. On
PSD95's PDZ3 domain, where one variant library was measured both for abundance and for binding, the two
predicted energies of each single mutant — fitted without any double-mutant information — predict the
held-out doubles at R² {{doubles_r2_abundance_energies:.3f}} for abundance
({{doubles_n_abundance:,}} doubles) and {{doubles_r2_binding_energies:.3f}} for binding
({{doubles_n_binding:,}}).

Summing the *measured* single-mutant fitnesses instead gives R²
{{doubles_r2_abundance_fitness:.3f}} and {{doubles_r2_binding_fitness:.3f}}, worse than predicting the
mean — but most of that is a unit mismatch and we do not rest the claim on it: adding two fitness values
roughly doubles their magnitude, while the energies pass through a readout anchored on this library's own
wild-type and dead levels. Given the same courtesy — a single least-squares scale and offset, fitted on
these very doubles, a handicap in its favour — the fitness sum reaches
{{doubles_r2_abundance_fitness_rescaled:.3f}} and {{doubles_r2_binding_fitness_rescaled:.3f}}. The
energies are still ahead, by {{doubles_margin_abundance:.3f}} and {{doubles_margin_binding:.3f}} R², and
that margin, not the negative numbers, is what additivity buys (Supplementary Fig. S1b).

On the published double-mutant benchmark of 20 held-out domains our summed singles reach
{{doubles_ours_additive:.3f}} Spearman pooled over all doubles — the convention that benchmark uses,
and not the median-per-domain convention of Table 1 — fourth of nine entries, behind SPURS' {{spurs_doubles:.2f}}
predicting doubles directly and its {{spurs_doubles_additive:.2f}} summed, ahead of ThermoMPNN's
{{thermompnn_doubles_additive:.2f}} (Supplementary Fig. S1a). One caveat belongs with that table: the
row usually quoted as the additive ceiling, {{doubles_ceiling:.3f}} from summing measured singles, is
computed on the {{doubles_ceiling_rows:,}} doubles whose components were both measured, while every
predictor is scored on all {{doubles_total:,}}; on the matched subset ours scores
{{doubles_ours_matched:.3f}}, so the distance to the ceiling is larger than the column suggests.

### The classes match annotations the model was never trained on

Averaging each position's nineteen substitutions and taking the top quarter of each energy sorts every
position into structural, functional, both, or tolerant. Against Swiss-Prot's annotated active and
binding sites — which the model never sees — functionally costly positions are enriched
{{enrichment_functional:.2f}}-fold and positions costly on both axes {{enrichment_both:.2f}}-fold, while
structurally costly positions are *depleted* to {{enrichment_structural:.2f}} and tolerant ones to
{{enrichment_tolerant:.2f}} (Fig. 3a). A single score cannot produce that pattern for a structural
reason rather than an empirical one: with one ranking there is only one direction to move in, so two
classes cannot sit on opposite sides of 1. Where a single score *can* be compared directly — ranking a
drug's pocket inside its own protein — the functional energy places the pocket ahead of ESM-2's log-odds
in {{pockets_beating_esm2}} of {{pockets_compared_with_esm2}} pockets.

Two things temper this. The enrichment rests on sparse evidence — of the
{{uniprot_annotated_positions:,}} annotated positions in the release, only
{{annotated_in_functional_class}} fall in the functional class — so the denser check below is the one to
weigh. And the clean single-axis classes are a minority of what the model calls costly:
{{positions_both_energies:,}} of {{positions_costly:,}} costly positions are costly on *both* axes. The
decomposition sorts the extremes; it does not claim every position has one mechanism.

The same split holds against a denser and independent truth. Ligand, peptide and nucleic-acid contact
residues taken from co-crystal structures — {{biolip_contacts:,}} residues across {{biolip_proteins}}
proteins, metals excluded because a structural zinc is not function — are enriched
{{biolip_functional:.2f}}-fold among functionally costly positions and depleted among structural
({{biolip_structural:.2f}}) and tolerant ones ({{biolip_tolerant:.2f}}); the direction holds in
{{biolip_agree}} of the {{biolip_tested}} proteins with enough contacts to test (Fig. 3b).

It also holds, less strongly, for pockets that marketed drugs occupy, each ranked inside its own
protein, four of which — BRAF, HMGCR, BTK and ABL1 — are proteins the model does train on, though
never on anything that marks a pocket. Taking only the pockets named before the analysis was run:
{{pockets_active_significant}} of {{pockets_active}} active-site pockets sit significantly among the
positions the model calls functionally costly, but only
{{pockets_allosteric_prelisted_significant}} of {{pockets_allosteric_prelisted}} allosteric ones
(Fig. 3c). A further {{pockets_exploratory}} pockets were examined after the fact, two of them
significant; including those would raise the allosteric tally to
{{pockets_allosteric_significant}} of {{pockets_allosteric}}, which is why we keep them separate.

The clearest failure is among those three. SHP2's allosteric tunnel sits at percentile
{{pocket_shp2_percentile:.3f}} where random is 0.5 (p = {{pocket_shp2_p:.2f}}): it maintains an
autoinhibited conformation rather than performing chemistry, and a folded-and-functional model has no
term for that. Allosteric sites are where this method is weakest, and the pre-listed count is the
honest measure of how weak.

### The mechanism changes a decision about a drug

Migalastat is an approved pharmacological chaperone for Fabry disease, and the variants of
α-galactosidase A that respond to it were measured, one at a time, in a cell assay. The protein is
absent from every split and unrelated to any training protein under the alignment rule used throughout.
Ranking its {{gla_labelled_substitutions}} labelled substitutions ({{gla_rescued}} of them rescued; nine
further variants appear in both the amenable and the non-amenable table of the source and were dropped)
by the functional energy alone, with nothing fitted, separates
responders from non-responders at an AUROC of {{gla_auroc_functional:.3f}}, against
{{gla_auroc_esm2:.3f}} for a zero-shot language model, {{gla_auroc_baseline:.3f}} for the
zero-parameter baseline and {{gla_auroc_folding:.3f}} for our own folding energy (Fig. 4).

The marginal confidence intervals of the first two overlap, which is why the comparison has to be made
on the same resamples rather than by eye: resampling the variants once and scoring both predictors on
each draw, the functional energy is ahead by {{gla_gap_over_esm2:.3f}} AUROC with a one-sided p of
{{gla_gap_p:.3f}}, though the two-sided interval of that gap still touches zero. A modest difference,
reported as modest.

What this does *not* show is that the decomposition identified the mechanism, and the distinction
matters. Rescued variants are milder on every axis at once — folding energy
{{gla_fold_energy_rescued:.2f}} against {{gla_fold_energy_not_rescued:.2f}} kcal/mol, functional energy
{{gla_func_energy_rescued:.2f}} against {{gla_func_energy_not_rescued:.2f}}, and more solvent-exposed
({{gla_rsa_rescued:.2f}} against {{gla_rsa_not_rescued:.2f}}). The contrast between the two energies,
which is the only quantity that isolates mechanism rather than severity, separates responders at an
AUROC of {{gla_mechanism_contrast_auroc:.2f}}: chance. On this list the functional energy is the best
single severity score we tested, and nothing more. A mechanistic claim would need a drug whose
responders are severe on one axis and intact on the other, which these are not.

### How much paired data exists, and what more of it buys

Since identifiability rests on proteins measured both ways, the obvious improvement is more of them. We
measured how many there are. Of {{mavedb_score_sets:,}} score sets in the public MaveDB release,
{{mavedb_human_current}} are human, current and protein-coding; {{proteins_both_readouts}} proteins carry
both an abundance and an activity assay; {{proteins_after_curation}} survive curation on what the assay
actually measured; and {{paired_proteins_either_side}} proteins carry at least 500 variants under *both*
readouts, which is what identifiability needs — a protein whose two assays cover different domains
contributes nothing, and one of them, SRC, shares no variant at all between its two assays (Fig. 5a, b).
{{paired_training_proteins}} of those are on the training side; the rest are the held-out proteins the
previous sections tested on, and so are unavailable for training by construction.

The model here already uses {{paired_training_proteins_published}} of them, and adding the rest changes
nothing we can measure. {{cv_configurations}} readout configurations were compared by leaving one paired
protein out at a time — on training proteins only, so that the locked test set is never used to choose a
configuration. The one the model uses separates best ({{cv_published_separation:.3f}}), but the lead
is not a result: the closest alternative differs by {{cv_best_alternative_difference:+.3f}} at a
paired-test p of {{cv_best_alternative_p:.2f}}, and the whole spread between configurations
({{cv_configuration_spread:.3f}}) is smaller than the standard deviation between *proteins* under any
one of them ({{cv_protein_spread:.3f}}) (Fig. 5c). The aggregate also hides which axis is doing the
work: averaged over held-out proteins the folding gap is {{cv_mean_gap_fold:.3f}} and the functional gap
only {{cv_mean_gap_func:.3f}}, and both axes point the right way on {{cv_both_axes_right}} of the
{{cv_folds}} proteins. Adding ProteinGym's activity-only proteins does not
improve the separation either, though it does lift the functional energy's accuracy on KRAS binding
(from {{binding_accuracy_baseline:.3f}} to {{binding_accuracy_with_activity:.3f}}, still short of a
single ESM-2 score's {{kras_esm2_binding:.3f}}).

We take this as the useful negative result of the paper. What we tested is the readout's training
set, not the network — architecture, width and depth were held fixed throughout — so the claim is the
narrow one: within this model, adding the paired proteins that exist does not help, because the
experiment that makes the decomposition identifiable, one library measured for both abundance and
activity, has been done for about a dozen human proteins.

### How it compares with the other published decomposition

Several methods separate stability from function. Cagiada et al. classify positions with a trained
model over an evolutionary score and a Rosetta ΔΔG, FunC-ESMs does the same with two fixed thresholds
over two language models and no training at all, DETANGO decomposes language-model representations
directly, and Otwinowski's three-state model is the direct ancestor of the readout used here. What makes
the comparison below possible is that one of them — Galpern et al. — publishes precomputed per-variant
values for a set of cancer genes, so it can be scored on our held-out proteins without reimplementation.
We have not run the others, and the comparison with them is the clearest gap in this work. Five of its proteins are
locked test proteins here with measurements attached, giving {{galpern_measurements}} measurements on
{{galpern_proteins}} proteins.

On the {{galpern_folding_measurements}} measurements that see folding alone the two methods are
comparable — we are closer on {{galpern_folding_wins}} of them, they on the rest. On the activity and
binding measurements our functional energy is closer in **{{galpern_functional_wins}} of
{{galpern_functional_measurements}}**, with a median correlation of {{galpern_functional_ours:.3f}} against
{{galpern_functional_theirs:.3f}} for their second term, whose per-protein medians never exceed
{{galpern_their_dark_max:.2f}} and are negative on two of the five (Supplementary Fig. S2). The likely reason is supervision: their decomposition subtracts a physical folding term from
an evolutionary score with nothing pinning the remainder, while the functional energy here is pinned by
activity assays. Their paper does not run this test, so this is a new comparison rather than a failure
to reproduce them.

Two proteins in that set, TP53 and SPOP, have no abundance assay of their own, so those rows compare
accuracy rather than separation; on p53 our own folding energy outperforms our functional one, which is
what an activity assay that also sees folding looks like.

---

## Table 1 · Folding stability in kcal/mol, on the published mega-scale split

{{mega_test_mutations:,}} mutations of {{mega_test_domains}} held-out domains, scored with the split
published alongside ThermoMPNN so that the rows sit beside the published ones without re-running them.
"Decontaminated" additionally removes the mega-scale domains homologous to this work's own locked test
proteins; every result elsewhere in this paper uses that model.

| Model | Spearman | Median per domain | RMSE (kcal/mol) |
|---|---|---|---|
| Burial × language-model log-odds, zero parameters | {{stability_baseline_spearman:.3f}} | {{stability_baseline_median:.3f}} | — |
| Ours, comparable training set | {{stability_ours_comparable_spearman:.3f}} | {{stability_ours_comparable_median:.3f}} | — |
| **Ours, decontaminated** | **{{stability_ours_spearman:.3f}}** | **{{stability_ours_median:.3f}}** | **{{stability_ours_rmse:.3f}}** |
| ThermoMPNN (published) | — | {{thermompnn_median_per_domain:.2f}} | — |
| SPURS (published) | — | {{spurs_median_per_domain:.2f}} | — |

The model is behind both specialised architectures and well ahead of the zero-parameter baseline.
Keeping the exam clean costs {{decontamination_cost_pooled:.3f}} Spearman
({{decontamination_cost_median:.3f}} on the median-per-domain metric), which we state because most
papers would not have looked.

---

## Figures

**Figure 1 · The readout, and why paired measurements are needed.** (a) What each kind of assay sees:
an abundance assay reads the folded fraction, an activity assay reads folded-and-functional, and a
kcal/mol measurement reads the folding energy itself. (b) Trained on every protein the two predicted
energies are not separated; restricting the readout to proteins measured both ways separates them, while
two standard remedies do not.

**Figure 2 · The decomposition on proteins the model never saw.** (a) KRAS's seven measured free
energies against both predicted energies, with the gap between them and its position-level bootstrap.
(b) Every held-out protein measured both ways, folding axis and functional axis. (c) How differently each predictor answers "is the fold broken" and "is the binding
broken". (d) Predicted against measured folding energy on KRAS, in kcal/mol, with the diagonal dashed:
the ordering transfers, the absolute scale does not.

**Figure 3 · The position classes against annotations the model was not trained on.** (a) Enrichment
for Swiss-Prot active and binding sites; above 1 is enrichment, below 1 depletion. (b) The same classes
against ligand, peptide and nucleic-acid contacts from co-crystal structures, which are denser and
independently derived. (c) Active-site and (d) allosteric pockets of marketed drugs, each ranked within
its own protein by functional cost, where 0.5 is random; open marks are not significant.

**Figure 4 · Which variants a pharmacological chaperone rescues.** (a) Ranking α-galactosidase A's
labelled substitutions by each score, nothing fitted, with 95% bootstrap intervals. The intervals
overlap, so the comparison is made on the same resampled variants for both scores; that paired
difference is printed under the axis. (b) The two predicted energies of the variants the drug rescues
against those it does not, with each group's median marked.

**Figure 5 · How much paired data exists.** (a) What survives from the public corpus, step by step.
(b) Variants carrying both readouts, per candidate protein, against the threshold identifiability
requires. (c) Leave-one-protein-out separation for five readout configurations.

**Supplementary Figure S2 · Both decompositions on every measurement they share.** Thirteen
measurements on five proteins. Folding rows compare the two methods' folding terms; activity and
binding rows compare their second terms, which is where they diverge.

**Supplementary Figure S1 · Additivity.** (a) The published double-mutant benchmark, with the ceiling's
row support marked. (b) Predicted energies summed against measured fitness summed, on one library
measured both ways.

---

## Discussion

What this work adds is not a more accurate score. On folding stability our model is behind the
specialised architectures it is benchmarked against (Table 1), and on predicting KRAS's binding a
general pathogenicity predictor does better. What it adds is an output that can be *asked which
mechanism is broken*, for a protein nobody has measured, and evidence that the answer is right often
enough to be useful: on the one protein where both energies have been measured, on three more measured
two ways, against independent structural annotation, and on an approved drug's own response list.

The method's boundaries are visible in the same results, and three of them are worth stating plainly.

The absolute scale does not transfer. On a protein outside the training distribution the folding energy
in kcal/mol loses to predicting zero, so the units are the training set's units and the claims are about
ordering.

The allosteric pockets are the weakest external check, and SHP2 is the wrong test rather than a clean
failure: SHP099 binds the autoinhibited state and mutations in that tunnel *activate* SHP2, so a model
trained to predict loss of function is being asked the wrong question there. The honest statement is
that this work does not model conformational switching — a three-state readout of the kind Otwinowski
fitted could — and that allosteric sites are where the pre-listed hit rate is lowest.

The functional axis does not hold everywhere: it is not significant on CYP2C9, it carries only a fifth
of the separation signal in cross-validation, and on the chaperone list it works as a severity score
rather than as a mechanism detector.

The survey makes the next step concrete rather than aspirational. More proteins will not come from the
existing corpus — we counted. They will come from experiments of a particular shape: the same variant
library measured for abundance and for activity, as ddPCA does. A dozen such experiments on unrelated
proteins would do more for this method than any amount of architecture.

The survey has a limit of its own that is worth stating, because it bounds the ceiling we report in the
safe direction. It can only see what MaveDB's metadata exposes: a score set whose target carries no
UniProt mapping is invisible to it, and one of the paired proteins this very model trains on — PTEN,
whose activity assay is in the release but unmapped — does not appear in the survey's own count. The
true number of usable paired proteins is therefore a little higher than the figure we give, and still
small.

Two incidental findings may be useful to others working with the same data. First, orienting an assay
whose scores have no anchors by the skew of its distribution — an appealing shortcut — agrees with the
anchors on only {{skew_rule_agreement:.1%}} of the sets that have them, and fails exactly where most
variants are damaging, because then the bulk of the distribution sits at the damaged end and the tail
points the other way. Second, a non-trivial number of
public score sets are not what a title suggests: a predictor's output deposited beside real
measurements, columns that merge two readouts, gain-of-function screens filed among loss-of-function
ones. We list the ones we excluded and why.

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

Nothing on the test side reaches training: counted directly over the rows the model is fitted on,
{{test_proteins_in_training}} locked test proteins appear in them.

For the mega-scale stability data the published split is kept. Domains homologous to a locked test
protein are removed from its training and validation sides (52 of the 56 found; the other four are on
the mega-scale test side, where removing them would change the benchmark rather than clean the training
set).

### Features

Each residue is represented by ESM-2 650M's embedding (1,280 dimensions) at a pinned Hugging Face
revision, read in half-overlapping windows of 1,022 residues with each residue taken from the window
where it is most central. Nine further features enter the model: relative solvent accessibility,
pLDDT, contact counts within 8 Å and 12 Å, half-sphere exposure up and down, and three quantities from
the same language model — the log-odds of the substitution against the wild type, the wild type's own
log-probability, and the position's entropy.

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

### Why the readout is fitted on paired proteins only

From an assay that sees only the product of the two energies, a low reading can mean "did not fold" or
"folded but inactive", and any split giving the same product fits equally well. Trained on every
protein the two predicted energies come out nearly the same number, and two standard remedies — an L1
penalty on the functional energy, and letting activity rows move the folding term — do not fix it. Those
comparisons are in Results, each fitted under the settings above and scored on the same held-out
protein.

The decomposition is identifiable only for a protein measured **both** ways, so the readout's label rows
are restricted to such proteins, alongside all kcal/mol rows. Identifiability comes from a *variant*
measured both ways, not merely from a protein with two assays attached, so a protein counts only when at
least 500 of its variants carry both readouts.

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

Comparisons across proteins use sign tests whose unit is the protein. Enrichment of annotated sites uses Fisher's exact test with one row per position, over the pinned
Swiss-Prot release. A feature that annotates a range of residues contributes every residue in it;
keeping only the first position of each range, as a naive parse does, discards a third of the human
annotation and does so unevenly across site types. Whether a drug's pocket ranks ahead of the rest of its
protein uses a one-sided Mann–Whitney test within that protein. Agreement between predicted and measured
position classes is tested by permuting the predicted labels 10,000 times.

### Reproducibility

Every number in this paper is produced by a script in the repository from files pinned in
`config/sources.toml`, and re-derived by a test. Two sources of drift were found and removed during this
work: a live UniProt REST query, which returns whatever is annotated on the day it runs — re-running it
five weeks after the original analysis gave the same position counts and a different enrichment — now
replaced by the pinned Swiss-Prot release listed above; and figures drawn from numbers typed by hand,
now computed from the artefacts they describe.

---

## Supplementary material

| | |
|---|---|
| Table S1 | Every score set the survey excluded, with the reason it was excluded |
| Table S2 | Leave-one-protein-out comparison of the five readout configurations |
| Table S3 | KRAS: all seven measured free energies against both predicted energies |
| Table S4 | The held-out proteins measured both ways, both axes |
| Table S5 | Both decompositions on every protein and measurement they share |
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
   reused here. The median-per-domain figure quoted in Table 1 is the value reported when SPURS re-ran
   it, not one taken from this paper's own table.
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

*(to fill in: repository URL, archived release DOI)*

## Acknowledgements

*(to fill in)*
