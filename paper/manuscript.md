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
degenerate per variant without proteins measured both ways, though a simulation on energies that are
known shows a shared predictor escaping that degeneracy when its map is well specified — so the case
for paired proteins is empirical, not a matter of principle. On held-out KRAS,
whose folding and six binding free energies were inferred in kcal/mol under a related thermodynamic
model, the matching energy tracks
its own measurement in all seven comparisons, {{kras_significant_of_seven}} significantly when whole
positions are resampled and {{kras_significant_bonferroni}} after correcting for the seven tests; and
against that library's *raw* fitness, where nothing in the comparison is inferred, the matching energy
wins all {{kras_fitness_tests}} tests the data support — one abundance assay and
{{kras_fitness_partners_binding}} binding assays — {{kras_fitness_significant}} of them significantly. A single score, meanwhile, answers both questions
the same way. Across
{{held_out_paired_proteins}} held-out proteins measured both ways the folding axis holds in every case
and the functional axis in {{held_out_functional_significant}}. Positions the model calls functionally
costly are enriched {{enrichment_functional:.1f}}-fold for annotated functional residues at the
quartile cut used throughout (the direction holds across cuts, the figure does not), an advantage
over burial-and-conservation classes that holds on the functional axis and not on the folding one, and
on an approved chaperone's own response list the functional
energy ranks responders at {{gla_auroc_functional:.2f}} AUROC, ahead of a zero-shot language model's
{{gla_auroc_esm2:.2f}} but not significantly so (p = {{gla_gap_p:.2f}} with whole positions resampled). The ordering transfers to new proteins; the absolute kcal/mol scale does not,
and we report where it fails. We then measure what
limits the method rather than asserting it: of {{mavedb_score_sets:,}} public score sets, about
{{paired_proteins_either_side}} human proteins carry both readouts on at least 500 of the same variants
(the same count by two different routes, which do not pick quite the same proteins),
{{paired_training_proteins}} of them on the training side, where the model already uses
{{paired_training_proteins_published}}; adding the others does not improve the decomposition on any
measure we tried. The limit is the experiments that exist, not the modelling.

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
not have. An activity assay sees only the product of the two quantities, so on its own it cannot
separate them: any split giving the same product fits equally well. An abundance assay is better placed
— it reads the folded fraction directly, so it pins the folding energy and is simply silent about the
other — but most proteins in the public corpus have one kind of assay or the other, and a protein
measured one way contributes to one energy at best. We show the resulting degeneracy is not a tuning
problem, that it is resolved by fitting the readout on proteins measured both ways, that neither a
penalty nor a larger training set substitutes for that, and — because the resolution makes paired data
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

### The decomposition is badly conditioned without proteins measured both ways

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

Two things keep that from being a clean win, and both are measurable here. The first is that lower is
only better down to the truth, and the truth is known on this protein: KRAS's *measured* folding and
binding energies correlate at {{measured_collinearity:.2f}}. The configuration we ship sits at
{{identifiability_paired_correlation:.2f}}, still some three times more collinear than the quantities it
is estimating, so what the restriction buys is a move towards the right answer and not an arrival at
it. The second is that across the {{cv_configurations}} arms this criterion tracks how many proteins the
readout sees almost perfectly (Spearman {{collinearity_size_rho:.2f}}, p = {{collinearity_size_p:.3f}}),
and the arm we keep is the smallest. We cannot separate "least degenerate" from "least fitted" with
these seven points, and a reader should hold the choice that loosely: the restriction is defensible
because the alternative collapses the two energies into one, not because the criterion has been
validated against anything. This section's binding figure is the correlation with the *mean* of KRAS's six partner
energies, which is one number per variant and so can be compared between configurations; elsewhere the
paper reports the median of the six per-partner correlations, which is the per-measurement quantity
Fig. 2a plots. The two are different summaries of the same data and are not interchangeable, so each is
used consistently within its own comparison and neither is quoted against the other.

Two things have to be said about that comparison before it is used. The first is that KRAS is a locked
test protein, so a configuration preferred on it has been chosen with the exam in view. We cannot undo
that, so we report the whole exam for every arm rather than the winner's score alone: of the seven
measured KRAS energies, the matching energy wins significantly on
{{identifiability_paired_significant}} under the published readout,
{{identifiability_all_significant}} with every protein in it,
{{identifiability_unpinned_significant}} with the two-step fit undone and
{{identifiability_l1_significant}} under the L1 penalty. The ranking is not close, and the collinearity
half of it is reproduced on held-out *training* proteins below, which is the part of the argument that
owes nothing to KRAS. The headline is nonetheless sensitive to the choice: refitting on the
{{paired_training_proteins_published}} plus the {{added_paired_proteins}} further training proteins that
have two assays attached — a set that is *not* the survey's {{paired_both_ways}}, since three of the
seven share too few variants to meet the rule and SRC shares none — gives
{{identifiability_sixteen_significant}} of the seven rather than
{{identifiability_paired_significant}}, which is one significant test.

Stating only where the shipped configuration wins would be a choice, so here is the rest. That same arm
predicts KRAS's measured folding better than ours ({{sixteen_folding_accuracy:.3f}} against
{{published_folding_accuracy:.3f}}), and in the cross-validation below it separates marginally better.
On how often both axes point the right way at once, the published readout is
{{published_both_axes_rank}}th of the {{cv_configurations}} arms, getting
{{cv_both_axes_right}} of {{cv_folds}} where the best arm gets {{best_both_axes_right}}. What the
published readout wins on is the collinearity of the two energies and the KRAS exam; what it loses on is
accuracy, by a small margin separation, and that tally. We chose it for the first and the paper's claims
are about the first, but a reader who wants the most accurate folding energy should take a different
arm, and the supplementary table gives all {{cv_configurations}}.

That raises a fair worry, since every result after this section is computed with the arm we chose. It is
answerable, because the rival arm's weights are cached: rescoring the
{{arm_positions:,}} positions of the pocket proteins under the {{arm_other}}-protein readout agrees with
the shipped one at Spearman {{arm_rank_agreement:.3f}} on which positions are functionally costly, and
puts {{arm_quarter_agreement:.1%}} of them in the same costliest quarter — the quantity the position
classes and the pocket ranks are both built from. The chaperone list moves as little: AUROC
{{gla_auroc_functional:.3f}} under the shipped arm and {{gla_auroc_other_arm:.3f}} under the rival. The
arms differ in how collinear their two energies are, which is what the comparison above is about; they
do not differ in what they call functionally costly.

The second is that neither arm is accurate in absolute terms. On this metric — the correlation with the
mean of KRAS's six measured binding energies — a zero-shot ESM-2 log-odds score reaches
{{identifiability_esm2_binding:.3f}} and AlphaMissense {{identifiability_am_binding:.3f}}, both ahead of
every configuration here. The comparison inverts on the folding axis, where we reach
{{identifiability_paired_fold:.3f}} against ESM-2's {{identifiability_esm2_fold:.3f}} and
AlphaMissense's {{identifiability_am_fold:.3f}}. A single score is the better predictor of KRAS binding
and the worse predictor of KRAS folding, and it cannot be both at once for a protein where you do not
already know which question to ask. That, and not accuracy, is what the rest of this paper is about.

It is paid for on the other axis, and the price is not small: against KRAS's measured folding energy
this configuration reaches {{identifiability_paired_fold:.3f}} where every other one reaches about
{{identifiability_all_fold:.3f}}. We take that trade because the decomposition is the point, but a
reader who only wants folding should use the model trained on everything.

Everything so far is an argument from data whose true energies nobody knows. A simulation knows them,
and we ran one expecting it to support this section. It does not, and what it rules out is worth more
than what we hoped it would confirm.

Per variant the arithmetic is not in doubt: a variant measured by an activity assay alone gives one
observation for two unknowns, so its split is undetermined. What the paper relies on is that a model
*shared across proteins* can bridge that — a variant's two energies come from its features, and
proteins measured both ways teach the shared map. So the simulation is built that way: features
determine two energies, one network with two heads predicts them, each protein's assay type decides
which readout its rows pass through, and recovery is scored on proteins the fit never saw.

Given {{simulation_supplied_paired}} paired proteins out of sixty and ample data, the shared predictor
recovers the two energies on held-out proteins at {{simulation_supplied_fold_paired:.2f}} and
{{simulation_supplied_func_paired:.2f}} Spearman — and with **no** paired protein at all it reaches
{{simulation_supplied_fold_none:.2f}} and {{simulation_supplied_func_none:.2f}}. The two recovered
energies are not collinear either way ({{simulation_supplied_corr_none:.2f}} against
{{simulation_supplied_corr_paired:.2f}}). Paired proteins buy nothing there. Starve the fit instead —
{{simulation_sparse_paired}} training proteins and a fifth of the variants, nearer this paper's own
corpus — and they begin to matter for the folding energy ({{simulation_sparse_fold_none:.2f}} to
{{simulation_sparse_fold_paired:.2f}}) while the functional energy and the collinearity barely move
({{simulation_sparse_corr_none:.2f}} to {{simulation_sparse_corr_paired:.2f}}).

The sparse regime also shows the failure mode a collinearity criterion cannot see. There the two
energies really are correlated at {{simulation_sparse_truth:.2f}}, and the fit recovers them at
{{simulation_sparse_corr_none:.2f}} — it *understates* the collinearity by half. A rule that prefers
the arm with the lowest correlation would prefer that fit, and would be preferring the one that has
lost the structure rather than the one that has found it. Neither regime reproduces what the real model
does, where restricting the readout to paired proteins takes the collinearity from
{{cv_collinearity_everything:.2f}} to {{cv_collinearity_published:.2f}}. So
the simulation does not support the claim it was built for, and we report it because of what that
localises: the collinearity this section is about is not forced by the readout's structure, which a
well-specified model escapes without any paired protein. It comes from fitting that structure to real
features and real assays, where the shared map is approximate and the data are thin. The case for
restricting the readout therefore rests on the measurements below and not on a principle.

The rest of this section is measured on KRAS, which is a locked test protein, and a design
choice argued from the exam is a design choice argued in the wrong place. The same question can be asked
on the training side, by holding out one paired training protein at a time and measuring the two energies
there. It gives the same answer: with the readout as published the two energies correlate
{{cv_collinearity_published:.3f}} on a held-out training protein, and with every one of the
{{cv_proteins_everything}} entries in the training table allowed into the readout — the
{{corpus_human_proteins}} human proteins and the {{mega_scale_domains}} mega-scale domains, which every
arm keeps in any case — they correlate
{{cv_collinearity_everything:.3f}} (p = {{cv_collinearity_everything_p:.4f}} paired over the
{{cv_folds}} proteins). The collapse is not a KRAS accident.

What the training side does *not* support is the stronger statement we might have liked to make. The
separation the two configurations achieve on a held-out protein differs by only
{{cv_separation_everything:.3f}} against {{cv_published_separation:.3f}}, which is not significant
(p = {{cv_separation_everything_p:.2f}}), and the unrestricted readout is slightly the more accurate of
the two on both axes. So the case for restricting the readout is a case about collinearity and about
what the functional energy predicts on KRAS, not a case about separation statistics, and we state it
that way.

One more configuration is worth reporting because the argument above invites it. An abundance assay
reads the folded fraction directly, so an abundance-only protein is not degenerate the way an
activity-only protein is: it pins the folding energy and is merely silent about the other. It should
therefore be safe to add, and it is not. Adding the {{cv_abundance_only_proteins}} abundance-only
proteins to the paired thirteen gives the worst configuration we tried on both counts at once — the two
energies correlate {{cv_collinearity_abundance_only:.3f}}, the highest of any arm, and the separation
falls to {{cv_separation_abundance_only:.3f}} from {{cv_published_separation:.3f}}
(p = {{cv_separation_abundance_only_p:.3f}}). Being identifiable in principle is not the same as being
informative in a fit: a protein the readout only ever sees through an abundance assay lets the network
explain it with the folding head alone, leaving the functional head unconstrained there, and enough such
proteins pull the two heads together. We do not have a tighter account than that, and report it as the
clearest case in this work of a reasonable idea failing.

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
{{kras_significant_bonferroni}} survive a Bonferroni correction over the seven tests (Fig. 2a). That
correction is arithmetic within one protein and should be read as such: the seven measurements are six
partners of one library plus its folding energy, their measured values correlate with one another at a
median {{kras_all_pairs_correlation:.2f}} over all twenty-one pairs and
{{kras_partner_correlation:.2f}} among the six binding ones, and the number of independent experiments
behind them is
nearer two — one abundance-type readout and one binding-type — than seven. The same standard this paper
applies to the other decomposition's ten measurements applies here, and with the protein as the unit
KRAS is n = 1. What the seven buy is not seven validations but a check that the result does not depend
on which partner is asked.

Figure 2a cannot shed that caveat, but a second test can stand beside it without one: the same MaveDB
release deposits the library's *raw* fitness alongside the inferred energies — KRAS's abundancePCA and the six
bindingPCA assays, in three sequence blocks each. Scored against those, with no inferred quantity
anywhere in the comparison, the decomposition holds. The experiments support
{{kras_fitness_tests}} tests, not more: the abundance assay is one experiment and is scored once, and
each of the {{kras_fitness_partners_binding}} binding assays contributes one test of whether what it
shows beyond abundance follows the functional energy. (Scoring the abundance assay again inside each
partner's shared variants would report one number {{kras_fitness_partners_binding}} times, which is the
pseudo-replication this paper objects to elsewhere.) The matching energy wins
{{kras_fitness_right_direction}} of the {{kras_fitness_tests}} and wins significantly
{{kras_fitness_significant}} times, on a median of {{kras_fitness_variants:,}} variants each.

The same table carries ESM-2, as Tables S3 and S4 do, and the pattern there is the one the rest of this
paper reports: our folding energy beats the free score on the abundance assay
({{kras_fitness_folding_median:.3f}} against {{kras_fitness_esm2_folding:.3f}},
p = {{kras_fitness_folding_esm2_p:.3f}}), and ESM-2 is ahead of our functional energy on
{{kras_fitness_esm2_ahead}} of the {{kras_fitness_partners_binding}} binding assays. Winning seven tests
here means each energy beats *the other energy*, which is a statement about coherence; on accuracy the
folding half wins and the functional half does not. The folding energy reaches
{{kras_fitness_folding_median:.3f}} against measured abundance where the functional energy reaches
{{kras_fitness_folding_wrong:.3f}}, and the functional energy reaches
{{kras_fitness_functional_median:.3f}} against the binding residual where the folding energy reaches
{{kras_fitness_functional_wrong:.3f}}. The correlations are lower than in Fig. 2a, as they should be —
fitness carries the assay's noise, which MoCHI's fit removes — but the result does not depend on
sharing a model family with the thing it is scored against.

Because the model reports kcal/mol rather than an arbitrary score, it is fair to ask whether they are
the right kcal/mol. On KRAS they are not. Regressing predicted on measured folding energy gives a slope
of {{kras_calibration_slope:.2f}} and a root-mean-square distance from the diagonal of
{{kras_calibration_rmse:.2f}} kcal/mol — where predicting a flat zero for every variant scores
{{kras_calibration_rmse_zero:.2f}} and the *best* constant, the measured mean, scores
{{kras_calibration_rmse_best_constant:.2f}} (Fig. 2d). In absolute units, on a protein outside its
training distribution, the model loses to a constant by a wider margin than the comparison with zero
suggests.

We therefore make no claim for the absolute scale beyond the benchmark it was fitted on, where the error
is {{stability_ours_rmse:.2f}} kcal/mol (Table 1). Everything else in this paper is a claim about
*ordering*, and the energies should be read as two ranked axes carrying the units of the dataset they
were trained on, not as calibrated free energies for a new protein. Calibrating them — per protein,
against a handful of measured variants — is the obvious next piece of work and we have not done it.

Three further held-out proteins are measured both ways without their energies being inferred: CYP2C9,
G6PD and CRX, each with an abundance assay and an activity assay. Here the test is whether abundance
follows the folding energy, and whether what activity shows beyond abundance follows the functional one.
The folding axis holds in all three; the functional axis holds in CRX and G6PD and fails in CYP2C9
(Fig. 2b).

That test asks only whether each energy beats the other one, which is a question about coherence rather
than about accuracy, so the same panel carries a zero-shot ESM-2 log-odds score. The direction is
consistent and it is not all in our favour, but the margins are worth more than the tally.

Our folding energy ranks abundance better than ESM-2 does on {{paired_folding_beats_esm2}} of the
{{paired_proteins_tested}} proteins, and on KRAS as well — four of four — but only
{{paired_folding_beats_esm2_significantly}} of those margins survive the same position-level test the
rest of the paper uses, and the KRAS one is a coin flip ({{kras_folding_vs_esm2_gap:+.3f}},
p = {{kras_folding_vs_esm2_p:.2f}}). The honest statement is that the folding energy is reliably ahead of
a zero-shot score on two of four proteins and indistinguishable from it on the other two. Our functional
energy ranks the activity residual better than ESM-2 on {{paired_functional_beats_esm2}} of the three
(median {{paired_functional_median:.3f}} against {{paired_esm2_functional_median:.3f}}), and on KRAS
binding it is behind as well. So the folding half is the stronger one but not by much, the functional
half is behind a free score, and the case for the decomposition is the one the next section makes: a
single score cannot be asked the two questions separately, whatever its accuracy on either. CRX is there because the survey described below found it, which means it joined the test
side after the split had been written and was never re-grouped with its relatives. Under the same
homology rule used for the split, {{crx_relatives_in_training}} proteins in the training *table* are
related to CRX — other homeodomain transcription factors — so the hole in the split is real. What saves
the result is narrower and more absolute than a homology argument: as the next section sets out, the
model is fitted on the {{paired_training_proteins_published}} paired proteins and the mega-scale domains
only, and {{crx_relatives_in_readout}} of CRX's relatives is among them. Those seven proteins never enter
the fit at all, so there is nothing about CRX to remove. We confirmed this by refitting with them
excluded and obtained the same rows and, to within run-to-run noise, the same numbers
({{crx_folding_published:.3f}} against {{crx_folding_refitted:.3f}} on the folding axis), which is a
check on the plumbing rather than an ablation, and we report it as such. The {{crx_relatives_in_training}}
relatives would matter to a model fitted on the whole table, and this one is not.

### A single score has one answer, but two numbers leaning apart is not the claim

The claim is not that these energies are more accurate than a good single predictor; it is that a single
predictor cannot be asked the question at all. Call a predictor's *preference* on a protein how much
better it tracks the folding measurement than the functional one. A single score has exactly one
preference per protein, because it has one number per variant; a decomposition has two, and they can
differ.

On KRAS ours are {{preference_folding_energy:+.3f}} for the folding energy and
{{preference_functional_energy:+.3f}} for the functional one — opposite directions, a spread of
{{preference_spread:.3f}} — against ESM-2's single preference of {{preference_esm2:+.3f}} and
AlphaMissense's {{preference_alphamissense:+.3f}} on the same substitutions, where ESM-2's log-odds
correlate {{kras_esm2_folding:.3f}} with measured folding and {{kras_esm2_binding:.3f}} with measured
binding. Across the {{preference_proteins}} held-out proteins where this can be measured the two
energies lean opposite ways on {{preference_opposite}}; on CYP2C9 they both lean towards folding, and
the decomposition tells the two questions apart there by a margin rather than by a sign (Fig. 2c).
ESM-2's near-zero preference on KRAS, meanwhile, is a coincidence of that protein and not a property of
single scores: across the same four its one preference runs from {{esm2_preference_low:+.3f}} to
{{esm2_preference_high:+.3f}}. What holds for every single score on every protein is only this — the one
number it gives is the one answer it has.

Which is close to a tautology, and on its own it credits the decomposition with nothing. Two numbers
that lean apart are easy to come by: relative solvent accessibility and the language model's positional
entropy are untrained, require no paired data and no identifiability argument, and on KRAS they lean
apart further than our energies do ({{trivial_pair_burial:+.3f}} and {{trivial_pair_entropy:+.3f}}, a
spread of {{trivial_pair_spread:.3f}} against our {{preference_spread:.3f}}). The claim has to be about
whether each number tracks the measurement it is supposed to, and the held-out exam of the previous
section answers that one axis at a time, with different answers.

On the folding axis the decomposition is clearly ahead: burial passes
{{trivial_pair_folding_passes}} of the three tests where the folding energy passes all three, and
reaches a median {{trivial_pair_folding_median:.3f}} against measured abundance where the folding energy
reaches {{paired_folding_median:.3f}}. On the functional axis it is not ahead at all. Untrained
positional entropy passes {{trivial_pair_functional_passes}} of three where our functional energy passes
two, at a median {{trivial_pair_functional_median:.3f}} against {{paired_functional_median:.3f}}; on
CYP2C9, the protein where our functional axis fails, entropy succeeds. So two numbers leaning apart is
cheap, two numbers that each predict their own measurement is not — but the half of our decomposition
that earns that description is the folding half. The functional energy's case rests on being the term a
thermodynamic readout *defines*, with the units and the additivity that follow, not on being more
accurate than a conservation score.

Stated plainly, and visible in the same figure: AlphaMissense predicts KRAS's measured binding better
than our functional energy does ({{alphamissense_binding:.3f}} against {{kras_binding_func_energy:.3f}}).
Accuracy on a single measurement is not what the decomposition buys.

### Energies add, which is why the decomposition is worth having for combinations

Free energy is additive on its own scale; a fitness readout is not, because an assay saturates. Two
separate claims follow from that, and they are easy to run together, so we keep them apart.

The first is about the readout and not about the network. It also rests on an assumption that has to be
stated: inverting the readout needs the library's wild-type folding and functional energies, which its
scores cannot supply because they carry no absolute anchor. We assume 0.8 and 1.0 kcal/mol. The result
is not flat in that choice — at 2.0 kcal/mol, where the model's own parameter initialises, the figures
below fall to {{doubles_r2_abundance_at_two:.3f}} and {{doubles_r2_binding_at_two:.3f}} — while the
fitness route it is compared with does not move at all, because a monotone link is fitted either way.
The comparison therefore reads one way only in the assumption's favour, and the sweep is in the
supplement so a reader can see where it turns.

On PSD95's PDZ3 domain, where one variant library was measured both for abundance and for binding, each
single mutant's two energies are obtained by inverting the readout on its *measured* single-mutant
fitness — no network is involved and no double
mutant is used — and the doubles are then predicted by adding the two singles' energies and pushing the
sums back out through the readout. That reaches R² {{doubles_r2_abundance_energies:.3f}} on
{{doubles_n_abundance:,}} held-out abundance doubles and {{doubles_r2_binding_energies:.3f}} on
{{doubles_n_binding:,}} binding ones. What it establishes is that the thermodynamic form we fit *through*
is the scale on which mutations combine; it says nothing about whether the predictor is accurate.

Summing the *measured* single-mutant fitnesses instead gives R²
{{doubles_r2_abundance_fitness:.3f}} and {{doubles_r2_binding_fitness:.3f}}, worse than predicting the
mean. That contrast is not worth much and we do not rest anything on it: adding two fitness values
roughly doubles their magnitude, while the energies pass through a readout that ends in a saturating
curve, so the two routes differ by a link function and not only by a scale. The comparison that isolates
the link is to give the fitness sum a monotone one, fitted out of fold so that no double mutant is
scored by a curve that saw it. Given that, the fitness sum reaches
{{doubles_r2_abundance_fitness_monotone:.3f}} and {{doubles_r2_binding_fitness_monotone:.3f}} — ahead of
the energies on both assays (Supplementary Fig. S1b).

Ordering settles it more simply, because a monotone link cannot change a rank correlation and so
neither side needs one. Comparing the summed energies with the summed measured fitness, each as it
comes, gives {{doubles_spearman_abundance_energies:.3f}} against
{{doubles_spearman_abundance_fitness:.3f}} on abundance and
{{doubles_spearman_binding_energies:.3f}} against {{doubles_spearman_binding_fitness:.3f}} on binding:
indistinguishable, with the fitness sum marginally ahead both times.

So the claim this panel supports is narrower than the one we first drew from it. The thermodynamic form
is a good monotone link for combining mutations, and any monotone link fitted on the data does as well:
what the readout provides is not a better link but a *pre-specified* one, fixed by the physics before any
double mutant is seen, where the alternative has to be learned from double mutants of the protein in
question. For a protein nobody has measured twice over, that difference is the whole point; as a claim
about accuracy on this library, there is nothing in it.

The second claim is about the model, and it is the weaker of the two. On the published double-mutant
benchmark of {{doubles_domains}} held-out domains our summed singles reach
{{doubles_ours_additive:.3f}} Spearman pooled over all doubles — the convention that benchmark uses,
and not the median-per-domain convention of Table 1 — {{doubles_our_rank}}th of
{{doubles_entries}} entries, behind SPURS'
{{spurs_doubles:.2f}} predicting doubles directly, MutateEverything's {{mutate_everything_doubles:.2f}}
and SPURS' {{spurs_doubles_additive:.2f}} summed, ahead of ThermoMPNN's
{{thermompnn_doubles_additive:.2f}} (Supplementary Fig. S1a). That figure is comparable with the
published ones because it is scored on the rows they are scored on, and those rows are not all double
mutants: {{doubles_synonymous:,}} of them ({{doubles_synonymous_share:.1%}}) carry a synonymous second
substitution, which the benchmark counts and which is easier to predict. On the
rows that really are double mutants our summed singles reach {{doubles_ours_genuine:.3f}}, and that is
the number to hold if the question is double mutants rather than the leaderboard. One caveat belongs with that table: the
row usually quoted as the additive ceiling, {{doubles_ceiling:.3f}} from summing measured singles, is
computed on the {{doubles_ceiling_rows:,}} doubles whose components were both measured, while every
predictor is scored on all {{doubles_total:,}}; on the matched subset ours scores
{{doubles_ours_matched:.3f}}, so the distance to the ceiling is larger than the column suggests.

### The functional class matches annotations the model was never trained on

Averaging each position's nineteen substitutions and taking the top quarter of each energy sorts every
position into structural, functional, both, or tolerant. Against Swiss-Prot's annotated residues — the
{{uniprot_annotated_active}} active sites, {{uniprot_annotated_binding}} non-metal binding sites and
{{uniprot_annotated_site}} other annotated residues that fall inside these proteins, none of which the
model sees — functionally costly positions are enriched
{{enrichment_functional:.2f}}-fold and positions costly on both axes {{enrichment_both:.2f}}-fold, while
structurally costly positions are *depleted* to {{enrichment_structural:.2f}} and tolerant ones to
{{enrichment_tolerant:.2f}} (Fig. 3a). A single score cannot produce that pattern for a structural
reason rather than an empirical one: with one ranking there is only one direction to move in, so two
classes cannot sit on opposite sides of 1. Where a single score *can* be compared directly — ranking a
drug's pocket inside its own protein — the functional energy places the pocket ahead of ESM-2's log-odds
in {{pockets_beating_esm2}} of {{pockets_compared_with_esm2}} pockets.

One number here is a choice rather than a measurement. A position counts as costly when it is in the
worst quarter of an energy within its own protein, and a quarter is a default: tightening it to a tenth
raises the functional enrichment to {{quantile_tight:.1f}}-fold and loosening it to a median split
lowers it to {{quantile_loose:.2f}}. The *direction* survives up to a cut of
{{quantile_direction_holds:.1f}}, which is the claim to keep; the figure of
{{enrichment_functional:.1f}} is tied to the quarter and should be read that way. The structural
class's depletion is thinner still than the enrichment: it rests on
{{annotated_in_structural}} annotated positions.

Fisher's test treats the {{site_map_positions:,}} positions as independent and they are
{{site_map_proteins}} proteins' worth, so the figure to weigh is not its p-value but how far the effect
moves when any one protein is dropped. The annotations sit on only
{{enrichment_jackknife_proteins}} of those proteins — dropping any of the rest cannot change anything —
so the jackknife is over those {{enrichment_jackknife_proteins}}: the functional enrichment stays
between {{enrichment_functional_low:.2f}} and {{enrichment_functional_high:.2f}} and the structural
class stays depleted throughout ({{enrichment_structural_low:.2f}} to
{{enrichment_structural_high:.2f}}). No single protein carries it.

One curation choice governs this comparison and it is worth stating before the numbers. Metal-binding
positions are excluded, as they are from the structural evidence below and for the same reason: a
residue holding a structural zinc is annotated as a binding site and is not a statement about function.
It is not a small choice here, because almost half the annotation these proteins carry is metal —
{{uniprot_metal_in_map}} of the {{uniprot_annotated_total_in_map}} annotated positions inside the map,
{{uniprot_zinc_in_map}} of them zinc. Keeping them would move the strongest class from
the functional one to the mixed one ({{enrichment_functional_with_metals:.2f}}-fold functional against
{{enrichment_both_with_metals:.2f}}-fold mixed), which is a fact about what UniProt annotates rather
than about the decomposition.

The control this invites is whether the decomposition is needed for the result at all: burial says what
is structural and a language model's log-odds say what is conserved, so classes built the same way from
those two features, on the same {{site_map_positions:,}} positions and judged against the same
annotations, are the baseline. On the four classes it gets the functional half and not the structural
one: its functional class is enriched {{control_trivial_functional:.2f}}-fold against ours at
{{control_ours_functional:.2f}}, and its structural class is not significantly depleted
({{control_trivial_structural:.2f}}-fold) where ours is ({{control_ours_structural:.2f}}-fold). Those
p-values come from a within-protein permutation that keeps each protein's class sizes and shuffles
which positions carry them, rather than from the Fisher test this section has just said not to trust:
ours is depleted at the smallest p two thousand draws can return, below
{{permutation_floor:.4f}}, and the baseline's at p = {{permuted_trivial_structural_p:.2f}}, while both
functional classes are enriched below that same floor.

That comparison flatters the decomposition, and the reason is in how the classes are built. A position
is *structural* when the folding axis calls it costly **and the functional axis does not**, so the
class is a subtraction and a method whose two axes overlap more will subtract more. Asking the same
question of each axis whole — the entire folding-costly quartile, and the entire functionally costly
one — removes that interaction and gives a different answer. Our functionally costly quartile is
enriched {{axis_ours_functional:.2f}}-fold against the baseline's {{axis_trivial_functional:.2f}}, so
the functional axis genuinely finds annotated residues better than conservation does. Our folding-costly
quartile is enriched {{axis_ours_folding:.2f}}-fold and the baseline's {{axis_trivial_folding:.2f}}: it
is *enriched*, not depleted, and burial is marginally better at it than we are. The depletion of the
structural class is therefore real as a property of the classes and should not be read as the folding
axis being specifically structural. What this evidence supports is the functional axis; the folding
axis earns its place elsewhere, against measurements rather than annotations, where it is far ahead of
burial.

Two things temper this. The enrichment rests on sparse evidence — of the
{{uniprot_annotated_in_map}} annotated positions that fall inside the mapped proteins at all, only
{{annotated_in_functional_class}} are in the functional class — so the denser check below is the one to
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
protein, five of which — BRAF, HMGCR, BTK, PPARG and ABL1 — are on the training side of the split,
though as the Methods sets out the fit never sees them either, and no training label anywhere marks a
pocket. Taking only the pockets named before the analysis was run:
{{pockets_active_significant}} of {{pockets_active}} active-site pockets sit significantly among the
positions the model calls functionally costly, but only
{{pockets_allosteric_prelisted_significant}} of {{pockets_allosteric_prelisted}} allosteric ones. Those
are the counts a conventional analysis gives; Fig. 3c and d report the stricter test described next, so
their titles carry smaller numbers. Those are {{pockets_prelisted}} tests of one hypothesis, so the uncorrected tally
overstates them: controlling the false discovery rate across the pre-listed family at 5% leaves
{{pockets_prelisted_significant_bh}}, and Bonferroni leaves
{{pockets_prelisted_significant_bonferroni}}.

Those tallies are what a conventional analysis gives, and we do not believe them. That test compares a
pocket's residues with the rest of its protein as though they were that many independent positions, and
a pocket is the most spatially correlated set of residues one could choose: they touch each other and
share a burial regime. The null that respects this draws *patches* instead — every compact set of the
same size in the same protein, a seed residue with its nearest neighbours by alpha-carbon distance,
enumerated rather than sampled. A random patch sits at percentile
{{pockets_spatial_patch_median:.2f}}, systematically below the midpoint in every one of the
{{pockets_spatial_tested}} proteins, which is itself why this is the right null: a compact set of
residues is more functionally costly than a scattered one before any pocket is considered.

Against that null, {{pockets_spatial_significant}} of the {{pockets_spatial_tested}} pre-listed pockets
remain significant where the residue-level test called {{pockets_spatial_as_published}} significant. The
eight active-site pockets that survive are the strongest eight and the one allosteric pocket is MEK1's.
No correction is applied to this family and none can be: the smallest p the null can return is one patch
in a protein's length, {{pockets_spatial_best_p:.3f}} here, which no procedure over
{{pockets_prelisted}} tests would pass. So the two families are reported separately and neither is
combined with the other — the comparison to read is pocket against patch, uncorrected, and the
residue-level tallies above stand only as what the usual test would have claimed. A further
{{pockets_exploratory}} pockets were examined after the fact, two of them significant; including those
would raise the allosteric tally to {{pockets_allosteric_significant}} of {{pockets_allosteric}}, which
is why we keep them separate.

The clearest failure is among those three. SHP2's allosteric tunnel sits at percentile
{{pocket_shp2_percentile:.3f}} where random is 0.5 — its protein has no deposited structure here, so
the patch null could not be built for it and only the residue-level test applies: it maintains an
autoinhibited conformation rather than performing chemistry, and a folded-and-functional model has no
term for that. Allosteric sites are where this method is weakest, and the pre-listed count is the
honest measure of how weak.

### Ranking which variants a drug rescues, without the mechanism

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
each draw and resampling whole positions rather than variants, the functional energy is ahead by
{{gla_gap_over_esm2:.3f}} AUROC at a one-sided p of {{gla_gap_p:.3f}}: **not significant**, and we do not
claim it. What the same test does establish is the two comparisons further down the list — the functional
energy beats the zero-parameter baseline (gap {{gla_gap_over_baseline:.3f}}, p = {{gla_gap_baseline_p:.3f}})
and our own folding energy (gap {{gla_gap_over_folding:.3f}}, p = {{gla_gap_folding_p:.3f}}). Against a
language model of this size, matching it is all the data supports.

What this does *not* show is that the decomposition identified the mechanism, and the distinction
matters — the more so because the pharmacology predicts the opposite of what we find. Migalastat is a
pharmacological chaperone: it works by stabilising the fold, so the axis that should separate
responders is the folding one, and our folding energy is the *worst* of the four scores tested
({{gla_auroc_folding:.3f}}, behind even the zero-parameter baseline's
{{gla_auroc_baseline:.3f}}). What ranks the list is the functional energy, which on a chaperone's
response list is standing in for severity rather than for mechanism. Rescued variants are milder on every axis at once — folding energy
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

Two things about that last step. It is not a filter on the step above it but a change of object: the
earlier counts come from the release's metadata and this one from the model's label tables, which see
different proteins. Counted the survey's own way the answer is the same number,
{{survey_paired_both_ways}} of {{survey_curated}}, but not the same proteins — the survey's set contains
KRAS, whose fitness it can read, and not PTEN, whose activity assay it cannot. And the threshold itself
is a choice: {{threshold_at_200}} proteins clear 200 variants and {{threshold_at_1000}} clear 1,000, so
the headline is not perched on a cliff, but it is not derived from anything either. We use 500 because
a few hundred shared variants is where a per-protein readout stops being fitted on noise, and we report
the sweep so that a reader can take a different view.
{{paired_training_proteins}} of those are on the training side; the rest are the held-out proteins the
previous sections tested on, and so are unavailable for training by construction.

The model here already uses {{paired_training_proteins_published}} of them, and adding the rest does not
help. The four training-side proteins that meet the rule and are not used (ASPA, DLG4, KCNE1 and MLH1)
can simply be added, and doing so moves the separation on a held-out protein from
{{cv_published_separation:.3f}} to {{cv_separation_qualifying:.3f}}, which is not a significant change
(p = {{cv_separation_qualifying_p:.2f}} paired over the {{cv_folds}} proteins), while making the two
energies measurably more collinear, {{cv_collinearity_published:.3f}} to
{{cv_collinearity_qualifying:.3f}} (p = {{cv_collinearity_qualifying_p:.3f}}). An earlier version of
this analysis fitted one model per fold rather than {{cv_seeds}} and reported that separation drop as
significant; it is not, and the difference between those two readings was seed noise. The claim the
section needs is only that the four do not help, and that is what the data support.

{{cv_configurations}} readout configurations were compared by leaving one paired
protein out at a time, {{cv_seeds}} models averaged per fold — on training proteins only. That is what
this exam contributes: it is an assessment the locked test set plays no part in. It is not how the
configuration was chosen, which was done with KRAS in view, as the section above states. The one the model uses does not separate best
({{cv_published_separation:.3f}}): the leading alternative is ahead by
{{cv_best_alternative_difference:.3f}}, which is not a significant difference
(p = {{cv_best_alternative_p:.2f}}), and the whole spread between configurations
({{cv_configuration_spread:.3f}}) is smaller than the standard deviation between *proteins* under the
published one ({{cv_protein_spread:.3f}}), which is the third widest of the seven (Fig. 5c). This exam is therefore not what chose the readout —
collinearity did, as the section above sets out — and it is reported because a configuration comparison
that cannot separate its candidates is worth knowing about. The aggregate also hides which axis is doing the
work: averaged over held-out proteins the folding gap is {{cv_mean_gap_fold:.3f}} and the functional gap
only {{cv_mean_gap_func:.3f}}, and both axes point the right way on {{cv_both_axes_right}} of the
{{cv_folds}} proteins. Tested across the folds the folding axis holds (p = {{cv_gap_fold_p:.4f}}) and the
functional axis does not (p = {{cv_gap_func_p:.2f}}), which with {{cv_folds}} proteins is as much a
statement about power as about the axis, and is discussed below. Nor does any configuration differ from
any other on the functional axis — the smallest p any of them reaches against the published readout is
{{cv_functional_gap_min_p:.2f}} — so this comparison is in substance a folding-axis comparison, and
nothing in it bears on the half of the decomposition that is harder to get right. Adding ProteinGym's activity-only proteins does not
improve the separation either, though it does lift the functional energy's accuracy on KRAS binding
(from {{binding_accuracy_baseline:.3f}} to {{binding_accuracy_with_activity:.3f}}, still short of a
single ESM-2 score's {{kras_esm2_binding:.3f}}).

We take this as the useful negative result of the paper, with one caveat about its scope that the
configuration comparison makes necessary. The architecture, width and depth are the same in every arm,
but the weights are not held fixed: each arm is a fresh fit on a different set of rows, and the arms
differ by as much as a sixty-fold change in training data. So the claim is the narrow one: within this model, adding the paired proteins that exist does not help, because the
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
{{galpern_their_dark_max:.2f}} and are negative on two of the five (Supplementary Fig. S2). Those
{{galpern_functional_measurements}} measurements are not {{galpern_functional_measurements}} independent
tests: they come from {{galpern_functional_proteins}} proteins, several partners of the same protein at a
time. With the protein as the unit the result is unanimous but small — all
{{galpern_functional_proteins}} go our way, a sign test p of {{galpern_functional_protein_p}} — so the
honest reading is a consistent direction on three proteins, not a significant margin. The likely reason is supervision: their decomposition subtracts a physical folding term from
an evolutionary score with nothing pinning the remainder, while the functional energy here is pinned by
activity assays. Their paper does not run this test, so this is a new comparison rather than a failure
to reproduce them.

That comparison is also the most favourable one available to us, and the fair version is a draw. Their
second term is a residual and is not meant to be read on its own — it correlates negatively with
measured folding — whereas an activity assay sees folding and function together, so what belongs beside
our functional energy is their *combined* prediction. Against that, the median is
{{galpern_functional_ours:.3f}} to {{galpern_total_functional:.3f}} and we are closer on
{{galpern_total_wins}} of {{galpern_functional_measurements}}. So the claim that survives is narrow and
about their second term specifically: it cannot be read alone, where ours can. On predicting the
measurements, the two methods are even.

The same table carries a third column and it does not flatter us. A single ESM-2 log-odds score, which
costs nothing and is not a decomposition at all, reaches a median {{galpern_esm2_functional:.3f}} on
those same {{galpern_functional_measurements}} activity and binding measurements against our
{{galpern_functional_ours:.3f}}, and is ahead of the functional energy on
{{galpern_esm2_ahead}} of them. We are better than the other decomposition's second term and worse than
a language model, on the axis this paper is about. That is the state of the art as we measure it, and
the case for the decomposition has to rest on what a single score cannot do — answer the two questions
differently — rather than on accuracy, which is the argument the rest of this paper makes.

Two proteins in that set, TP53 and SPOP, have no abundance assay of their own, so those rows compare
accuracy rather than separation; on p53 our own folding energy outperforms our functional one, which is
what an activity assay that also sees folding looks like.

---

## Table 1 · Folding stability in kcal/mol, on the published mega-scale split

{{mega_test_mutations:,}} mutations of {{mega_test_domains}} held-out domains, scored with the split
published alongside ThermoMPNN so that the rows sit beside the published ones without re-running them.
"Decontaminated" additionally removes the mega-scale domains homologous to this work's own locked test
proteins; the two-energy model's kcal/mol rows come from that decontaminated set, so every result
elsewhere in this paper inherits it. The two fitted rows of ours are fitted on the published training
and validation domains and on nothing else, which is the material the published rows are fitted on too;
the first row has no parameters to fit. The published figures are quoted rather than re-measured: ThermoMPNN's pooled
Spearman and RMSE from its own table, its median per domain from SPURS' re-run of it, and SPURS' two
figures from its supplement, which reports no RMSE.

The model is behind both specialised architectures on every metric all three report.

| Model | Spearman | Median per domain | RMSE (kcal/mol) |
|---|---|---|---|
| Burial × language-model log-odds, zero parameters | {{stability_baseline_spearman:.3f}} | {{stability_baseline_median:.3f}} | not in kcal/mol |
| Ours, comparable training set | {{stability_ours_comparable_spearman:.3f}} | {{stability_ours_comparable_median:.3f}} | {{stability_ours_comparable_rmse:.3f}} |
| **Ours, decontaminated** | **{{stability_ours_spearman:.3f}}** | **{{stability_ours_median:.3f}}** | **{{stability_ours_rmse:.3f}}** |
| ThermoMPNN (published) | {{thermompnn_spearman:.3f}} | {{thermompnn_median_per_domain:.2f}} | {{thermompnn_rmse:.3f}} |
| SPURS (published) | {{spurs_spearman:.3f}} | {{spurs_median_per_domain:.2f}} | not published |

It is well ahead of the zero-parameter baseline, which is the only comparison this table supports in
our favour: predicting folding stability accurately is not what the method is for, and the row is here
so that the rest of the paper can be read against a known reference point. Keeping the exam clean costs {{decontamination_cost_pooled:.3f}} Spearman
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
energies against both predicted energies and against a zero-shot ESM-2 score, with the gap between the
two energies and its position-level bootstrap. ESM-2 is ahead of the energy that should win on six of
the seven rows.
(b) Every held-out protein measured both ways, folding axis and functional axis. (c) How differently each predictor answers "is the fold broken" and "is the binding
broken". (d) Predicted against measured folding energy on KRAS, in kcal/mol, with the diagonal dashed:
the ordering transfers, the absolute scale does not.

**Figure 3 · The position classes against annotations the model was not trained on.** (a) Enrichment
for Swiss-Prot active and binding sites; above 1 is enrichment, below 1 depletion. (b) The same classes
against ligand, peptide and nucleic-acid contacts from co-crystal structures, which are denser and
independently derived. (c) Active-site and (d) allosteric pockets of marketed drugs, each ranked within
its own protein by functional cost, where 0.5 is random. A filled mark is a pocket that beats its own
protein's compact patches at p < 0.05, uncorrected, which is the test the text argues for; pockets added
after the analysis was run are drawn in italics for completeness, never filled and never counted in the
panel titles.

**Figure 4 · Which variants a pharmacological chaperone rescues.** (a) Ranking α-galactosidase A's
labelled substitutions by each score, nothing fitted, with 95% bootstrap intervals over whole
positions. The intervals
overlap, so the comparison is made on the same resampled variants for both scores; that paired
difference is printed under the axis. (b) The two predicted energies of the variants the drug rescues
against those it does not, with each group's median marked.

**Figure 5 · How much paired data exists.** (a) What survives from the public corpus, step by step.
(b) Variants carrying both readouts, per candidate protein, against the threshold identifiability
requires — counted from the model's own label tables, which is why PTEN appears here although the survey
in (a) cannot see its activity assay. (c) The {{cv_configurations}} readout configurations, each scored by
holding out one paired training protein at a time. Two quantities per configuration: how correlated the
two predicted energies are on the held-out protein, where low is good, and the separation they achieve
there, where high is good. The separation barely distinguishes the configurations; the correlation
distinguishes them cleanly, and the configuration the model uses has the lowest.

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

What this work adds is not a more accurate score. On folding stability our model is behind the
specialised architectures it is benchmarked against (Table 1), and on predicting KRAS's binding a
general pathogenicity predictor does better. What it adds is an output that can be *asked which
mechanism is broken*, for a protein nobody has measured, and evidence that the answer is right often
enough to be useful: on the one protein where both energies have been measured and on that protein's
raw fitness, on three more measured two ways, against independent structural annotation, and on an
approved drug's own response list.

The method's boundaries are visible in the same results, and are worth stating plainly.

The absolute scale does not transfer. On a protein outside the training distribution the folding energy
in kcal/mol loses to the best constant, so the units are the training set's units and the claims are
about ordering.

The allosteric pockets are the weakest external check, and SHP2 is the wrong test rather than a clean
failure: SHP099 binds the autoinhibited state and mutations in that tunnel *activate* SHP2, so a model
trained to predict loss of function is being asked the wrong question there. The honest statement is
that this work does not model conformational switching — a three-state readout of the kind Otwinowski
fitted could — and that allosteric sites are where the pre-listed hit rate is lowest.

The functional axis is the weaker of the two, and the clearest statement of how much weaker is the
leave-one-protein-out exam on the {{cv_folds}} paired training proteins. Holding each out in turn, the
folding axis points the right way on {{cv_gap_fold_positive}} of {{cv_folds}} and holds across them at
p = {{cv_gap_fold_p:.4f}}; the functional axis points the right way on {{cv_gap_func_positive}} and
**does not**, at p = {{cv_gap_func_p:.2f}}, with a mean gap of {{cv_mean_gap_func:.3f}} against the
folding axis's {{cv_mean_gap_fold:.3f}}.

Two of the {{cv_folds}} folds have negative separation, and they are CCR5 and CXCR4 — the two proteins
this Discussion already identifies as supervised by conformation-dependent antibody selections, which
the survey's own rule excludes where it is applied. Applying that rule here rather than only there
leaves {{cv_folds_without_antibody}} folds, a mean functional gap of
{{cv_gap_func_mean_without_antibody:.3f}}, and p = {{cv_gap_func_p_without_antibody:.3f}}. We report
both numbers because the exclusion is defensible but was not decided before the result was seen: on
every protein the model trains on, the functional axis does not hold across folds; on the proteins
whose activity assays are activity assays, it does. With {{cv_folds}} proteins either test has little
power, and the held-out results in Fig. 2 should be read with that in mind. The same weakness shows up
in the specific cases: the functional axis is not significant on CYP2C9, and on the chaperone list it
works as a severity score rather than as a mechanism detector.

Two assumptions in the readout are not tested here. The first is two-state folding. A protein that
populates a partly folded intermediate, that depends on an obligate partner, or that must traffic to a
membrane does not have one folded fraction, and the readout silently attributes whatever that costs to
whichever energy the assay happens to see. Several of the paired training proteins are membrane
receptors, so this is not a hypothetical. The second concerns the activity term rather than the abundance one.
{{assay_arguable_dropped}} of the paired training proteins are supervised in part by conformation-
dependent antibody selections, which the readout treats as activity assays although they report surface
presentation as much as function — so for those proteins the second energy is partly absorbing
something the first should carry. The inconsistency is real and worth naming: the survey applies this
rule and excludes the insulin receptor's equivalent antibody sets (Table S1), while the model's own
training table, assembled earlier, keeps CCR5's and CXCR4's. We did not rebuild the model to match,
because the refit that drops them is reported above and moves nothing; refitting the
readout without them leaves the held-out results where they were ({{assay_significant_as_published}} of
{{assay_tests}} KRAS gaps significant as published, {{assay_significant_dropped}} without them), which
is reassuring but is a robustness check and not a validation of the assumption.

A third caveat concerns the features rather than the readout. Every residue enters the model through
ESM-2's representation, and ESM-2 was pretrained on UniRef — which contains the test proteins'
sequences, and in most cases their close homologues. Holding a protein out of our training labels does
not hold it out of the language model's pretraining, so the splits in this paper control label leakage
and not representation leakage. No sequence-based predictor built on a pretrained protein language model
escapes this, including the published decompositions we compare against, but it means the held-out
numbers describe performance on a protein whose family the representation has seen, which is the
realistic case and not the hardest one.

The survey makes the next step concrete rather than aspirational. More *human* proteins will not come
from the existing corpus — we counted, and the count is of the {{mavedb_human_current}} human sets of the
{{mavedb_score_sets:,}} in the release. Nothing in the readout requires a human protein, and the
mega-scale rows that supply its kcal/mol anchor are not human, so a non-human paired library would
count; none was surveyed here and that is a gap in the survey rather than a claim about the world. The
proteins that would help will come from experiments of a particular shape: the same variant
library measured for abundance and for activity, as ddPCA does. A dozen such experiments on unrelated
proteins would do more for this method than any amount of architecture.

The survey has a limit of its own that is worth stating, because it bounds the ceiling we report in the
safe direction, and PTEN is the example. The survey's listing is built from the release's own target
mappings and keeps only the current version of each set, so a score set that carries no UniProt mapping
there is invisible to it — and the PTEN activity assay this model trains on, the lipid-phosphatase
screen, is one of those: it is not among the 748 sets the survey can see at all. PTEN does reach the
survey's candidate list, through its abundance assays and two further sets *titled* as activity, and is
then correctly dropped at curation because those two turn out to be imaging of GFP-tagged protein, which
is an abundance readout under an activity title. The net effect is that the survey cannot pair a protein
the model does pair. Fig. 5b shows PTEN above the threshold because that panel is counted from the
model's own label tables rather than from the survey, and the two are not the same object.

KRAS is the mirror image and we count it no better. Its abundancePCA and six bindingPCA assays are in
the release, share thousands of variants, and are what the held-out test above is now scored against —
but they are deposited in three sequence blocks each, and only the energies MoCHI fitted to them were
ever ingested into the label tables the threshold step counts from. So KRAS clears the rule and does not
appear in the figure either. Between the two, the true number of usable paired proteins is at least two
higher than the figure we give, and still small enough that the conclusion stands.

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

Nothing on the test side reaches training: counted over the proteins the fit actually sees rather
than over the contents of a file, {{test_proteins_in_training}} locked test proteins appear in them. A
test injects one and confirms the count rises, because a check that filters out the thing it looks for
cannot fail.

What that grouping guarantees is narrower than "every relative on one side", and the difference should
be stated rather than implied. Set cover does not follow chains: a protein related to a group's
representative joins it, but two proteins can be relatives of each other without sharing a
representative. Measured against an independent mmseqs clustering at the same identity threshold,
{{clusters_spanning_split}} clusters contain proteins from both sides, covering
{{test_proteins_with_a_training_relative}} of the {{test_proteins_total}} locked test proteins. We keep
the grouping because single linkage chains multi-domain proteins into unusable groups of hundreds, but
the guarantee is "no test protein's own group reaches training", not "no test protein has a relative
there". Of the proteins this paper's results rest on, KRAS clusters only with HRAS and CYP2C9 only with
CYP2C19 — both on the test side — G6PD and GLA with no split protein at all, and CRX with several
training proteins, which the Results discusses where CRX appears.

For the mega-scale stability data the published split is kept. Domains homologous to a locked test
protein are removed from its training and validation sides ({{decontaminated_removed}} of the
{{decontaminated_found}} found; the other four are on
the mega-scale test side, where removing them would change the benchmark rather than clean the training
set).

The two models in this paper have separate training sets, and one question about that is worth settling
explicitly. The folding-stability model behind Table 1 is fitted on the published mega-scale training and
validation domains and on nothing else, which is the same material ThermoMPNN and SPURS are fitted on, so
that row is comparable with theirs. The two-energy model draws on the human corpus described above but
is fitted on a small part of it, for the reason the next section gives.
{{mega_test_related_to_training}} of the {{mega_test_domains}} mega-scale test domains do have a relative
in that human corpus — small domains of large signalling proteins, mostly — but no result in this paper
evaluates the two-energy model on a mega-scale domain, so the overlap does not reach any number reported
here. We state it because the two training sets invite the question.

### Features

Inverting the readout on a library's own measured fitness, which the additivity section does, requires
that library's wild-type folding and functional energies; its scores carry no absolute anchor, so these
are assumed at 0.8 and 1.0 kcal/mol and the sensitivity is reported in Table S10.

Each residue is represented by ESM-2 650M's embedding (1,280 dimensions) at a pinned Hugging Face
revision, read in half-overlapping windows of 1,022 residues with each residue taken from the window
where it is most central. Nine further features enter the model: relative solvent accessibility,
pLDDT, contact counts within 8 Å and 12 Å, half-sphere exposure up and down, and three quantities from
the same language model — the log-odds of the substitution against the wild type, the wild type's own
log-probability, and the position's entropy.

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

### Why the readout is fitted on paired proteins only

From an assay that sees only the product of the two energies, a low reading can mean "did not fold" or
"folded but inactive", and any split giving the same product fits equally well. Trained on every
protein the two predicted energies come out nearly the same number, and two standard remedies — an L1
penalty on the functional energy, and letting activity rows move the folding term — do not fix it. Those
comparisons are in Results, each fitted under the settings above and scored on the same held-out
protein.

The decomposition is identifiable only for a protein measured **both** ways, so the label rows are
restricted to such proteins, alongside all kcal/mol rows. Identifiability comes from a *variant* measured
both ways, not merely from a protein with two assays attached, so a protein counts only when at least 500
of its variants carry both readouts.

That rule is the criterion this paper defends, and it is not the criterion that produced the published
model, which a reader comparing the two numbers would otherwise have to guess at. The model was fitted
before the survey existed, on the {{paired_training_proteins_published}} proteins whose two assays had
been ingested by then; the rule, applied afterwards to the whole corpus, identifies
{{paired_training_proteins}} on the training side. The {{paired_training_proteins_published}} are a
subset of the {{paired_training_proteins}} and all of them meet the rule, but which
{{paired_training_proteins_published}} they are is a matter of ingestion order rather than of the
criterion. The four the model does not use are compared with it directly in Results, where adding them
does not help, and no *shipped* fit implements the rule over all {{paired_training_proteins}} — the
cross-validation does, in two of its arms, and neither is the model the rest of this paper uses.

That restriction is severe and the manuscript should state its size rather than leave it to be inferred.
The rows left after it are the rows the model is trained on — not a separate readout layer fitted over a
network trained on everything, but the whole fit — so the published model sees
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

Comparisons across proteins use sign tests whose unit is the protein. Enrichment of annotated sites uses Fisher's exact test with one row per position, over the pinned
Swiss-Prot release. A feature that annotates a range of residues contributes every residue in it;
keeping only the first position of each range, as a naive parse does, discards a third of the human
annotation and does so unevenly across site types. Whether a drug's pocket ranks ahead of the rest of its
protein is tested against every compact patch of the same size in that protein — each residue seeds one
patch, taking its nearest neighbours by alpha-carbon distance — because a pocket's residues touch one
another and a test that treats them as independent positions is over-confident. The one-sided
Mann–Whitney within the protein, which does treat them that way, is reported beside it as what a
conventional analysis would give. Agreement between predicted and measured
position classes is tested by permuting the predicted labels 10,000 times.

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
them as the softest numbers in it. They are listed in the supplementary material with their notebook and
the line of output each is read from.

The distinction between the two routes is softer than the words suggest and we would rather say so than
let it be found. A *recomputed* number is one layer of arithmetic over a Parquet file, and those files
are written by the same scripts and notebooks; what separates the {{claims_notebook}} is only that the
last step is a pattern match over printed text instead of a column of a table. Neither route re-derives
anything from raw input on every run. What the machinery does guarantee is narrower and still worth
having: the number in the text is the number in the artefact, every time, and a number with no artefact
behind it cannot be printed at all.

Two sources of drift were found and removed during this work: a live UniProt REST query, which returns whatever is annotated on the day it runs — re-running it
five weeks after the original analysis gave the same position counts and a different enrichment — now
replaced by the pinned Swiss-Prot release listed above; and figures drawn from numbers typed by hand,
now computed from the artefacts they describe.

---

## Supplementary material

| | |
|---|---|
| Table S1 | Every score set the survey excluded, with the reason it was excluded |
| Table S2 | Leave-one-protein-out comparison of every readout configuration tried, including the two a reviewer asked for |
| Table S3 | KRAS: all seven measured free energies against both predicted energies |
| Table S4 | The held-out proteins measured both ways, both axes |
| Table S5 | Both decompositions on every protein and measurement they share |
| Table S6 | The numbers parsed from a notebook's output rather than re-derived by the tests |
| Table S7 | KRAS against its own raw fitness, with no inferred energies in the comparison |
| Table S8 | Each drug pocket against compact patches of the same size in the same protein |
| Table S9 | Recovering two energies that are known, by how many proteins are measured both ways |
| Table S10 | The additivity panel against the wild-type stability it assumes |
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
   reused here. Table 1 quotes its pooled Spearman and its RMSE from this paper's own Table 1, and its
   median-per-domain figure from SPURS, which re-ran it; the two sources are mixed because neither paper
   reports all three.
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
