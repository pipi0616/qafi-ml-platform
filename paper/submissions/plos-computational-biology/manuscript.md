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
its own measurement in all seven comparisons, 6 significantly when whole
positions are resampled and 4 after correcting for the seven tests; and
against that library's *raw* fitness, where nothing in the comparison is inferred, the matching energy
wins all 7 tests the data support — one abundance assay and
6 binding assays — 6 of them significantly. A single score, meanwhile, answers both questions
the same way. Across
3 held-out proteins measured both ways the folding axis holds in every case
and the functional axis in 2. Positions the model calls functionally
costly are enriched 6.3-fold for annotated functional residues at the
quartile cut used throughout (the direction holds across cuts, the figure does not), an advantage
over burial-and-conservation classes that holds on the functional axis and not on the folding one, and
on an approved chaperone's own response list the functional
energy ranks responders at 0.76 AUROC, ahead of a zero-shot language model's
0.73 but not significantly so (p = 0.09 with whole positions resampled). The ordering transfers to new proteins; the absolute kcal/mol scale does not,
and we report where it fails. We then measure what
limits the method rather than asserting it: of 2,777 public score sets, about
16 human proteins carry both readouts on at least 500 of the same variants
(the same count by two different routes, which do not pick quite the same proteins),
13 of them on the training side, where the model already uses
9; adding the others does not improve the decomposition on any
measure we tried. The limit is the experiments that exist, not the modelling.

---

## Author Summary

A mutation can break a protein in two quite different ways: it can stop the chain folding into shape, or
it can leave the shape intact and ruin the part that does the work. The distinction decides what to do
next — a protein that is merely unstable can sometimes be rescued by a drug that holds it together,
while one with a broken active site cannot — but the computational tools that predict mutation effects
return a single number, which cannot tell the two apart.

We predict two numbers instead, one for each kind of damage, for proteins nobody has measured. What
makes this possible is not a larger model but a constraint taken from the experiments themselves:
assays that count how much protein a cell keeps can only see the folding cost, while assays that
measure activity see both costs at once. Building that into the model pins the split to the
measurements rather than leaving it to be fitted freely.

We then measured what limits the approach instead of asserting it, and the answer is the data: across
the entire public corpus of mutation experiments, only about sixteen human proteins have been measured
both ways on the same variants. The honest conclusion is that this method is waiting on experiments of
a particular shape, not on better modelling.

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
0.85 with each other, which is close enough that calling them
separate quantities would be a presentation choice rather than a result (Fig. 1b). Two standard remedies
fail, and one of them fails in a way worth recognising. An L1 penalty on the
functional energy appears to work — the correlation between the two energies falls to
0.17 — but it has bought that by deleting one of them: the functional
energy's standard deviation falls to 0.007 kcal/mol, effectively zero, and
its correlation with measured binding to 0.11. A separation statistic
alone would have called this the best configuration. Letting activity rows move the folding energy —
undoing the two-step fit — simply makes things worse, leaving the two energies correlated at
0.88.

What works is restricting the readout's training to proteins measured *both* ways. The correlation
falls to 0.66 with the functional energy intact, and it is this
configuration — not the one with the lowest correlation — that predicts measured binding best
(0.41 against 0.36 when every
protein is used).

Two things keep that from being a clean win, and both are measurable here. The first is that lower is
only better down to the truth, and the truth is known on this protein: KRAS's *measured* folding and
binding energies correlate at 0.19. The configuration we ship sits at
0.66, still some three times more collinear than the quantities it
is estimating, so what the restriction buys is a move towards the right answer and not an arrival at
it. The second is that across the 7 arms this criterion tracks how many proteins the
readout sees almost perfectly (Spearman 0.92, p = 0.003),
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
6 under the published readout,
2 with every protein in it,
1 with the two-step fit undone and
1 under the L1 penalty. The ranking is not close, and the collinearity
half of it is reproduced on held-out *training* proteins below, which is the part of the argument that
owes nothing to KRAS. The headline is nonetheless sensitive to the choice: refitting on the
9 plus the 7 further training proteins that
have two assays attached — a set that is *not* the survey's 16, since three of the
seven share too few variants to meet the rule and SRC shares none — gives
5 of the seven rather than
6, which is one significant test.

Stating only where the shipped configuration wins would be a choice, so here is the rest. That same arm
predicts KRAS's measured folding better than ours (0.395 against
0.368), and in the cross-validation below it separates marginally better.
On how often both axes point the right way at once, the published readout is
6th of the 7 arms, getting
8 of 13 where the best arm gets 11. What the
published readout wins on is the collinearity of the two energies and the KRAS exam; what it loses on is
accuracy, by a small margin separation, and that tally. We chose it for the first and the paper's claims
are about the first, but a reader who wants the most accurate folding energy should take a different
arm, and the supplementary table gives all 7.

That raises a fair worry, since every result after this section is computed with the arm we chose. It is
answerable, because the rival arm's weights are cached: rescoring the
13,418 positions of the pocket proteins under the 16-protein readout agrees with
the shipped one at Spearman 0.935 on which positions are functionally costly, and
puts 87.5% of them in the same costliest quarter — the quantity the position
classes and the pocket ranks are both built from. The chaperone list moves as little: AUROC
0.760 under the shipped arm and 0.756 under the rival. The
arms differ in how collinear their two energies are, which is what the comparison above is about; they
do not differ in what they call functionally costly.

The second is that neither arm is accurate in absolute terms. On this metric — the correlation with the
mean of KRAS's six measured binding energies — a zero-shot ESM-2 log-odds score reaches
0.468 and AlphaMissense 0.504, both ahead of
every configuration here. The comparison inverts on the folding axis, where we reach
0.369 against ESM-2's 0.366 and
AlphaMissense's 0.293. A single score is the better predictor of KRAS binding
and the worse predictor of KRAS folding, and it cannot be both at once for a protein where you do not
already know which question to ask. That, and not accuracy, is what the rest of this paper is about.

It is paid for on the other axis, and the price is not small: against KRAS's measured folding energy
this configuration reaches 0.369 where every other one reaches about
0.434. We take that trade because the decomposition is the point, but a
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

Given 30 paired proteins out of sixty and ample data, the shared predictor
recovers the two energies on held-out proteins at 0.98 and
0.86 Spearman — and with **no** paired protein at all it reaches
0.97 and 0.86. The two recovered
energies are not collinear either way (0.03 against
0.02). Paired proteins buy nothing there. Starve the fit instead —
12 training proteins and a fifth of the variants, nearer this paper's own
corpus — and they begin to matter for the folding energy (0.96 to
0.99) while the functional energy and the collinearity barely move
(0.37 to 0.33).

The sparse regime also shows the failure mode a collinearity criterion cannot see. There the two
energies really are correlated at 0.65, and the fit recovers them at
0.37 — it *understates* the collinearity by half. A rule that prefers
the arm with the lowest correlation would prefer that fit, and would be preferring the one that has
lost the structure rather than the one that has found it. Neither regime reproduces what the real model
does, where restricting the readout to paired proteins takes the collinearity from
0.83 to 0.63. So
the simulation does not support the claim it was built for, and we report it because of what that
localises: the collinearity this section is about is not forced by the readout's structure, which a
well-specified model escapes without any paired protein. It comes from fitting that structure to real
features and real assays, where the shared map is approximate and the data are thin. The case for
restricting the readout therefore rests on the measurements below and not on a principle.

The rest of this section is measured on KRAS, which is a locked test protein, and a design
choice argued from the exam is a design choice argued in the wrong place. The same question can be asked
on the training side, by holding out one paired training protein at a time and measuring the two energies
there. It gives the same answer: with the readout as published the two energies correlate
0.628 on a held-out training protein, and with every one of the
569 entries in the training table allowed into the readout — the
351 human proteins and the 218 mega-scale domains, which every
arm keeps in any case — they correlate
0.831 (p = 0.0002 paired over the
13 proteins). The collapse is not a KRAS accident.

What the training side does *not* support is the stronger statement we might have liked to make. The
separation the two configurations achieve on a held-out protein differs by only
0.116 against 0.137, which is not significant
(p = 0.27), and the unrestricted readout is slightly the more accurate of
the two on both axes. So the case for restricting the readout is a case about collinearity and about
what the functional energy predicts on KRAS, not a case about separation statistics, and we state it
that way.

One more configuration is worth reporting because the argument above invites it. An abundance assay
reads the folded fraction directly, so an abundance-only protein is not degenerate the way an
activity-only protein is: it pins the folding energy and is merely silent about the other. It should
therefore be safe to add, and it is not. Adding the 312 abundance-only
proteins to the paired thirteen gives the worst configuration we tried on both counts at once — the two
energies correlate 0.852, the highest of any arm, and the separation
falls to 0.062 from 0.137
(p = 0.006). Being identifiable in principle is not the same as being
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
— the folding energy with measured folding (0.368 against
0.244), and the functional energy with each measured binding free energy
(median 0.311 against 0.202). Resampling whole
positions rather than individual substitutions — the nineteen substitutions at one position are not
independent — 6 of the seven gaps remain significant, and
4 survive a Bonferroni correction over the seven tests (Fig. 2a). That
correction is arithmetic within one protein and should be read as such: the seven measurements are six
partners of one library plus its folding energy, their measured values correlate with one another at a
median 0.46 over all twenty-one pairs and
0.55 among the six binding ones, and the number of independent experiments
behind them is
nearer two — one abundance-type readout and one binding-type — than seven. The same standard this paper
applies to the other decomposition's ten measurements applies here, and with the protein as the unit
KRAS is n = 1. What the seven buy is not seven validations but a check that the result does not depend
on which partner is asked.

Figure 2a cannot shed that caveat, but a second test can stand beside it without one: the same MaveDB
release deposits the library's *raw* fitness alongside the inferred energies — KRAS's abundancePCA and the six
bindingPCA assays, in three sequence blocks each. Scored against those, with no inferred quantity
anywhere in the comparison, the decomposition holds. The experiments support
7 tests, not more: the abundance assay is one experiment and is scored once, and
each of the 6 binding assays contributes one test of whether what it
shows beyond abundance follows the functional energy. (Scoring the abundance assay again inside each
partner's shared variants would report one number 6 times, which is the
pseudo-replication this paper objects to elsewhere.) The matching energy wins
7 of the 7 and wins significantly
6 times, on a median of 2,821 variants each.

The same table carries ESM-2, as Tables S3 and S4 do, and the pattern there is the one the rest of this
paper reports: our folding energy beats the free score on the abundance assay
(0.304 against 0.213,
p = 0.014), and ESM-2 is ahead of our functional energy on
6 of the 6 binding assays. Winning seven tests
here means each energy beats *the other energy*, which is a statement about coherence; on accuracy the
folding half wins and the functional half does not. The folding energy reaches
0.304 against measured abundance where the functional energy reaches
0.088, and the functional energy reaches
0.343 against the binding residual where the folding energy reaches
0.227. The correlations are lower than in Fig. 2a, as they should be —
fitness carries the assay's noise, which MoCHI's fit removes — but the result does not depend on
sharing a model family with the thing it is scored against.

Because the model reports kcal/mol rather than an arbitrary score, it is fair to ask whether they are
the right kcal/mol. On KRAS they are not. Regressing predicted on measured folding energy gives a slope
of 0.73 and a root-mean-square distance from the diagonal of
0.89 kcal/mol — where predicting a flat zero for every variant scores
0.75 and the *best* constant, the measured mean, scores
0.55 (Fig. 2d). In absolute units, on a protein outside its
training distribution, the model loses to a constant by a wider margin than the comparison with zero
suggests.

We therefore make no claim for the absolute scale beyond the benchmark it was fitted on, where the error
is 0.74 kcal/mol (Table 1). Everything else in this paper is a claim about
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

Our folding energy ranks abundance better than ESM-2 does on 3 of the
3 proteins, and on KRAS as well — four of four — but only
2 of those margins survive the same position-level test the
rest of the paper uses, and the KRAS one is a coin flip (+0.003,
p = 0.47). The honest statement is that the folding energy is reliably ahead of
a zero-shot score on two of four proteins and indistinguishable from it on the other two. Our functional
energy ranks the activity residual better than ESM-2 on 0 of the three
(median 0.438 against 0.450), and on KRAS
binding it is behind as well. So the folding half is the stronger one but not by much, the functional
half is behind a free score, and the case for the decomposition is the one the next section makes: a
single score cannot be asked the two questions separately, whatever its accuracy on either. CRX is there because the survey described below found it, which means it joined the test
side after the split had been written and was never re-grouped with its relatives. Under the same
homology rule used for the split, 7 proteins in the training *table* are
related to CRX — other homeodomain transcription factors — so the hole in the split is real. What saves
the result is narrower and more absolute than a homology argument: as the next section sets out, the
model is fitted on the 9 paired proteins and the mega-scale domains
only, and 0 of CRX's relatives is among them. Those seven proteins never enter
the fit at all, so there is nothing about CRX to remove. We confirmed this by refitting with them
excluded and obtained the same rows and, to within run-to-run noise, the same numbers
(0.615 against 0.613 on the folding axis), which is a
check on the plumbing rather than an ablation, and we report it as such. The 7
relatives would matter to a model fitted on the whole table, and this one is not.

### A single score has one answer, but two numbers leaning apart is not the claim

The claim is not that these energies are more accurate than a good single predictor; it is that a single
predictor cannot be asked the question at all. Call a predictor's *preference* on a protein how much
better it tracks the folding measurement than the functional one. A single score has exactly one
preference per protein, because it has one number per variant; a decomposition has two, and they can
differ.

On KRAS ours are +0.167 for the folding energy and
-0.067 for the functional one — opposite directions, a spread of
0.233 — against ESM-2's single preference of +0.004 and
AlphaMissense's -0.091 on the same substitutions, where ESM-2's log-odds
correlate 0.366 with measured folding and 0.362 with measured
binding. Across the 4 held-out proteins where this can be measured the two
energies lean opposite ways on 3; on CYP2C9 they both lean towards folding, and
the decomposition tells the two questions apart there by a margin rather than by a sign (Fig. 2c).
ESM-2's near-zero preference on KRAS, meanwhile, is a coincidence of that protein and not a property of
single scores: across the same four its one preference runs from -0.222 to
+0.273. What holds for every single score on every protein is only this — the one
number it gives is the one answer it has.

Which is close to a tautology, and on its own it credits the decomposition with nothing. Two numbers
that lean apart are easy to come by: relative solvent accessibility and the language model's positional
entropy are untrained, require no paired data and no identifiability argument, and on KRAS they lean
apart further than our energies do (+0.179 and -0.125, a
spread of 0.304 against our 0.233). The claim has to be about
whether each number tracks the measurement it is supposed to, and the held-out exam of the previous
section answers that one axis at a time, with different answers.

On the folding axis the decomposition is clearly ahead: burial passes
1 of the three tests where the folding energy passes all three, and
reaches a median 0.379 against measured abundance where the folding energy
reaches 0.614. On the functional axis it is not ahead at all. Untrained
positional entropy passes 3 of three where our functional energy passes
two, at a median 0.413 against 0.438; on
CYP2C9, the protein where our functional axis fails, entropy succeeds. So two numbers leaning apart is
cheap, two numbers that each predict their own measurement is not — but the half of our decomposition
that earns that description is the folding half. The functional energy's case rests on being the term a
thermodynamic readout *defines*, with the units and the additivity that follow, not on being more
accurate than a conservation score.

Stated plainly, and visible in the same figure: AlphaMissense predicts KRAS's measured binding better
than our functional energy does (0.384 against 0.311).
Accuracy on a single measurement is not what the decomposition buys.

### Energies add, which is why the decomposition is worth having for combinations

Free energy is additive on its own scale; a fitness readout is not, because an assay saturates. Two
separate claims follow from that, and they are easy to run together, so we keep them apart.

The first is about the readout and not about the network. It also rests on an assumption that has to be
stated: inverting the readout needs the library's wild-type folding and functional energies, which its
scores cannot supply because they carry no absolute anchor. We assume 0.8 and 1.0 kcal/mol. The result
is not flat in that choice — at 2.0 kcal/mol, where the model's own parameter initialises, the figures
below fall to 0.638 and 0.731 — while the
fitness route it is compared with does not move at all, because a monotone link is fitted either way.
The comparison therefore reads one way only in the assumption's favour, and the sweep is in the
supplement so a reader can see where it turns.

On PSD95's PDZ3 domain, where one variant library was measured both for abundance and for binding, each
single mutant's two energies are obtained by inverting the readout on its *measured* single-mutant
fitness — no network is involved and no double
mutant is used — and the doubles are then predicted by adding the two singles' energies and pushing the
sums back out through the readout. That reaches R² 0.742 on
4,891 held-out abundance doubles and 0.840 on
5,629 binding ones. What it establishes is that the thermodynamic form we fit *through*
is the scale on which mutations combine; it says nothing about whether the predictor is accurate.

Summing the *measured* single-mutant fitnesses instead gives R²
-0.041 and -0.127, worse than predicting the
mean. That contrast is not worth much and we do not rest anything on it: adding two fitness values
roughly doubles their magnitude, while the energies pass through a readout that ends in a saturating
curve, so the two routes differ by a link function and not only by a scale. The comparison that isolates
the link is to give the fitness sum a monotone one, fitted out of fold so that no double mutant is
scored by a curve that saw it. Given that, the fitness sum reaches
0.791 and 0.854 — ahead of
the energies on both assays (Supplementary Fig. S1b).

Ordering settles it more simply, because a monotone link cannot change a rank correlation and so
neither side needs one. Comparing the summed energies with the summed measured fitness, each as it
comes, gives 0.847 against
0.848 on abundance and
0.865 against 0.867 on binding:
indistinguishable, with the fitness sum marginally ahead both times.

So the claim this panel supports is narrower than the one we first drew from it. The thermodynamic form
is a good monotone link for combining mutations, and any monotone link fitted on the data does as well:
what the readout provides is not a better link but a *pre-specified* one, fixed by the physics before any
double mutant is seen, where the alternative has to be learned from double mutants of the protein in
question. For a protein nobody has measured twice over, that difference is the whole point; as a claim
about accuracy on this library, there is nothing in it.

The second claim is about the model, and it is the weaker of the two. On the published double-mutant
benchmark of 20 held-out domains our summed singles reach
0.496 Spearman pooled over all doubles — the convention that benchmark uses,
and not the median-per-domain convention of Table 1 — 4th of
9 entries, behind SPURS'
0.59 predicting doubles directly, MutateEverything's 0.54
and SPURS' 0.52 summed, ahead of ThermoMPNN's
0.45 (Supplementary Fig. S1a). That figure is comparable with the
published ones because it is scored on the rows they are scored on, and those rows are not all double
mutants: 2,399 of them (10.9%) carry a synonymous second
substitution, which the benchmark counts and which is easier to predict. On the
rows that really are double mutants our summed singles reach 0.474, and that is
the number to hold if the question is double mutants rather than the leaderboard. One caveat belongs with that table: the
row usually quoted as the additive ceiling, 0.744 from summing measured singles, is
computed on the 17,920 doubles whose components were both measured, while every
predictor is scored on all 22,081; on the matched subset ours scores
0.461, so the distance to the ceiling is larger than the column suggests.

### The functional class matches annotations the model was never trained on

Averaging each position's nineteen substitutions and taking the top quarter of each energy sorts every
position into structural, functional, both, or tolerant. Against Swiss-Prot's annotated residues — the
8 active sites, 159 non-metal binding sites and
34 other annotated residues that fall inside these proteins, none of which the
model sees — functionally costly positions are enriched
6.33-fold and positions costly on both axes 2.75-fold, while
structurally costly positions are *depleted* to 0.36 and tolerant ones to
0.17 (Fig. 3a). A single score cannot produce that pattern for a structural
reason rather than an empirical one: with one ranking there is only one direction to move in, so two
classes cannot sit on opposite sides of 1. Where a single score *can* be compared directly — ranking a
drug's pocket inside its own protein — the functional energy places the pocket ahead of ESM-2's log-odds
in 19 of 21 pockets.

One number here is a choice rather than a measurement. A position counts as costly when it is in the
worst quarter of an energy within its own protein, and a quarter is a default: tightening it to a tenth
raises the functional enrichment to 15.3-fold and loosening it to a median split
lowers it to 1.17. The *direction* survives up to a cut of
0.5, which is the claim to keep; the figure of
6.3 is tied to the quarter and should be read that way. The structural
class's depletion is thinner still than the enrichment: it rests on
6 annotated positions.

Fisher's test treats the 103,744 positions as independent and they are
118 proteins' worth, so the figure to weigh is not its p-value but how far the effect
moves when any one protein is dropped. The annotations sit on only
25 of those proteins — dropping any of the rest cannot change anything —
so the jackknife is over those 25: the functional enrichment stays
between 5.88 and 6.95 and the structural
class stays depleted throughout (0.24 to
0.40). No single protein carries it.

One curation choice governs this comparison and it is worth stating before the numbers. Metal-binding
positions are excluded, as they are from the structural evidence below and for the same reason: a
residue holding a structural zinc is annotated as a binding site and is not a statement about function.
It is not a small choice here, because almost half the annotation these proteins carry is metal —
182 of the 383 annotated positions inside the map,
142 of them zinc. Keeping them would move the strongest class from
the functional one to the mixed one (3.33-fold functional against
7.16-fold mixed), which is a fact about what UniProt annotates rather
than about the decomposition.

The control this invites is whether the decomposition is needed for the result at all: burial says what
is structural and a language model's log-odds say what is conserved, so classes built the same way from
those two features, on the same 103,744 positions and judged against the same
annotations, are the baseline. On the four classes it gets the functional half and not the structural
one: its functional class is enriched 3.49-fold against ours at
6.33, and its structural class is not significantly depleted
(0.83-fold) where ours is (0.36-fold). Those
p-values come from a within-protein permutation that keeps each protein's class sizes and shuffles
which positions carry them, rather than from the Fisher test this section has just said not to trust:
ours is depleted at the smallest p two thousand draws can return, below
0.0005, and the baseline's at p = 0.19, while both
functional classes are enriched below that same floor.

That comparison flatters the decomposition, and the reason is in how the classes are built. A position
is *structural* when the folding axis calls it costly **and the functional axis does not**, so the
class is a subtraction and a method whose two axes overlap more will subtract more. Asking the same
question of each axis whole — the entire folding-costly quartile, and the entire functionally costly
one — removes that interaction and gives a different answer. Our functionally costly quartile is
enriched 7.41-fold against the baseline's 5.27, so
the functional axis genuinely finds annotated residues better than conservation does. Our folding-costly
quartile is enriched 1.94-fold and the baseline's 2.24: it
is *enriched*, not depleted, and burial is marginally better at it than we are. The depletion of the
structural class is therefore real as a property of the classes and should not be read as the folding
axis being specifically structural. What this evidence supports is the functional axis; the folding
axis earns its place elsewhere, against measurements rather than annotations, where it is far ahead of
burial.

Two things temper this. The enrichment rests on sparse evidence — of the
201 annotated positions that fall inside the mapped proteins at all, only
70 are in the functional class — so the denser check below is the one to
weigh. And the clean single-axis classes are a minority of what the model calls costly:
17,851 of 34,117 costly positions are costly on *both* axes. The
decomposition sorts the extremes; it does not claim every position has one mechanism.

The same split holds against a denser and independent truth. Ligand, peptide and nucleic-acid contact
residues taken from co-crystal structures — 1,582 residues across 45
proteins, metals excluded because a structural zinc is not function — are enriched
4.51-fold among functionally costly positions and depleted among structural
(0.65) and tolerant ones (0.23); the direction holds in
42 of the 44 proteins with enough contacts to test (Fig. 3b).

It also holds, less strongly, for pockets that marketed drugs occupy, each ranked inside its own
protein, five of which — BRAF, HMGCR, BTK, PPARG and ABL1 — are on the training side of the split,
though as the Methods sets out the fit never sees them either, and no training label anywhere marks a
pocket. Taking only the pockets named before the analysis was run:
15 of 16 active-site pockets sit significantly among the
positions the model calls functionally costly, but only
2 of 5 allosteric ones. Those
are the counts a conventional analysis gives; Fig. 3c and d report the stricter test described next, so
their titles carry smaller numbers. Those are 21 tests of one hypothesis, so the uncorrected tally
overstates them: controlling the false discovery rate across the pre-listed family at 5% leaves
16, and Bonferroni leaves
12.

Those tallies are what a conventional analysis gives, and we do not believe them. That test compares a
pocket's residues with the rest of its protein as though they were that many independent positions, and
a pocket is the most spatially correlated set of residues one could choose: they touch each other and
share a burial regime. The null that respects this draws *patches* instead — every compact set of the
same size in the same protein, a seed residue with its nearest neighbours by alpha-carbon distance,
enumerated rather than sampled. A random patch sits at percentile
0.46, systematically below the midpoint in every one of the
21 proteins, which is itself why this is the right null: a compact set of
residues is more functionally costly than a scattered one before any pocket is considered.

Against that null, 9 of the 21 pre-listed pockets
remain significant where the residue-level test called 17 significant. The
eight active-site pockets that survive are the strongest eight and the one allosteric pocket is MEK1's.
No correction is applied to this family and none can be: the smallest p the null can return is one patch
in a protein's length, 0.005 here, which no procedure over
21 tests would pass. So the two families are reported separately and neither is
combined with the other — the comparison to read is pocket against patch, uncorrected, and the
residue-level tallies above stand only as what the usual test would have claimed. A further
3 pockets were examined after the fact, two of them significant; including those
would raise the allosteric tally to 4 of 8, which
is why we keep them separate.

The clearest failure is among those three. SHP2's allosteric tunnel sits at percentile
0.504 where random is 0.5 — its protein has no deposited structure here, so
the patch null could not be built for it and only the residue-level test applies: it maintains an
autoinhibited conformation rather than performing chemistry, and a folded-and-functional model has no
term for that. Allosteric sites are where this method is weakest, and the pre-listed count is the
honest measure of how weak.

### Ranking which variants a drug rescues, without the mechanism

Migalastat is an approved pharmacological chaperone for Fabry disease, and the variants of
α-galactosidase A that respond to it were measured, one at a time, in a cell assay. The protein is
absent from every split and unrelated to any training protein under the alignment rule used throughout.
Ranking its 555 labelled substitutions (254 of them rescued; nine
further variants appear in both the amenable and the non-amenable table of the source and were dropped)
by the functional energy alone, with nothing fitted, separates
responders from non-responders at an AUROC of 0.760, against
0.729 for a zero-shot language model, 0.715 for the
zero-parameter baseline and 0.693 for our own folding energy (Fig. 4).

The marginal confidence intervals of the first two overlap, which is why the comparison has to be made
on the same resamples rather than by eye: resampling the variants once and scoring both predictors on
each draw and resampling whole positions rather than variants, the functional energy is ahead by
0.031 AUROC at a one-sided p of 0.095: **not significant**, and we do not
claim it. What the same test does establish is the two comparisons further down the list — the functional
energy beats the zero-parameter baseline (gap 0.045, p = 0.009)
and our own folding energy (gap 0.067, p = 0.006). Against a
language model of this size, matching it is all the data supports.

What this does *not* show is that the decomposition identified the mechanism, and the distinction
matters — the more so because the pharmacology predicts the opposite of what we find. Migalastat is a
pharmacological chaperone: it works by stabilising the fold, so the axis that should separate
responders is the folding one, and our folding energy is the *worst* of the four scores tested
(0.693, behind even the zero-parameter baseline's
0.715). What ranks the list is the functional energy, which on a chaperone's
response list is standing in for severity rather than for mechanism. Rescued variants are milder on every axis at once — folding energy
-0.80 against -1.36 kcal/mol, functional energy
-0.14 against -0.58, and more solvent-exposed
(0.11 against 0.03). The contrast between the two energies,
which is the only quantity that isolates mechanism rather than severity, separates responders at an
AUROC of 0.47: chance. On this list the functional energy is the best
single severity score we tested, and nothing more. A mechanistic claim would need a drug whose
responders are severe on one axis and intact on the other, which these are not.

### How much paired data exists, and what more of it buys

Since identifiability rests on proteins measured both ways, the obvious improvement is more of them. We
measured how many there are. Of 2,777 score sets in the public MaveDB release,
748 are human, current and protein-coding; 24 proteins carry
both an abundance and an activity assay; 19 survive curation on what the assay
actually measured; and 16 proteins carry at least 500 variants under *both*
readouts, which is what identifiability needs — a protein whose two assays cover different domains
contributes nothing, and one of them, SRC, shares no variant at all between its two assays (Fig. 5a, b).

Two things about that last step. It is not a filter on the step above it but a change of object: the
earlier counts come from the release's metadata and this one from the model's label tables, which see
different proteins. Counted the survey's own way the answer is the same number,
16 of 19, but not the same proteins — the survey's set contains
KRAS, whose fitness it can read, and not PTEN, whose activity assay it cannot. And the threshold itself
is a choice: 17 proteins clear 200 variants and 13 clear 1,000, so
the headline is not perched on a cliff, but it is not derived from anything either. We use 500 because
a few hundred shared variants is where a per-protein readout stops being fitted on noise, and we report
the sweep so that a reader can take a different view.
13 of those are on the training side; the rest are the held-out proteins the
previous sections tested on, and so are unavailable for training by construction.

The model here already uses 9 of them, and adding the rest does not
help. The four training-side proteins that meet the rule and are not used (ASPA, DLG4, KCNE1 and MLH1)
can simply be added, and doing so moves the separation on a held-out protein from
0.137 to 0.116, which is not a significant change
(p = 0.11 paired over the 13 proteins), while making the two
energies measurably more collinear, 0.628 to
0.680 (p = 0.006). An earlier version of
this analysis fitted one model per fold rather than 3 and reported that separation drop as
significant; it is not, and the difference between those two readings was seed noise. The claim the
section needs is only that the four do not help, and that is what the data support.

7 readout configurations were compared by leaving one paired
protein out at a time, 3 models averaged per fold — on training proteins only. That is what
this exam contributes: it is an assessment the locked test set plays no part in. It is not how the
configuration was chosen, which was done with KRAS in view, as the section above states. The one the model uses does not separate best
(0.137): the leading alternative is ahead by
0.015, which is not a significant difference
(p = 0.11), and the whole spread between configurations
(0.091) is smaller than the standard deviation between *proteins* under the
published one (0.111), which is the third widest of the seven (Fig. 5c). This exam is therefore not what chose the readout —
collinearity did, as the section above sets out — and it is reported because a configuration comparison
that cannot separate its candidates is worth knowing about. The aggregate also hides which axis is doing the
work: averaged over held-out proteins the folding gap is 0.103 and the functional gap
only 0.035, and both axes point the right way on 8 of the
13 proteins. Tested across the folds the folding axis holds (p = 0.0004) and the
functional axis does not (p = 0.08), which with 13 proteins is as much a
statement about power as about the axis, and is discussed below. Nor does any configuration differ from
any other on the functional axis — the smallest p any of them reaches against the published readout is
0.22 — so this comparison is in substance a folding-axis comparison, and
nothing in it bears on the half of the decomposition that is harder to get right. Adding ProteinGym's activity-only proteins does not
improve the separation either, though it does lift the functional energy's accuracy on KRAS binding
(from 0.311 to 0.330, still short of a
single ESM-2 score's 0.362).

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
locked test proteins here with measurements attached, giving 13 measurements on
5 proteins.

On the 3 measurements that see folding alone the two methods are
comparable — we are closer on 2 of them, they on the rest. On the activity and
binding measurements our functional energy is closer in **10 of
10**, with a median correlation of 0.349 against
0.051 for their second term, whose per-protein medians never exceed
0.13 and are negative on two of the five (Supplementary Fig. S2). Those
10 measurements are not 10 independent
tests: they come from 3 proteins, several partners of the same protein at a
time. With the protein as the unit the result is unanimous but small — all
3 go our way, a sign test p of 0.125 — so the
honest reading is a consistent direction on three proteins, not a significant margin. The likely reason is supervision: their decomposition subtracts a physical folding term from
an evolutionary score with nothing pinning the remainder, while the functional energy here is pinned by
activity assays. Their paper does not run this test, so this is a new comparison rather than a failure
to reproduce them.

That comparison is also the most favourable one available to us, and the fair version is a draw. Their
second term is a residual and is not meant to be read on its own — it correlates negatively with
measured folding — whereas an activity assay sees folding and function together, so what belongs beside
our functional energy is their *combined* prediction. Against that, the median is
0.349 to 0.331 and we are closer on
5 of 10. So the claim that survives is narrow and
about their second term specifically: it cannot be read alone, where ours can. On predicting the
measurements, the two methods are even.

The same table carries a third column and it does not flatter us. A single ESM-2 log-odds score, which
costs nothing and is not a decomposition at all, reaches a median 0.376 on
those same 10 activity and binding measurements against our
0.349, and is ahead of the functional energy on
9 of them. We are better than the other decomposition's second term and worse than
a language model, on the axis this paper is about. That is the state of the art as we measure it, and
the case for the decomposition has to rest on what a single score cannot do — answer the two questions
differently — rather than on accuracy, which is the argument the rest of this paper makes.

Two proteins in that set, TP53 and SPOP, have no abundance assay of their own, so those rows compare
accuracy rather than separation; on p53 our own folding energy outperforms our functional one, which is
what an activity assay that also sees folding looks like.

---

## Table 1 · Folding stability in kcal/mol, on the published mega-scale split

28,172 mutations of 28 held-out domains, scored with the split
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
| Burial × language-model log-odds, zero parameters | 0.442 | 0.582 | not in kcal/mol |
| Ours, comparable training set | 0.691 | 0.764 | 0.736 |
| **Ours, decontaminated** | **0.681** | **0.759** | **0.744** |
| ThermoMPNN (published) | 0.725 | 0.77 | 0.708 |
| SPURS (published) | 0.740 | 0.83 | not published |

It is well ahead of the zero-parameter baseline, which is the only comparison this table supports in
our favour: predicting folding stability accurately is not what the method is for, and the row is here
so that the rest of the paper can be read against a known reference point. Keeping the exam clean costs 0.010 Spearman
(0.005 on the median-per-domain metric), which we state because most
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
in (a) cannot see its activity assay. (c) The 7 readout configurations, each scored by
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
leave-one-protein-out exam on the 13 paired training proteins. Holding each out in turn, the
folding axis points the right way on 12 of 13 and holds across them at
p = 0.0004; the functional axis points the right way on 8 and
**does not**, at p = 0.08, with a mean gap of 0.035 against the
folding axis's 0.103.

Two of the 13 folds have negative separation, and they are CCR5 and CXCR4 — the two proteins
this Discussion already identifies as supervised by conformation-dependent antibody selections, which
the survey's own rule excludes where it is applied. Applying that rule here rather than only there
leaves 11 folds, a mean functional gap of
0.052, and p = 0.016. We report
both numbers because the exclusion is defensible but was not decided before the result was seen: on
every protein the model trains on, the functional axis does not hold across folds; on the proteins
whose activity assays are activity assays, it does. With 13 proteins either test has little
power, and the held-out results in Fig. 2 should be read with that in mind. The same weakness shows up
in the specific cases: the functional axis is not significant on CYP2C9, and on the chaperone list it
works as a severity score rather than as a mechanism detector.

Two assumptions in the readout are not tested here. The first is two-state folding. A protein that
populates a partly folded intermediate, that depends on an obligate partner, or that must traffic to a
membrane does not have one folded fraction, and the readout silently attributes whatever that costs to
whichever energy the assay happens to see. Several of the paired training proteins are membrane
receptors, so this is not a hypothetical. The second concerns the activity term rather than the abundance one.
2 of the paired training proteins are supervised in part by conformation-
dependent antibody selections, which the readout treats as activity assays although they report surface
presentation as much as function — so for those proteins the second energy is partly absorbing
something the first should carry. The inconsistency is real and worth naming: the survey applies this
rule and excludes the insulin receptor's equivalent antibody sets (Table S1), while the model's own
training table, assembled earlier, keeps CCR5's and CXCR4's. We did not rebuild the model to match,
because the refit that drops them is reported above and moves nothing; refitting the
readout without them leaves the held-out results where they were (6 of
7 KRAS gaps significant as published, 6 without them), which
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
from the existing corpus — we counted, and the count is of the 748 human sets of the
2,777 in the release. Nothing in the readout requires a human protein, and the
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
anchors on only 83.1% of the sets that have them, and fails exactly where most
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
2,777 score sets. Of these, 748 are human, current (not superseded) and
protein-coding with a UniProt mapping.

**Abundance scans of human domains.** The Domainome AbundancePCA experiment (Beltran et al. 2025), which
MaveDB distributes as 468 current score sets covering 388 proteins,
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
83.1% of them, and fails exactly where most variants are damaging; it is not used.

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
than over the contents of a file, 0 locked test proteins appear in them. A
test injects one and confirms the count rises, because a check that filters out the thing it looks for
cannot fail.

What that grouping guarantees is narrower than "every relative on one side", and the difference should
be stated rather than implied. Set cover does not follow chains: a protein related to a group's
representative joins it, but two proteins can be relatives of each other without sharing a
representative. Measured against an independent mmseqs clustering at the same identity threshold,
11 clusters contain proteins from both sides, covering
25 of the 116 locked test proteins. We keep
the grouping because single linkage chains multi-domain proteins into unusable groups of hundreds, but
the guarantee is "no test protein's own group reaches training", not "no test protein has a relative
there". Of the proteins this paper's results rest on, KRAS clusters only with HRAS and CYP2C9 only with
CYP2C19 — both on the test side — G6PD and GLA with no split protein at all, and CRX with several
training proteins, which the Results discusses where CRX appears.

For the mega-scale stability data the published split is kept. Domains homologous to a locked test
protein are removed from its training and validation sides (52 of the
56 found; the other four are on
the mega-scale test side, where removing them would change the benchmark rather than clean the training
set).

The two models in this paper have separate training sets, and one question about that is worth settling
explicitly. The folding-stability model behind Table 1 is fitted on the published mega-scale training and
validation domains and on nothing else, which is the same material ThermoMPNN and SPURS are fitted on, so
that row is comparable with theirs. The two-energy model draws on the human corpus described above but
is fitted on a small part of it, for the reason the next section gives.
10 of the 28 mega-scale test domains do have a relative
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
before the survey existed, on the 9 proteins whose two assays had
been ingested by then; the rule, applied afterwards to the whole corpus, identifies
13 on the training side. The 9 are a
subset of the 13 and all of them meet the rule, but which
9 they are is a matter of ingestion order rather than of the
criterion. The four the model does not use are compared with it directly in Results, where adding them
does not help, and no *shipped* fit implements the rule over all 13 — the
cross-validation does, in two of its arms, and neither is the model the rest of this paper uses.

That restriction is severe and the manuscript should state its size rather than leave it to be inferred.
The rows left after it are the rows the model is trained on — not a separate readout layer fitted over a
network trained on everything, but the whole fit — so the published model sees
128,166 human measurements from 9 proteins, which is
14.4% of the 889,761 human measurements on
351 proteins the training table holds, together with all
193,600 mega-scale kcal/mol rows, for 321,766 rows in all. Every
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
difference is worth naming. Of the 359 numbers in the registry, 330 are
recomputed from stored artefacts whenever the registry is rebuilt, 17 are quoted from
other papers with the table they come from, and 12 are parsed out of the recorded output
of a notebook that takes hours to run. Those last 12 are reproducible by re-running that
notebook, but they are not re-derived by the test suite, and a reader auditing this paper should treat
them as the softest numbers in it. They are listed in the supplementary material with their notebook and
the line of output each is read from.

The distinction between the two routes is softer than the words suggest and we would rather say so than
let it be found. A *recomputed* number is one layer of arithmetic over a Parquet file, and those files
are written by the same scripts and notebooks; what separates the 12 is only that the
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
