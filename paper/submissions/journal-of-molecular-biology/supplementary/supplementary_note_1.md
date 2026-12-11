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
reported for every arm rather than the winner's score alone. Of the seven measured KRAS energies [1], the
matching energy wins significantly on 6 under the published
readout, 2 with every protein in it,
1 with the two-step fit undone and
1 under the L1 penalty. The ranking is not close, and the collinearity
half of it is reproduced on held-out *training* proteins, under "Separation statistics on the training
side" below, which is the part of the argument that owes nothing to KRAS.

The headline is nonetheless sensitive to the choice of arm. Refitting on the
9 published paired proteins plus the 7
further training proteins that have two assays attached — a set that is *not* the census's
16, since three of the seven share too few variants to meet the rule and SRC shares
none — gives 5 of the seven rather than
6, a difference of one significant test.

That same arm predicts KRAS's measured folding better than the shipped one
(0.395 against 0.368), and in the
cross-validation it separates marginally better. On how often both axes point the right way at once the
published readout is 6th of the 7 arms, getting
8 of 13 where the best arm gets 11; the
7-protein arm gets 11 and the arm trained on everything
9. What the
published readout wins on is the collinearity of the two energies and the KRAS exam; what it loses on is
accuracy, a small margin of separation, and that tally. It was chosen for the first and the paper's
claims are about the first, but a reader who wants the most accurate folding energy should take a
different arm, and Table S2 gives all 7.

### What the collinearity criterion can and cannot establish

Two things keep the restriction from being a clean win, and both are measurable.

The first is that lower collinearity is only better down to the truth, and on this protein the truth is
known: KRAS's *measured* folding and binding energies correlate at 0.19. The
configuration we ship sits at 0.66, still some three times more
collinear than the quantities it is estimating, so what the restriction buys is a move towards the right
answer and not an arrival at it.

The second is that across the 7 arms this criterion tracks how many proteins the
readout sees almost perfectly (Spearman 0.92, p = 0.003),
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
follow can be answered rather than argued. Rescoring the 13,418 positions of the pocket
proteins under the 16-protein readout agrees with the shipped readout at Spearman
0.935 on which positions are functionally costly, and puts
87.5% of them in the same costliest quarter — the quantity the position classes
and the pocket ranks are both built from. The chaperone list moves as little: AUROC
0.760 under the shipped arm against 0.756 under the rival.

### An abundance-only protein is identifiable and still does not help

One further configuration sharpens what the requirement is. An abundance assay reads the folded fraction
directly, so an abundance-only protein is not degenerate the way an activity-only protein is: it pins
the folding energy and is merely silent about the other, and it should therefore be safe to add. It is
not. Adding the 312 abundance-only proteins to the paired ones gives the worst
configuration we tried on both counts at once — the two energies correlate
0.852, the highest of any arm, and the separation falls to
0.062 from 0.137
(p = 0.006). Being identifiable in principle is not the same as being
informative in a fit: a protein the readout only ever sees through an abundance assay lets the network
explain it with the folding head alone, leaving the functional head unconstrained there. What the method
needs is not two assays attached to a protein but the same variants read both ways.

### The accuracy trade

Neither arm is accurate in absolute terms. On the identifiability comparison's own metric — the
correlation with the mean of KRAS's six measured binding energies — a zero-shot ESM-2 [2] log-odds score
reaches 0.468 and AlphaMissense [3] 0.504, both
ahead of every configuration here. The comparison inverts on the folding axis, where we reach
0.369 against ESM-2's 0.366 and
AlphaMissense's 0.293. A single score is the better predictor of KRAS binding
and the worse predictor of KRAS folding, and it cannot be both at once for a protein where you do not
already know which question to ask.

The restriction is also paid for on the folding axis, and the price is not small: against KRAS's
measured folding energy the shipped configuration reaches 0.369 where
every other one reaches about 0.434. We take that trade because the
decomposition is the point, but a reader who only wants folding should use the model trained on
everything.

### Separation statistics on the training side

Holding out one paired training protein at a time asks the same question without the locked test
protein, and gives the collinearity result the Results reports: with the readout as published the two
energies correlate 0.628 on a held-out training protein, and with every one
of the 569 entries in the training table allowed into the readout — the
351 human proteins and the 218 mega-scale domains [4], which every
arm keeps in any case — they correlate 0.831
(p = 0.0002 paired over the 13 proteins). The collapse is not a
KRAS accident. The same exam does not support the stronger statement. The separation the two configurations achieve on a held-out protein differs by only
0.116 against 0.137, which is not significant
(p = 0.27), and the unrestricted readout is slightly the more accurate of
the two on both axes. So the case for restricting the readout is a case about collinearity and about
what the functional energy predicts on KRAS, not a case about separation statistics.

The same exam also cannot separate its candidates on the quantity it was built to compare. The shipped
configuration does not separate best (0.137): the leading alternative is ahead
by 0.015, which is not significant
(p = 0.11).

The numbers behind the exam are these. It covers 7 readout
configurations with 3 models averaged per fold, on training proteins only, so the locked test
set plays no part in it. The whole spread between configurations (0.091) is
smaller than the standard deviation between *proteins* under the published readout
(0.111), and no configuration differs from any other on the functional axis: the
smallest p any of them reaches against the published readout is 0.22
(Fig. 5c). Averaged over held-out proteins the folding gap is 0.103 and the
functional gap 0.035; the folding axis holds across folds
(p = 0.0004) and the functional axis does not (p = 0.08), which with
13 proteins is as much a statement about power as about the axis. Adding the four qualifying
training-side proteins makes the two energies measurably more collinear,
0.628 to 0.680
(p = 0.006). Adding the activity-only proteins of ProteinGym [5] does not improve
the separation either, although it does lift the functional energy's accuracy on KRAS binding (from
0.311 to 0.330) while making the two
energies slightly more collinear (0.65 to
0.68).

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

Given 30 paired proteins out of sixty and ample data, the shared predictor
recovers the two energies on held-out proteins at 0.98 and
0.86 Spearman — and with **no** paired protein at all it reaches
0.97 and 0.86. The two recovered
energies are not collinear either way (0.03 against
0.02). Paired proteins buy nothing there. Starve the fit instead —
12 training proteins and a fifth of the variants, nearer this paper's own
corpus — and they begin to matter for the folding energy (0.96 to
0.99) while the functional energy
(0.85 to 0.84) and the collinearity
(0.37 to 0.33) barely move. In the
well-supplied regime the two true energies correlate 0.31.

The sparse regime also shows the failure mode a collinearity criterion cannot see. There the two
energies really are correlated at 0.65, and the fit recovers them at
0.37 — it *understates* the collinearity by half. A rule that prefers the
arm with the lowest correlation would prefer that fit, and would be preferring the one that has lost the
structure rather than the one that has found it.

Neither regime reproduces what the real model does, where restricting the readout takes the collinearity
from 0.83 to 0.63. What the simulation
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
as such. The seven measurements [1] are six partners of one library plus its folding energy; their measured
values correlate with one another at a median 0.46 over all twenty-one
pairs and 0.55 among the six binding ones, so the number of independent
experiments behind them is nearer two — one abundance-type readout and one binding-type — than seven.
The same standard this paper applies to the other decomposition's measurements applies here, and with
the protein as the unit KRAS is n = 1. What the seven buy is not seven validations but a check that the
result does not depend on which partner is asked.

The inferred energies also share a model family with the readout: they were fitted by MoCHI [6] under a
thermodynamic model of the same kind, which is why the raw-fitness test matters more than the count of
seven does.

### Scoring against raw fitness, and what a free score does there

The same MaveDB release [7] deposits the library's *raw* fitness alongside the inferred energies — KRAS's
abundancePCA and the six bindingPCA assays, in three sequence blocks each — and each test below runs on
a median of 2,821 variants. The correlations are lower than in Fig. 2a, as they
should be, because fitness carries the assay's noise, which MoCHI's fit removes.

The raw-fitness table supports 7 tests and not more. The abundance assay is one
experiment and is scored once; each of the 6 binding assays contributes
one test of whether what it shows beyond abundance follows the functional energy. Scoring the abundance
assay again inside each partner's shared variants would report one number
6 times, which is the pseudo-replication this paper objects to
elsewhere.

Winning 7 of the 7 means each energy beats *the
other energy*, which is a statement about coherence. The folding energy reaches
0.304 against measured abundance where the functional energy reaches
0.088, and the functional energy reaches
0.343 against the binding residual where the folding energy reaches
0.227, over 3,076 scored substitutions; the matching
energy is ahead of a free score in 1 of the 7 tests, and
across the inferred energies the right energy wins 7 of
7 partner comparisons.

On accuracy the two axes differ, as they do throughout. Our folding energy beats a free ESM-2 [2] score on
the abundance assay (0.304 against 0.213,
p = 0.014), and ESM-2 is ahead of our functional energy on
6 of the 6 binding assays. Table S7 has the
full table.

On the inferred energies the same pattern holds: AlphaMissense [3] predicts KRAS's measured binding better
than our functional energy does (0.384 against
0.311), and ESM-2's log-odds correlate 0.366 with
measured folding and 0.362 with measured binding. Accuracy on a single measurement
is not what the decomposition buys.

### Each axis against a free score, protein by protein

Our folding energy ranks abundance better than ESM-2 on 3 of the
3 proteins measured both ways, and on KRAS as well — four of four — but only
2 of those margins survive the position-level test, and the
KRAS one is a coin flip (+0.003, p = 0.47). The
statement to carry is that the folding energy is reliably ahead of a zero-shot score on two of four
proteins and indistinguishable from it on the other two. Of the tests available on the proteins
measured both ways, our two energies pass 5.

On the functional axis our energy ranks the activity residual better than ESM-2 on
0 of the three proteins (median 0.438 against
0.450), and on KRAS binding it is behind. The folding axis is therefore
ahead of a free score and the functional axis is not.

### Calibration in kcal/mol

Regressing predicted on measured folding energy on KRAS gives a slope of
0.73 and a root-mean-square distance from the diagonal of
0.89 kcal/mol, where predicting a flat zero for every variant scores
0.75 and the *best* constant, the measured mean, scores
0.55 (Fig. 2d). In absolute units, on a protein outside its
training distribution, the model loses to a constant by a wider margin than the comparison with zero
suggests. We therefore make no claim for the absolute scale beyond the benchmark it was fitted on, where
the error is 0.74 kcal/mol (Table S11).

---

## N1.3 CRX and the homology split

CRX is in the held-out set because the census found it, which means it joined the test side after the
split had been written and was never re-grouped with its relatives. Under the same homology rule used
for the split, 7 proteins in the training *table* are related to CRX — other
homeodomain transcription factors — so the hole in the split is real.

What saves the result is narrower and more absolute than a homology argument: the model is fitted on the
9 paired proteins and the mega-scale domains [4] only, and
0 of CRX's relatives is among them. Those seven proteins never enter the fit
at all, so there is nothing about CRX to remove. We confirmed this by refitting with them excluded and
obtained the same rows and, to within run-to-run noise, the same numbers
(0.615 against 0.613 on the folding axis, and
0.441 against 0.439 on the functional one), which
is a check on the plumbing rather than an ablation. The 7 relatives would
matter to a model fitted on the whole table, and this one is not.

### Sequence similarity to what the fit saw

The homology rule decides which proteins are held out together; it does not say how far a held-out
protein is from what the model was fitted on, and the fit sees much less than the training table holds.
So that was measured. Each of the ten held-out proteins a prediction is scored
against a measurement on — KRAS, CYP2C9, G6PD, CRX, α-galactosidase A, the four further proteins of
the head-to-head and the viral protease — was searched with MMseqs2 [8] at its most sensitive setting against
all 227 sequences the published fit sees: the nine paired
proteins and the 218 mega-scale domains left after decontamination. Of these,
none has an alignment at E < 1e-3. The most significant alignment found
between any of them and any fitted sequence has an E-value of 1.3, which is
what chance gives, so no pair comes near the 20% identity some journals take as their default.

Two limits belong with that. A sequence search does not see a shared fold that has lost its sequence
similarity, and structural superfamilies were not compared. And the stability benchmark of Table S11 is
a different model on a different split: it keeps the split published with ThermoMPNN [9], which clusters
domains at 25% identity, because its purpose is to sit beside the published numbers.

---

## N1.4 Two numbers leaning apart: the control in full

That a decomposition's two numbers can lean in opposite directions is, on its own, cheap. Relative
solvent accessibility and the language model's positional entropy are untrained, require no paired data
and no identifiability argument, and on KRAS they lean apart further than our energies do
(+0.179 and -0.125, a spread of
0.304 against our 0.233). The claim has to be about whether
each number tracks the measurement it is supposed to, which the held-out exam answers one axis at a
time, with different answers.

On the folding axis the decomposition is clearly ahead: burial passes 1 of
the three tests where the folding energy passes all three, and reaches a median
0.379 against measured abundance where the folding energy reaches
0.614. On the functional axis it is not ahead. Untrained positional entropy
passes 3 of three where our functional energy passes two, at a median
0.413 against 0.438; on CYP2C9, the protein
where our functional axis fails, entropy succeeds. Of the 6 tests in the pair, the
untrained pair passes 4.

So two numbers leaning apart is cheap, two numbers that each predict their own measurement is not — and
the half of our decomposition that earns that description is the folding half. The functional energy's
case rests on being the term a thermodynamic readout *defines*, with the units and the additivity that
follow and with an axis a conservation score does not have, not on being more accurate than one.

The single scores need the same care in the other direction. The near-zero preference of ESM-2 [2] on KRAS is a
coincidence of that protein and not a property of single scores: across the four held-out proteins where a preference can be measured its one
preference runs from -0.222 to +0.273. What holds for every
single score on every protein is only this — the one number it gives is the one answer it has.

---

## N1.5 Additivity: the link function and the benchmark's rows

### Where the library's fitness comes from

The fitness values of the PDZ3 library [10] used here are not the tables deposited with it. They are computed
from the library's deposited sequencing reads (GEO GSE184042) by the repository's own pipeline, which
runs DiMSum [11] on them with the settings and the double-mutant filter of the published analysis. The two
agree on the variants both hold: over 6,291 abundance variants the two
fitness values correlate at 0.999997 (Pearson), and over
7,901 binding variants at 0.999989. The recomputed
tables are the ones in the archive.

### What the inversion assumes

Inverting the readout needs the library's wild-type folding and functional energies, which its scores
cannot supply because they carry no absolute anchor. We assume 0.8 and 1.0 kcal/mol. The result is not
flat in that choice — at 2.0 kcal/mol, where the model's own parameter initialises, the two figures fall
to 0.638 and 0.731 — while the fitness route
it is compared with does not move at all, because a monotone link is fitted either way. The comparison
therefore reads one way only in the assumption's favour, and Table S10 is the sweep, so a reader can see
where it turns.

### Why the raw contrast is not the claim

Summing the *measured* single-mutant fitnesses gives R² -0.041 and
-0.127, worse than predicting the mean, and that contrast is not worth much:
adding two fitness values roughly doubles their magnitude, while the energies pass through a readout
that ends in a saturating curve, so the two routes differ by a link function and not only by a scale.
The comparison that isolates the link is to give the fitness sum a monotone one, fitted out of fold so
that no double mutant is scored by a curve that saw it. Given that, the fitness sum reaches
0.791 and 0.854 — ahead of
the energies on both assays (Supplementary Fig. S1b). Rescaled onto the fitness scale the energies reach
0.676 and 0.701.

Ordering settles it more simply, because a monotone link cannot change a rank correlation and so neither
side needs one. The summed energies against the summed measured fitness, each as it comes, give
0.847 against 0.848 on
abundance and 0.865 against
0.867 on binding: indistinguishable, with the fitness sum marginally
ahead both times. The claim this supports is that the thermodynamic form is a good monotone link and
that what it provides is a *pre-specified* one, fixed by the physics before any double mutant is seen,
where the alternative has to be learned from double mutants of the protein in question.

### The published benchmark's rows

Our pooled figure on the published double-mutant benchmark [12] is comparable with the published ones because
it is scored on the rows they are scored on, and those rows are not all double mutants:
2,399 of them (10.9%) carry a synonymous second
substitution, which the benchmark counts and which is easier to predict. On the rows that really are
double mutants our summed singles reach 0.474.

One caveat belongs with that table. The row usually quoted as the additive ceiling,
0.744 from summing measured singles, is computed on the 17,920
doubles whose components were both measured, while every predictor is scored on all
22,081; on the matched subset ours scores 0.461, so the distance to
the ceiling is larger than the column suggests.

The published entries, for reference, are SPURS at
0.59 predicting doubles directly, MutateEverything [13] at 0.54, SPURS
summed at 0.52, ThermoMPNN [9] summed at
0.45, ProteinMPNN [14] summed at
0.16, ESM-2 [2] summed at
0.40, DDGun3D [15] at 0.36 and DDGun
sequence-only at 0.33. Our margin over the entries we beat is
0.066 on abundance and 0.139 on binding.

---

## N1.6 The annotation enrichment: thresholds, controls and curation

The annotation the classes are judged against is that of Swiss-Prot [16]: the 8 active
sites, 159 non-metal binding sites and 34 other
annotated residues that fall inside the 118 proteins on which the position classes
were first drawn and the quartile chosen — the *site map* of this note — none of which the model sees.

### The quartile is a choice

A position counts as costly when it is in the worst quarter of an energy within its own protein, and a
quarter is a default. Tightening it to a tenth raises the functional enrichment to
15.3-fold and loosening it to a median split lowers it to 1.17; the
tightest cut where the enrichment is still measurable on the available annotation is
0.10. The *direction* survives up to a cut of 0.5,
which is the claim to keep; the figure of 6.3 is tied to the quarter and
should be read that way. The structural class's depletion is thinner still than the enrichment: it rests
on 6 annotated positions.

### The unit of the test

Fisher's test treats the 103,744 positions as independent and they are
118 proteins' worth, so the figure to weigh is not its p-value but how far the effect
moves when any one protein is dropped. The annotations sit on only
25 of those proteins — dropping any of the rest cannot change anything —
so the jackknife is over those 25: the functional enrichment stays
between 5.88 and 6.95 and the structural
class stays depleted throughout (0.24 to
0.40). No single protein carries it.

### Metal-binding annotation is excluded

Metal-binding positions are excluded here, as they are from the structural evidence, and for the same
reason: a residue holding a structural zinc is annotated as a binding site and is not a statement about
function. It is not a small choice, because almost half the annotation these proteins carry is metal —
182 of the 383 annotated positions inside the map,
142 of them zinc, out of 45,021 annotated positions in
the pinned release as a whole. Keeping them would move the strongest class from the functional
one to the mixed one (3.33-fold functional against
7.16-fold mixed), which is a fact about what UniProt annotates rather
than about the decomposition.

### The untrained baseline, class by class and axis by axis

Classes built the same way from burial and a language model's log-odds [17], on the same
103,744 positions and judged against the same annotations, get the functional half of
the four-class pattern and not the structural one: the baseline's functional class is enriched
3.49-fold against ours at 6.33, and its
structural class is not significantly depleted (0.83-fold) where ours is
(0.36-fold). Those p-values come from a within-protein permutation that keeps
each protein's class sizes and shuffles which positions carry them, rather than from the Fisher test:
ours is depleted at the smallest p two thousand draws can return, below 0.0005, and
the baseline's at p = 0.19 (0.0005 and
0.0005 for the remaining two), while both functional classes are enriched
below that same floor (0.0005). The margins between the two methods are
1.82 on the functional class and 2.30 on the
structural one, at p = 0.0036 and
0.26 respectively.

That comparison flatters the decomposition, and the reason is in how the classes are built. A position
is *structural* when the folding axis calls it costly **and the functional axis does not**, so the class
is a subtraction and a method whose two axes overlap more will subtract more. Asking the same question of
each axis whole — the entire folding-costly quartile, and the entire functionally costly one — removes
that interaction and gives the comparison the Results reports: our functionally costly quartile is
enriched 7.41-fold against the baseline's 5.27, while
our folding-costly quartile is enriched 1.94-fold against burial's
2.24. The depletion of the structural class is real as a property of the classes
and should not be read as the folding axis being specifically structural.

### How much the classes cover

The enrichment rests on sparse evidence: of the 201 annotated positions that
fall inside the mapped proteins at all, only 70 are in the functional
class, which is why the co-crystal contacts are the denser check. And the clean single-axis classes are a
minority of what the model calls costly: 17,851 of 34,117 costly
positions are costly on *both* axes. The decomposition sorts the extremes; it does not claim every
position has one mechanism.

### The co-crystal contacts, protein by protein

The denser check is the set of ligand, peptide and nucleic-acid contact residues taken from co-crystal
structures [18,19] — 1,582 residues across 45 proteins, metals excluded because
a structural zinc is not function. Pooled, they are enriched 4.51-fold among
functionally costly positions and depleted among structural (0.65) and tolerant
ones (0.23); protein by protein, the direction holds in 42 of the
44 proteins with enough contacts to test (Fig. 3b).

---

## N1.7 Drug pockets under conventional tests

Five of the pocket proteins — BRAF, HMGCR, BTK, PPARG and ABL1 — are on the training side of the split,
though as the Methods sets out the fit never sees them either, and no training label anywhere marks a
pocket.

Taking only the pockets named before the analysis was run, the conventional residue-level test gives
15 of 16 active-site pockets sitting significantly among the
positions the model calls functionally costly, and 2 of
5 allosteric ones. Those are 21 tests of one
hypothesis, so the uncorrected tally overstates them: controlling the false discovery rate across the
pre-listed family at 5% leaves 16, and Bonferroni leaves
12.

We do not believe those tallies, which is why the compact-patch null in the Results is the test to read.
That test compares a pocket's residues with the rest of its protein as though they were that many
independent positions, and a pocket is the most spatially correlated set of residues one could choose.
Against the patch null, 9 of the 21 pre-listed
pockets remain significant where the residue-level test called 17
significant. No correction is applied to the patch family and none can be: the smallest p the null can
return is one patch in a protein's length, 0.005 here, which no procedure over
21 tests would pass. The two families are therefore reported separately and neither is
combined with the other — the comparison to read is pocket against patch, uncorrected, and the
residue-level tallies stand only as what the usual test would have claimed. Table S8 gives both for every
pocket.

The patch null draws every compact set of the same size in the same protein — a seed residue with its
nearest neighbours by alpha-carbon distance, enumerated rather than sampled — because a pocket's members
touch each other and share a burial regime. That null is also what shows the test is needed, since a
random patch sits at percentile 0.46 in every one of the
21 proteins: a compact set of residues is more functionally costly than a
scattered one before any pocket is considered. Where a single score can be compared directly on this
task, the functional energy places the pocket ahead of the log-odds of ESM-2 [2] in 19 of
21 pockets.

A further 3 pockets were examined after the fact, two of them significant;
including those would raise the allosteric tally to 4 of
8, which is why they are kept separate and drawn in italics in Fig. 3.

SHP2 is the clearest failure among them and is also the wrong test rather than a clean one. Its
allosteric tunnel sits at percentile 0.504 where random is 0.5, at
p = 0.41 on the residue-level test; its protein has no deposited structure here, so the
patch null could not be built for it. The tunnel maintains an autoinhibited conformation rather than
performing chemistry, SHP099 binds that state, and mutations there *activate* SHP2, so a readout trained
on loss of function has no term for what is being asked.

---

## N1.8 The census: thresholds and blind spots

### The threshold step is a change of object, not a filter

The chain of counts behind the headline is this: of the human, current, protein-coding score sets,
24 proteins carry both an abundance and an activity assay,
19 survive curation on what the assay actually measured, and
16 carry at least 500 variants under both readouts. The rule rejects
proteins for two different reasons, and only one of them is scale: a protein whose two assays cover
different domains contributes nothing however large they are, and one of them, SRC, shares no variant at
all between its two assays.

The last step of the census is not a filter on the step above it but a change of object: the earlier
counts come from the release's metadata and this one from the model's label tables, which see different
proteins. Counted the census's own way the answer is the same number, 16 of
19, but not the same proteins — the census's set contains KRAS, whose fitness it can
read, and not PTEN, whose activity assay it cannot. The threshold itself is a choice:
17 proteins clear 200 variants and 13 clear 1,000, so the headline
is not perched on a cliff, but it is not derived from anything either. We use 500 because a few hundred
shared variants is where a per-protein readout stops being fitted on noise, and the sweep is reported so
that a reader can take a different view.

### Two proteins the census cannot pair, and why the count is conservative

The census's listing is built from the release's own target mappings and keeps only the current version
of each set, so a score set that carries no UniProt mapping there is invisible to it. The PTEN activity
assay this model trains on, the lipid-phosphatase screen, is one of those: it is not among the 748 sets
the census can see at all. PTEN does reach the candidate list, through its abundance assays and two
further sets *titled* as activity, and is then correctly dropped at curation because those two turn out
to be imaging of GFP-tagged protein, which is an abundance readout under an activity title. The net
effect is that the census cannot pair a protein the model does pair. Fig. 5b shows PTEN above the
threshold because that panel is counted from the model's own label tables rather than from the census.

KRAS is the mirror image and we count it no better. Its abundancePCA and six bindingPCA assays are in
the release, share thousands of variants, and are what the held-out test is scored against — but they
are deposited in three sequence blocks each, and only the energies MoCHI [6] fitted to them were ever
ingested into the label tables the threshold step counts from. So KRAS clears the rule and does not
appear in the figure either.

Between the two, the true number of usable paired proteins is at least two higher than the figure we
give, and still small enough that the conclusion stands.

Adding the four qualifying training-side proteins (ASPA, DLG4, KCNE1 and MLH1) is reported in the
Results as a change in separation
that is not significant. Weighting each added protein equally with the published ones rather than by its
row count gives 0.125 (p = 0.41),
so the conclusion does not depend on how the extra rows are weighed.

### The census outside human

The count in the Results is of human proteins, because the labels are human; the readout is not.
Repeating the census over the whole release required grouping targets by their own sequence, since
MaveDB [7] maps a UniProt accession only to human targets, and it required one correction the human part
never meets: 64% of current protein-coding sets are proteolysis assays,
which digest a library and read how much survives. Those measure folding, but read as activity assays
— their titles name no abundance word — so they pair with an abundance assay on the same domain and
manufacture identifiable proteins out of two readings of one energy. Counted correctly, the whole corpus
offers 1 non-human candidate, SARS-CoV-2 PLpro, with more variants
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
is measured almost entirely by fusion — to a fluorescent protein in VAMP-seq [20], to a DHFR fragment in the
domainome's complementation assay [21] — while activity is measured on the protein itself, so the arms
differ in reporter for 15 targets, 14 of our own
24 among them. The rule would remove CYP2C9 and CRX, which pass their
held-out tests, so a reporter mismatch is a standing property of paired deep mutational scanning rather
than a defect of one deposit. We record it per target and leave it out of the verdict.

The two conditions that did survive are that the deposited scores be final rather than raw pipeline
output the depositors describe as superseded, and that the activity arm not need another deposited set
to be read as activity. Together they fire on 1 target and on
0 of ours. The one non-human candidate, over 25 score
sets with 5,833 variants measured both ways, fails both: its deposit directs
the reader to the publication for normalised data, and its activity arm is confounded by variants that
express without induction, which the depositors measured and offer as a correction. Subtracting that
leak removes more than half of the resulting error without removing it
(-0.16 to -0.07 on the functional arm), which is
what one expects if the right normalisation is the one their publication applies and the deposit does
not.

The folding arm needs no such correction, and on it the transfer is clean: over 247
positions and 4,511 variants of a viral protease with no human relative, on a predicted
structure, abundance follows the folding energy at 0.51 against the functional
energy's 0.29 and 0.21 for ESM-2 [2].

### Assay curation and its effect on the fit

2 of the paired training proteins are supervised in part by
conformation-dependent antibody selections. The inconsistency between the census and the model's own
training table is worth naming: the census applies this rule and excludes the insulin receptor's
equivalent antibody sets (Table S1), while the model's training table, assembled earlier, keeps CCR5's
and CXCR4's. We did not rebuild the model to match, because refitting the readout without them leaves
the held-out results where they were — 6 of 7 KRAS gaps
significant as published, 6 without them, with the binding axis at
0.311 and 0.306 respectively — which is a
robustness check and not a validation of the assumption.

### What would move this forward

The census makes the next step concrete rather than aspirational, and what it names is a kind of
experiment rather than a species. Nothing in the readout requires a human protein, and the mega-scale
rows [4] that supply its kcal/mol anchor are not human; the corpus outside human is nevertheless unusable
— overwhelmingly proteolysis, and, where a genuine pair exists, disqualified by its own deposit. So the missing experiments are not "more deep mutational scans" but
activity assays on proteins whose abundance has already been mapped, as ddPCA [10] does both at once. A
dozen of those on unrelated proteins would do more for this method than any amount of architecture.

Two incidental findings may be useful to others working with the same data. First, orienting an assay
whose scores have no anchors by the skew of its distribution — an appealing shortcut — agrees with the
anchors on only 83.1% of the sets that have them, and fails exactly where most
variants are damaging, because then the bulk of the distribution sits at the damaged end and the tail
points the other way. Second, a non-trivial number of public score sets are not what a title suggests: a
predictor's output deposited beside real measurements, columns that merge two readouts, gain-of-function
screens filed among loss-of-function ones. We list the ones we excluded and why (Table S1).

---

## N1.9 Folding stability in kcal/mol

### Table S11 · Folding stability on the published mega-scale split

28,172 mutations of 28 held-out domains, scored with the split
published alongside ThermoMPNN [9] so that the rows sit beside the published ones without re-running them.
"Decontaminated" additionally removes the mega-scale domains [4] homologous to this work's own locked test
proteins; the two-energy model's kcal/mol rows come from that decontaminated set, so every result
elsewhere in this paper inherits it. The two fitted rows of ours are fitted on the published training
and validation domains and on nothing else, which is the material the published rows are fitted on too;
the first row, burial multiplied by the language model's log-odds [17], has no parameters to fit. The published figures are quoted rather than re-measured:
ThermoMPNN's pooled Spearman and RMSE from its own table, its median per domain from the re-run of
it published with SPURS [12], and SPURS' two figures from its supplement, which reports no RMSE.

| Model | Spearman | Median per domain | RMSE (kcal/mol) |
|---|---|---|---|
| Burial × language-model log-odds, zero parameters | 0.442 | 0.582 | not in kcal/mol |
| Ours, comparable training set | 0.691 | 0.764 | 0.736 |
| **Ours, decontaminated** | **0.681** | **0.759** | **0.744** |
| ThermoMPNN (published) | 0.725 | 0.77 | 0.708 |
| SPURS (published) | 0.740 | 0.83 | not published |

The model is behind both specialised architectures on every metric all three report, and well ahead of
the zero-parameter baseline. Predicting folding stability accurately is not what the method is for; the
table is here so that the rest of the paper can be read against a known reference point, and because the
kcal/mol anchor the two-energy model inherits comes from this fit. Keeping the exam clean costs
0.010 Spearman (0.005 on the
median-per-domain metric).

---

## N1.10 Putting a new protein's energies on its own kcal/mol scale

The two axes are miscalibrated in opposite directions, which is why they need different corrections. The
folding energies are spread 1.54 times wider than the measurements, so a
slope repairs them and an offset cannot: twenty measured variants beat the best constant in
92% of 400 draws. The functional energy is
under-dispersed instead, at 0.79 times the spread of KRAS's six measured
binding energies [1], so it sits near the best constant with no calibration at all and an offset alone moves
it past. Twenty measured variants, one at each of twenty positions with every other position held out,
put the folding energy at 0.51 kcal/mol against the best constant's
0.57, near the 0.49 a fit
on every variant at once would reach. That matters for the proteome-wide scores of N1.11, whose
217,670,004 substitutions are otherwise readable as ranks within a protein and not as
energies across proteins.

Two caveats travel with the recipe. Two variants are not enough, since two points fix a line exactly and
the worst tenth of such calibrations lands at 3.1 kcal/mol. And the recipe is
not a property of this decomposition: a free ESM-2 [2] log-odds score calibrated from the same twenty
reaches 0.53 where ours reaches
0.51, and our ceiling is the lowest of the three predictors on
5 of the seven measurements, by margins of a few hundredths.

### Table S12 · How many measured variants a calibration needs

Root-mean-square error in kcal/mol against KRAS's measured free energies, median over
400 draws. Each draw takes *k* positions at random, one measured variant at each,
fits on those and scores every variant at a position it did not draw; holding out the position and not
merely the variant matters, because substitutions at one position share a structural environment and a
calibration fitted there would otherwise be scored partly on itself. The folding column is the one
measured folding free energy; the binding column is the mean over the six measured binding free
energies. "Every variant" is the ceiling a fit on all of them at once would reach, which no *k* can
beat. The three calibrated predictors are given the same draws and the same held-out rows.

| | *k* = 2 | 5 | 20 | 50 | every variant |
|---|---|---|---|---|---|
| **Folding free energy** | | | | | |
| Our folding energy, read as kcal/mol | 0.892 | 0.891 | 0.891 | 0.891 | — |
| Our folding energy, offset from *k* | 0.834 | 0.796 | 0.777 | 0.772 | — |
| **Our folding energy, offset and slope from *k*** | **0.778** | **0.567** | **0.513** | **0.502** | **0.488** |
| ESM-2 log-odds, offset and slope from *k* | 0.792 | 0.584 | 0.526 | 0.517 | 0.506 |
| Burial × ESM-2 log-odds, offset and slope from *k* | 0.805 | 0.584 | 0.522 | 0.514 | 0.500 |
| Best constant from *k* | 0.603 | 0.580 | 0.567 | 0.561 | — |
| **Binding free energies, mean of six** | | | | | |
| Our functional energy, read as kcal/mol | 0.570 | 0.570 | 0.569 | 0.570 | — |
| Our functional energy, offset from *k* | 0.573 | 0.552 | 0.539 | 0.535 | — |
| **Our functional energy, offset and slope from *k*** | **0.755** | **0.576** | **0.511** | **0.500** | **0.487** |
| ESM-2 log-odds, offset and slope from *k* | 0.714 | 0.571 | 0.515 | 0.506 | 0.496 |
| Burial × ESM-2 log-odds, offset and slope from *k* | 0.738 | 0.587 | 0.534 | 0.524 | 0.513 |
| Best constant from *k* | 0.592 | 0.566 | 0.550 | 0.544 | — |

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

The enrichment in N1.6 is measured on the 118 proteins the site map covers, which are
also the proteins the quartile threshold was chosen on. Both energies were therefore scored for every
possible substitution of the human reference proteome [16] — 217,670,004 substitutions over
11,456,316 positions — so that the same classes, the same Swiss-Prot annotations and the
same curation rule could be applied to proteins that contributed nothing to any of them.
136 proteins are removed: the 118 of the site map, the held-out
benchmark, and every protein behind a paired training assay. What is left is
20,516 proteins and 11,343,043 positions.

Three quantities are reported for each class rather than one. The pooled odds ratio is the statistic
N1.6 uses, and at this scale it is the least informative of the three, because eleven million positions
are not eleven million independent observations: they are twenty thousand proteins' worth, and a
protein's positions share its annotation density and its own two thresholds. So the interval is a
percentile interval over proteins resampled with replacement. The p-value is the within-protein
permutation N1.6 uses, drawn from its exact distribution instead of by shuffling — with each protein's
class sizes and annotation count held fixed, the annotated count in a class is hypergeometric, which
makes 2,000 draws over eleven million positions cheap. That the fast form agrees with the
published permutation is checked on the site map itself before it is used here, and the check is a
command-line flag on the script rather than a claim.

Contributing nothing to the fit is not the same as being unrelated to it. Of these proteins,
737 have a detectable homologue among the fitted sequences by the search described in
N1.3: 508 through a paired protein, 418 of
those through the two chemokine receptors or the LDL receptor, whose families are large, and
256 through a mega-scale domain [4]. Leaving them out as well leaves
19,779 proteins and the pattern where it was. The functional class is
enriched 7.14-fold (6.86 to
7.44), the mixed class 2.59-fold, and
the structural and tolerant classes are depleted to 0.27 and
0.16; the control reaches 5.33,
2.03, 0.50 and
0.23 on the same four. The result does not rest on relatives of
what was fitted.

### Table S13 · Annotation enrichment on the held-out proteome

| Class | Positions | Odds ratio | 95% interval | Control | Control's interval | *p* |
|---|---|---|---|---|---|---|
| Functionally costly | 1,023,651 | 7.23 | 6.93 – 7.51 | 5.32 | 5.09 – 5.51 | 0.0005 |
| Costly on both axes | 1,808,768 | 2.53 | 2.44 – 2.63 | 2.02 | 1.95 – 2.10 | 0.0005 |
| Structurally costly | 1,023,651 | 0.28 | 0.25 – 0.31 | 0.51 | 0.48 – 0.54 | 0.0005 |
| Tolerant | 7,486,973 | 0.16 | 0.15 – 0.17 | 0.23 | 0.22 – 0.24 | 0.0005 |

Odds of carrying a Swiss-Prot active or non-metal binding annotation in each class against every other
position, on the 20,516 proteins that gave no label, parameter or threshold. The
interval is over proteins, not positions. The control column builds the same four classes from relative
solvent accessibility and a language model's log-odds in place of the two energies, on the same
positions and judged against the same annotations.

The control is the row that carries the argument. A single score cannot put two classes on opposite
sides of 1, so the direction of this pattern is structural rather than empirical — but burial and
conservation are two scores, and two scores can. They do, and less far: the functional class reaches
5.32 against our 7.23, and the structural class is
depleted only to 0.51 against our 0.28, and in none of the four
classes does the control's interval reach ours. What the decomposition adds over the two features it could
have been replaced by is therefore a sharper separation of annotated function from annotated structure,
measured where neither the classes nor the threshold had anything to learn from.

---

## N1.12 The chaperone list in full

Migalastat is an approved pharmacological chaperone for Fabry disease, and the variants of
α-galactosidase A that respond to it were measured, one at a time, in a cell assay [22]. The protein is
absent from every split and unrelated to any training protein under the alignment rule used throughout.
Ranking its 555 labelled substitutions (254 of them rescued) by
the functional energy alone, with nothing fitted, separates responders from non-responders at an AUROC
of 0.760, against 0.729 for a zero-shot language model,
0.715 for the zero-parameter baseline (burial × language-model log-odds [17]) and 0.693 for our own
folding energy (Fig. 4). Resampling whole positions and scoring every predictor on the same draws, the
functional energy beats the zero-parameter baseline (gap 0.045,
p = 0.009) and our own folding energy (gap 0.067,
p = 0.006), and is ahead of the language model by 0.031 AUROC at
p = 0.095, which is not significant. Matching a language model of this size on an external
clinical list, with nothing fitted, is what the data support.

What this ranking is *not* is a demonstration that the decomposition identified the mechanism, and the
distinction is worth keeping because the pharmacology predicts the opposite of what we find. Migalastat
works by stabilising the fold, so the axis that should separate responders is the folding one, and our
folding energy is the worst of the four scores tested. Rescued variants are milder on every axis at once
— folding energy -0.80 against -1.36 kcal/mol,
functional energy -0.14 against -0.58, and more
solvent-exposed (0.11 against 0.03) — and the contrast between
the two energies, the only quantity that isolates mechanism rather than severity, separates responders
at an AUROC of 0.47: chance. On this list the functional energy is the
best single severity score we tested. A mechanistic claim would need a drug whose responders are severe
on one axis and intact on the other, which these are not.

---

## N1.13 The other published decomposition, in full

Several methods separate stability from function: Cagiada et al. [23] classify positions with a trained model
over an evolutionary score and a Rosetta ΔΔG, FunC-ESMs [24] with two fixed thresholds over two language
models and no training at all, DETANGO [25] by decomposing language-model representations directly, and
Otwinowski's three-state model [26] is the direct ancestor of the readout used here. One of them, Galpern et
al. [27], publishes precomputed per-variant values for a set of cancer genes, so it can be scored on our
held-out proteins without reimplementation: five of its proteins are locked test proteins here with
measurements attached, giving 13 measurements on 5 proteins.
Their paper does not run this test, so this is a new comparison rather than a failure to reproduce them.

On the 3 measurements that see folding alone the two methods are
comparable — we are closer on 2 of them, they on the rest. On the activity and
binding measurements our functional energy is closer in **10 of
10**, with a median correlation of 0.349
against 0.051 for their second term, whose per-protein medians never exceed
0.13 and are negative on two of the five (Supplementary Fig. S2); with the
protein as the unit all 3 go our way, a sign test p of
0.125. The likely reason is supervision: their decomposition subtracts a
physical folding term from an evolutionary score with nothing pinning the remainder, while the
functional energy here is pinned by activity assays.

Two comparisons temper that. Their second term is a residual and is not meant to be read on its own, so
what belongs beside our functional energy is their *combined* prediction; against that the median is
0.349 to 0.331 and we are closer on
5 of 10, which is a draw. And a single ESM-2 [2]
log-odds score, which costs nothing and is not a decomposition at all, reaches a median
0.376 on those same measurements against our
0.349, and is ahead of our functional energy on 9 of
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
over-dispersion by a factor of 1.54 on the folding axis, the reverse on the
functional one — and shows that twenty measured variants fix it; what has not been shown is that twenty
variants of *any* protein would, since the recipe was measured on the one protein whose two energies are
both available in kcal/mol.

**The functional axis is the weaker of the two.** Leaving out each of the 13 paired training
proteins in turn, the folding axis points the right way on 12 of them and holds
across them at p = 0.0004; the functional axis points the right way on
8 and does not, at p = 0.08. Two of the folds with negative
separation are CCR5 and CXCR4, the two proteins supervised in part by conformation-dependent antibody
selections; excluding them on that ground leaves 11 folds, a mean functional
gap of 0.052 and p = 0.016. Both
numbers are reported because the exclusion is defensible but was not decided in advance. With
13 proteins either test has little power. The same weakness shows in the specific cases: the
functional axis is not significant on CYP2C9, and on the chaperone list it works as a severity score
rather than as a mechanism detector.

**Two assumptions in the readout are untested here.** The first is two-state folding: a protein that
populates a partly folded intermediate, depends on an obligate partner, or must traffic to a membrane
does not have one folded fraction, and the readout attributes whatever that costs to whichever energy
the assay happens to see. Several of the paired training proteins are membrane receptors, so this is not
hypothetical. The second concerns the activity term. 2 of the paired training
proteins are supervised in part by conformation-dependent antibody selections, which the readout treats
as activity assays although they report surface presentation as much as function, so for those proteins
the second energy partly absorbs something the first should carry. Refitting the readout without them
leaves the held-out results where they were (6 of 7 KRAS
gaps significant as published, 6 without them), which is a robustness check
and not a validation of the assumption.

**Conformational switching is outside the model.** SHP099 binds SHP2's autoinhibited state and mutations
in that tunnel *activate* the protein, so a readout trained on loss of function is being asked the wrong
question there. A three-state readout of the kind Otwinowski fitted [26] could represent it; this one cannot,
and allosteric sites are where the pre-listed hit rate is lowest.

**The splits control label leakage and not representation leakage.** Every residue enters the model
through ESM-2's representation, and ESM-2 [2] was pretrained on UniRef, which contains the test proteins'
sequences and in most cases their close homologues. No sequence-based predictor built on a pretrained
protein language model escapes this, including the published decompositions compared against here, but
it means the held-out numbers describe performance on a protein whose family the representation has
seen, which is the realistic case and not the hardest one.

---

## N1.15 Methods in full

### Measurements

Training uses four sources, each pinned to a release in `config/sources.toml` and fetched from the
publisher into object storage before use.

**Deep mutational scans.** The MaveDB bulk release of 25 June 2026 [7] (Zenodo 20840937, CC0), which holds
2,777 score sets. Of these, 748 are human, current (not superseded) and
protein-coding with a UniProt mapping.

**Abundance scans of human domains.** The Domainome AbundancePCA experiment [21], which
MaveDB distributes as 468 current score sets covering 388 proteins,
is used as ordinary training data split by protein rather than held aside as a benchmark.

**Stability in kcal/mol.** The mega-scale folding stability dataset of Tsuboyama et al. [4] (Zenodo
7992926), using the train/validation/test split published with ThermoMPNN [9] so that results sit beside
theirs without re-running anything.

**Reference sequences and structures.** UniProt human reference proteome 2026_03 [16]; AlphaFold DB human
structures v4 [28].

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

What that grouping guarantees is narrower than "every relative on one side". Set cover does not follow
chains: a protein related to a group's representative joins it, but two proteins can be relatives of
each other without sharing a representative. Measured against an independent MMseqs2 clustering [8] at the
same identity threshold, 11 clusters contain proteins from both sides, covering
25 of the 116 locked test proteins. We keep
the grouping because single linkage chains multi-domain proteins into unusable groups of hundreds, but
the guarantee is "no test protein's own group reaches training", not "no test protein has a relative
there". Of the proteins this paper's results rest on, KRAS clusters only with HRAS and CYP2C9 only with
CYP2C19 — both on the test side — G6PD and GLA with no split protein at all, and CRX with several
training proteins, which N1.3 treats in full: none of CRX's relatives is among the
proteins the fit sees, and refitting without them reproduces the result.

For the mega-scale stability data the published split is kept. Domains homologous to a locked test
protein are removed from its training and validation sides (52 of the
56 found; the other four are on the mega-scale test side, where removing them
would change the benchmark rather than clean the training set).

The two models in this paper have separate training sets. The folding-stability model behind Table S11
is fitted on the published mega-scale training and validation domains and on nothing else, which is the
same material ThermoMPNN and SPURS [12] are fitted on, so that row is comparable with theirs. The two-energy
model draws on the human corpus described above but is fitted on a small part of it, for the reason the
readout section gives. 10 of the 28 mega-scale test
domains do have a relative in that human corpus — small domains of large signalling proteins, mostly —
but no result in this paper evaluates the two-energy model on a mega-scale domain, so the overlap does
not reach any number reported here.

### Features

Each residue is represented by ESM-2 650M's embedding [2] (1,280 dimensions) at a pinned Hugging Face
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
depends on it. This is MoCHI's two-step fit [6] expressed as one network, with that one exception.

### Which rows the readout is fitted on

From an assay that sees only the product of the two energies, a low reading can mean "did not fold" or
"folded but inactive", and any split giving the same product fits equally well. The decomposition is
identifiable only for a protein measured **both** ways, so the label rows are restricted to such
proteins, alongside all kcal/mol rows. Identifiability comes from a *variant* measured both ways, not
merely from a protein with two assays attached, so a protein counts only when at least 500 of its
variants carry both readouts.

That rule is the criterion this paper defends, and it is not the criterion that produced the published
model. The model was fitted before the census existed, on the
9 proteins whose two assays had been ingested by then; the rule,
applied afterwards to the whole corpus, identifies 13 on the training side. The
9 are a subset of the 13 and all of them
meet the rule, but which 9 they are is a matter of ingestion order
rather than of the criterion. The four the model does not use are compared with it directly in Results,
where adding them does not help, and no shipped fit implements the rule over all
13 — the cross-validation does, in two of its arms, and neither is the model
the rest of this paper uses.

The rows left after the restriction are the rows the model is trained on — not a separate readout layer
fitted over a network trained on everything, but the whole fit — so the published model sees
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
reference proteome: 217,670,004 substitutions over 11,456,316 positions
of 20,652 sequences. The features are the ones the model was trained on, with geometry
from the AlphaFold human proteome and log-odds from the same pinned language model, and the energies
come from the network body alone, which carries no per-protein parameter and so applies to a sequence
it has never seen. Structure features are read from the pinned residue table; the language model's
log-probabilities and residue vectors are computed per batch, on whichever accelerator is present.
Proteins are batched by residue budget and each batch is written as it finishes, so an interrupted run
resumes rather than restarts; the whole pass takes a few hours on one machine.

The enrichment in Results is measured on this atlas after removing every protein that contributed to
building the classes: the 118 of the site map, on which the quartile threshold was
chosen, the held-out benchmark proteins, and every protein behind a paired training assay
(136 in total). Position classes are formed exactly as in the site map, by averaging
each position's nineteen substitutions and taking the top quarter of each energy within the protein.
The annotations are the same pinned Swiss-Prot release under the same curation rule, metal-binding
residues excluded. Three statistics are reported per class: the pooled odds ratio, a percentile
interval over proteins resampled with replacement, and a p-value from the within-protein null. That
null holds each protein's class sizes and annotation count fixed, which makes the annotated count in a
class hypergeometric, so it is drawn from that distribution rather than by shuffling eleven million
labels; it is checked against the published permutation on the site map before being used here. The
control replaces the two energies with relative solvent accessibility and the language model's
log-odds [17], and is run through the identical pipeline.

### Reproducibility

Every number in this paper is read from an artefact in the repository, produced from files pinned in
`config/sources.toml`, by a single registry that the manuscript is rendered through: the text holds named
placeholders, rendering fails if a name is missing, and a test fails if the text cites a number the
registry does not hold. That is weaker than re-deriving every number from raw input on every run, and the
difference is worth naming. Of the 501 numbers in the registry, 472 are
recomputed from stored artefacts whenever the registry is rebuilt, 17 are quoted from
other papers with the table they come from, and 12 are parsed out of the recorded output
of a notebook that takes hours to run. Those last 12 are reproducible by re-running that
notebook, but they are not re-derived by the test suite, and a reader auditing this paper should treat
them as the softest numbers in it. They are listed in Table S6 with their notebook and the line of output
each is read from. The repository strips a notebook's outputs when it is committed, so those lines are
also kept as text beside the registry, which reads them from there, so that these numbers too can be
rebuilt from the archived release.

The distinction between the two routes is softer than the words suggest. A *recomputed* number is one
layer of arithmetic over a Parquet file, and those files are written by the same scripts and notebooks;
what separates the 12 is only that the last step is a pattern match over printed text
instead of a column of a table. Neither route re-derives anything from raw input on every run. What the
machinery guarantees is narrower and still worth having: the number in the text is the number in the
artefact, every time, and a number with no artefact behind it cannot be printed at all.

Two sources of drift were found and removed during this work: a live UniProt REST query, which returns
whatever is annotated on the day it runs — re-running it five weeks after the original analysis gave the
same position counts and a different enrichment — now replaced by the pinned Swiss-Prot release listed
above; and figures drawn from numbers typed by hand, now computed from the artefacts they describe.

---

## References

[1] C. Weng, A.J. Faure, A. Escobedo, B. Lehner, The energetic and allosteric landscape for KRAS inhibition, Nature 626 (2024) 643–652. https://doi.org/10.1038/s41586-023-06954-0.

[2] Z. Lin, H. Akin, R. Rao, B. Hie, Z. Zhu, W. Lu, N. Smetanin, R. Verkuil, O. Kabeli, Y. Shmueli, A. dos Santos Costa, M. Fazel-Zarandi, T. Sercu, S. Candido, A. Rives, Evolutionary-scale prediction of atomic-level protein structure with a language model, Science 379 (2023) 1123–1130. https://doi.org/10.1126/science.ade2574.

[3] J. Cheng, G. Novati, J. Pan, C. Bycroft, A. Žemgulytė, T. Applebaum, A. Pritzel, L.H. Wong, M. Zielinski, T. Sargeant, R.G. Schneider, A.W. Senior, J. Jumper, D. Hassabis, P. Kohli, Ž. Avsec, Accurate proteome-wide missense variant effect prediction with AlphaMissense, Science 381 (2023) eadg7492. https://doi.org/10.1126/science.adg7492. Data: https://doi.org/10.5281/zenodo.8360242.

[4] K. Tsuboyama, J. Dauparas, J. Chen, E. Laine, Y. Mohseni Behbahani, J.J. Weinstein, N.M. Mangan, S. Ovchinnikov, G.J. Rocklin, Mega-scale experimental analysis of protein folding stability in biology and design, Nature 620 (2023) 434–444. https://doi.org/10.1038/s41586-023-06328-6. Data: https://doi.org/10.5281/zenodo.7992926.

[5] P. Notin, A. Kollasch, D. Ritter, L. Van Niekerk, S. Paul, H. Spinner, N. Rollins, A. Shaw, R. Orenbuch, R. Weitzman, J. Frazer, M. Dias, D. Franceschi, Y. Gal, D. Marks, ProteinGym: Large-Scale Benchmarks for Protein Fitness Prediction and Design, Adv. Neural Inf. Process. Syst. 36 (2023) 64331–64379. https://doi.org/10.52202/075280-2810.

[6] A.J. Faure, B. Lehner, MoCHI: neural networks to fit interpretable models and quantify energies, energetic couplings, epistasis, and allostery from deep mutational scanning data, Genome Biol. 25 (2024) 303. https://doi.org/10.1186/s13059-024-03444-y.

[7] A.F. Rubin, J. Stone, A.H. Bianchi, B.J. Capodanno, E.Y. Da, M. Dias, D. Esposito, J. Frazer, Y. Fu, S.B. Grindstaff, M.R. Harrington, I. Li, A.E. McEwen, J.K. Min, N. Moore, O.G. Moscatelli, J. Ong, P.V. Polunina, J.E. Rollins, N.J. Rollins, A.E. Snyder, A. Tam, M.J. Wakefield, S.S. Ye, L.M. Starita, V.L. Bryant, D.S. Marks, D.M. Fowler, MaveDB 2024: a curated community database with over seven million variant effects from multiplexed functional assays, Genome Biol. 26 (2025) 13. https://doi.org/10.1186/s13059-025-03476-y. Data: https://doi.org/10.5281/zenodo.20840937.

[8] M. Steinegger, J. Söding, MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets, Nat. Biotechnol. 35 (2017) 1026–1028. https://doi.org/10.1038/nbt.3988.

[9] H. Dieckhaus, M. Brocidiacono, N.Z. Randolph, B. Kuhlman, Transfer learning to leverage larger datasets for improved prediction of protein stability changes, Proc. Natl. Acad. Sci. U. S. A. 121 (2024) e2314853121. https://doi.org/10.1073/pnas.2314853121.

[10] A.J. Faure, J. Domingo, J.M. Schmiedel, C. Hidalgo-Carcedo, G. Diss, B. Lehner, Mapping the energetic and allosteric landscapes of protein binding domains, Nature 604 (2022) 175–183. https://doi.org/10.1038/s41586-022-04586-4.

[11] A.J. Faure, J.M. Schmiedel, P. Baeza-Centurion, B. Lehner, DiMSum: an error model and pipeline for analyzing deep mutational scanning data and diagnosing common experimental pathologies, Genome Biol. 21 (2020) 207. https://doi.org/10.1186/s13059-020-02091-3.

[12] Z. Li, Y. Luo, Generalizable and scalable protein stability prediction with rewired protein generative models, Nat. Commun. 17 (2026) 891. https://doi.org/10.1038/s41467-025-67609-4.

[13] J. Ouyang-Zhang, D. Diaz, A. Klivans, P. Kraehenbuehl, Predicting a Protein's Stability under a Million Mutations, Adv. Neural Inf. Process. Syst. 36 (2023) 76229–76247. https://doi.org/10.52202/075280-3332.

[14] J. Dauparas, I. Anishchenko, N. Bennett, H. Bai, R.J. Ragotte, L.F. Milles, B.I.M. Wicky, A. Courbet, R.J. de Haas, N. Bethel, P.J.Y. Leung, T.F. Huddy, S. Pellock, D. Tischer, F. Chan, B. Koepnick, H. Nguyen, A. Kang, B. Sankaran, A.K. Bera, N.P. King, D. Baker, Robust deep learning–based protein sequence design using ProteinMPNN, Science 378 (2022) 49–56. https://doi.org/10.1126/science.add2187.

[15] L. Montanucci, E. Capriotti, Y. Frank, N. Ben-Tal, P. Fariselli, DDGun: an untrained method for the prediction of protein stability changes upon single and multiple point variations, BMC Bioinform. 20(Suppl 14) (2019) 335. https://doi.org/10.1186/s12859-019-2923-1.

[16] The UniProt Consortium, UniProt: the Universal Protein Knowledgebase in 2025, Nucleic Acids Res. 53 (2025) D609–D617. https://doi.org/10.1093/nar/gkae1010.

[17] M. Tsishyn, P. Hermans, M. Rooman, F. Pucci, Residue conservation and solvent accessibility are (almost) all you need for predicting mutational effects in proteins, Bioinformatics 41 (2025) btaf322. https://doi.org/10.1093/bioinformatics/btaf322.

[18] J. Yang, A. Roy, Y. Zhang, BioLiP: a semi-manually curated database for biologically relevant ligand–protein interactions, Nucleic Acids Res. 41 (2013) D1096–D1103. https://doi.org/10.1093/nar/gks966.

[19] C. Zhang, X. Zhang, L. Freddolino, Y. Zhang, BioLiP2: an updated structure database for biologically relevant ligand–protein interactions, Nucleic Acids Res. 52 (2024) D404–D412. https://doi.org/10.1093/nar/gkad630.

[20] K.A. Matreyek, L.M. Starita, J.J. Stephany, B. Martin, M.A. Chiasson, V.E. Gray, M. Kircher, A. Khechaduri, J.N. Dines, R.J. Hause, S. Bhatia, W.E. Evans, M.V. Relling, W. Yang, J. Shendure, D.M. Fowler, Multiplex assessment of protein variant abundance by massively parallel sequencing, Nat. Genet. 50 (2018) 874–882. https://doi.org/10.1038/s41588-018-0122-z.

[21] A. Beltran, X. Jiang, Y. Shen, B. Lehner, Site-saturation mutagenesis of 500 human protein domains, Nature 637 (2025) 885–894. https://doi.org/10.1038/s41586-024-08370-4.

[22] E.R. Benjamin, M.C. Della Valle, X. Wu, E. Katz, F. Pruthi, S. Bond, B. Bronfin, H. Williams, J. Yu, D.G. Bichet, D.P. Germain, R. Giugliani, D. Hughes, R. Schiffmann, W.R. Wilcox, R.J. Desnick, J. Kirk, J. Barth, C. Barlow, K.J. Valenzano, J. Castelli, D.J. Lockhart, The validation of pharmacogenetics for the identification of Fabry patients to be treated with migalastat, Genet. Med. 19 (2017) 430–438. https://doi.org/10.1038/gim.2016.122.

[23] M. Cagiada, S. Bottaro, S. Lindemose, S.M. Schenstrøm, A. Stein, R. Hartmann-Petersen, K. Lindorff-Larsen, Discovering functionally important sites in proteins, Nat. Commun. 14 (2023) 4175. https://doi.org/10.1038/s41467-023-39909-0.

[24] M. Cagiada, N. Jonsson, K. Lindorff-Larsen, Decoding molecular mechanisms for loss-of-function variants in the human proteome, eLife (preprint) (2025). https://doi.org/10.7554/elife.108160.1.

[25] K. Ding, Z. Li, T. Tu, J. Luo, Y. Luo, Deconvolving mutation effects on protein stability and function with disentangled protein language models, bioRxiv (preprint) (2026). https://doi.org/10.64898/2026.02.03.703560.

[26] J. Otwinowski, Biophysical Inference of Epistasis and the Effects of Mutations on Protein Stability and Function, Mol. Biol. Evol. 35 (2018) 2345–2354. https://doi.org/10.1093/molbev/msy141.

[27] E.A. Galpern, X.S. Sanchis, C.W.J. Pugh, F. Billeci, J. Frazer, M. Dias, Blending physics-based and inverse folding models to disentangle variant effects on stability and function, bioRxiv (preprint) (2026). https://doi.org/10.64898/2026.07.30.741764. Data: https://doi.org/10.5281/zenodo.21241135.

[28] M. Varadi, S. Anyango, M. Deshpande, S. Nair, C. Natassia, G. Yordanova, D. Yuan, O. Stroe, G. Wood, A. Laydon, A. Žídek, T. Green, K. Tunyasuvunakool, S. Petersen, J. Jumper, E. Clancy, R. Green, A. Vora, M. Lutfi, M. Figurnov, A. Cowie, N. Hobbs, P. Kohli, G. Kleywegt, E. Birney, D. Hassabis, S. Velankar, AlphaFold Protein Structure Database: massively expanding the structural coverage of protein-sequence space with high-accuracy models, Nucleic Acids Res. 50 (2022) D439–D444. https://doi.org/10.1093/nar/gkab1061.
