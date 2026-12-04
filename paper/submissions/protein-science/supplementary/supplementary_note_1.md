# Supplementary Note 1

Every analysis the Results summarises is given here in full, with the comparisons that bound it. The
Results states what each analysis supports; this note states how far it can be pushed, which arm or
threshold or subset the figure depends on, and what the alternative readings are. Nothing here is a
different result from the main text — the numbers are the same registered numbers, rendered from the
same artefacts.

---

## N1.1 The identifiability comparison, arm by arm

### The whole KRAS exam for every arm

The configuration this paper ships was chosen on KRAS, a locked test protein, so a configuration
preferred there has been chosen with the exam in view. We cannot undo that, so the whole exam is
reported for every arm rather than the winner's score alone. Of the seven measured KRAS energies, the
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

The criterion's confounding with readout size, which the Results states without its numbers, is a
Spearman of 0.92 across the 7 arms
(p = 0.003).

### The accuracy trade

Neither arm is accurate in absolute terms. On the identifiability comparison's own metric — the
correlation with the mean of KRAS's six measured binding energies — a zero-shot ESM-2 log-odds score
reaches 0.468 and AlphaMissense 0.504, both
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
protein, and gives the collinearity result the Results reports. It does not support the stronger
statement. The separation the two configurations achieve on a held-out protein differs by only
0.116 against 0.137, which is not significant
(p = 0.27), and the unrestricted readout is slightly the more accurate of
the two on both axes. So the case for restricting the readout is a case about collinearity and about
what the functional energy predicts on KRAS, not a case about separation statistics.

The same exam also cannot separate its candidates on the quantity it was built to compare. The shipped
configuration does not separate best (0.137): the leading alternative is ahead
by 0.015, which is not significant
(p = 0.11).

The numbers the Results summarises are these. The exam covers 7 readout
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
(p = 0.006). Adding ProteinGym's activity-only proteins does not improve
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
as such. The seven measurements are six partners of one library plus its folding energy; their measured
values correlate with one another at a median 0.46 over all twenty-one
pairs and 0.55 among the six binding ones, so the number of independent
experiments behind them is nearer two — one abundance-type readout and one binding-type — than seven.
The same standard this paper applies to the other decomposition's measurements applies here, and with
the protein as the unit KRAS is n = 1. What the seven buy is not seven validations but a check that the
result does not depend on which partner is asked.

The inferred energies also share a model family with the readout: they were fitted by MoCHI under a
thermodynamic model of the same kind, which is why the raw-fitness test matters more than the count of
seven does.

### Scoring against raw fitness, and what a free score does there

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

On accuracy the two axes differ, as they do throughout. Our folding energy beats a free ESM-2 score on
the abundance assay (0.304 against 0.213,
p = 0.014), and ESM-2 is ahead of our functional energy on
6 of the 6 binding assays. Table S7 has the
full table.

On the inferred energies the same pattern holds: AlphaMissense predicts KRAS's measured binding better
than our functional energy does (0.384 against
0.311), and ESM-2's log-odds correlate 0.366 with
measured folding and 0.362 with measured binding. Accuracy on a single measurement
is not what the decomposition buys.

### The folding axis against a free score, protein by protein

Our folding energy ranks abundance better than ESM-2 on 3 of the
3 proteins measured both ways, and on KRAS as well — four of four — but only
2 of those margins survive the position-level test, and the
KRAS one is a coin flip (+0.003, p = 0.47). The
statement to carry is that the folding energy is reliably ahead of a zero-shot score on two of four
proteins and indistinguishable from it on the other two. Of the tests available on the proteins
measured both ways, our two energies pass 5.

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
9 paired proteins and the mega-scale domains only, and
0 of CRX's relatives is among them. Those seven proteins never enter the fit
at all, so there is nothing about CRX to remove. We confirmed this by refitting with them excluded and
obtained the same rows and, to within run-to-run noise, the same numbers
(0.615 against 0.613 on the folding axis, and
0.441 against 0.439 on the functional one), which
is a check on the plumbing rather than an ablation. The 7 relatives would
matter to a model fitted on the whole table, and this one is not.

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
follow, not on being more accurate than a conservation score.

---

## N1.5 Additivity: the link function and the benchmark's rows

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

Our pooled figure on the published double-mutant benchmark is comparable with the published ones because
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
0.59 predicting doubles directly, MutateEverything at 0.54, SPURS
summed at 0.52, ThermoMPNN summed at
0.45, ProteinMPNN summed at
0.16, ESM-2 summed at
0.40, DDGun3D at 0.36 and DDGun
sequence-only at 0.33. Our margin over the entries we beat is
0.066 on abundance and 0.139 on binding.

---

## N1.6 The annotation enrichment: thresholds, controls and curation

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

Classes built the same way from burial and a language model's log-odds, on the same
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
are deposited in three sequence blocks each, and only the energies MoCHI fitted to them were ever
ingested into the label tables the threshold step counts from. So KRAS clears the rule and does not
appear in the figure either.

Between the two, the true number of usable paired proteins is at least two higher than the figure we
give, and still small enough that the conclusion stands.

Adding the four qualifying training-side proteins is reported in the Results as a change in separation
that is not significant. Weighting each added protein equally with the published ones rather than by its
row count gives 0.125 (p = 0.41),
so the conclusion does not depend on how the extra rows are weighed.

### The three deposit conditions, applied to our own proteins as well

Counting shared variants is necessary and not sufficient, and the conditions that decide whether a pair
is readable sit in free-text methods rather than in any field a query can reach. The target sequence
MaveDB stores for both arms of the one non-human candidate is the same open reading frame, because the
fusion partner belongs to the vector and not to the target. We wrote down three conditions before
applying any, and applied all three to the paper's own paired proteins as well, on the grounds that a
rule which disqualifies someone else's deposit and not our own is not a rule.

The first, that both assays read the same molecule, did not survive that test. Abundance in this field
is measured almost entirely by fusion — to a fluorescent protein in VAMP-seq, to a DHFR fragment in the
domainome's complementation assay — while activity is measured on the protein itself, so the arms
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

---

## N1.9 Folding stability in kcal/mol

### Table S11 · Folding stability on the published mega-scale split

28,172 mutations of 28 held-out domains, scored with the split
published alongside ThermoMPNN so that the rows sit beside the published ones without re-running them.
"Decontaminated" additionally removes the mega-scale domains homologous to this work's own locked test
proteins; the two-energy model's kcal/mol rows come from that decontaminated set, so every result
elsewhere in this paper inherits it. The two fitted rows of ours are fitted on the published training
and validation domains and on nothing else, which is the material the published rows are fitted on too;
the first row has no parameters to fit. The published figures are quoted rather than re-measured:
ThermoMPNN's pooled Spearman and RMSE from its own table, its median per domain from SPURS' re-run of
it, and SPURS' two figures from its supplement, which reports no RMSE.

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
binding energies, so it sits near the best constant with no calibration at all and an offset alone moves
it past.

Two caveats travel with the recipe. Two variants are not enough, since two points fix a line exactly and
the worst tenth of such calibrations lands at 3.1 kcal/mol. And the recipe is
not a property of this decomposition: a free ESM-2 log-odds score calibrated from the same twenty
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
built for.

## N1.11 The site classes on the proteins that built nothing

The enrichment in N1.6 is measured on the 118 proteins the site map covers, which are
also the proteins the quartile threshold was chosen on. Both energies were therefore scored for every
possible substitution of the human reference proteome — 217,670,004 substitutions over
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
