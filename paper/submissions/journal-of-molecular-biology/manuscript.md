# Two free energies instead of one score: predicting what a mutation costs a protein's fold and its function

Peng Chen^a^, Lan Wang^b^, Shaopei Ye^c,\*^

^a^ Department of Otorhinolaryngology, The Second People's Hospital of Meishan, No. 288 Dongpo Avenue
South Section 4, Dongpo District, Meishan 620020, Sichuan Province, China

^b^ Department of Otorhinolaryngology Head and Neck Surgery, Chengdu Fifth People's Hospital, No. 33
Mashi Street, Wenjiang District, Chengdu 611130, Sichuan Province, China

^c^ Faculty of Biology, Universitat de Barcelona, Av. Diagonal 643, 08028 Barcelona, Spain

\* Corresponding author: Shaopei Ye, shaopeiye55@gmail.com

ORCID: Peng Chen 0009-0001-1105-6638; Shaopei Ye 0009-0006-3598-0469

---

## Abstract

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

## Keywords

variant effect prediction; protein stability; free energy decomposition; deep mutational scanning; identifiability; protein function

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
two it is sensitive to. Abundance assays such as VAMP-seq [1] and AbundancePCA [2] count how much protein the
cell keeps, which depends on folding alone. Activity and binding assays require the
protein to be folded *and* working. This is the model behind MoCHI [3] and ddPCA [4], which fit such energies to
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
energies for all 217,670,004 possible substitutions of the human reference proteome,
with the enrichment measured on the 20,516 proteins that supplied no label, no
parameter and no threshold.

**A census of the experiments that make this possible.** Because the identifiability result makes
paired data the binding constraint, we surveyed the entire public corpus for it. The answer —
16 human proteins and no others — is a result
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
0.85 with each other (Fig. 1b). Two standard remedies fail.
An L1 penalty on the functional energy appears to work — the correlation falls to
0.17 — but it has bought that by deleting one of the two energies: the functional
energy's standard deviation falls to 0.007 kcal/mol and its correlation with
measured binding to 0.11, so a separation statistic alone would have
called this the best configuration. Letting activity rows move the folding energy, which the fit otherwise prevents (Methods), leaves the
two energies correlated at 0.88.

What works is restricting the readout's training to proteins measured *both* ways. The correlation
falls to 0.66 with the functional energy intact, and it is this
configuration — not the one with the lowest correlation — that predicts measured binding best
(0.41 against 0.36 when every
protein is used). Holding out one paired training protein at a time, which owes nothing to the locked
test protein, gives the same answer: the two energies correlate 0.628 under
the readout as published and 0.831 with every training protein admitted
(p = 0.0002 paired over the 13 proteins).

What the method needs is the same variants read both ways. Adding the
312 abundance-only proteins, which pin the folding energy and ought to be
safe, gives the most collinear configuration of that cross-validation
(0.852). Supplementary Note 1 gives every configuration (Table S2) and
three things that bound the result: KRAS's *measured* folding and binding energies correlate at
0.19, so the restriction buys a move towards the right answer rather than an
arrival at it; collinearity also tracks how many proteins the readout sees, and ours sees the fewest, so with
seven configurations "least degenerate" and "least fitted" cannot be told apart; and a
simulation on energies that are known (Table S9) places the problem in fitting thin real data rather
than in the readout's structure. The choice barely changes what is called functionally costly: rescored
with seven more two-assay proteins admitted to the readout, the pocket proteins' positions
agree with the published ones at Spearman 0.935.

### On held-out proteins, each energy tracks the measurement it should

KRAS is the strongest available test: it is held out together with its only close relative, and its
folding free energy and its binding free energies to six partners are available in kcal/mol [5], inferred from double-mutant fitness by MoCHI [3] under a thermodynamic model of the same family as the readout here.
Across all seven, the matching predicted energy correlates better with the measurement than the other
one does — the folding energy with measured folding (0.368 against
0.244), and the functional energy with each measured binding free energy
(median 0.311 against 0.202). Resampling whole
positions, six of the seven gaps remain
significant and four survive a Bonferroni correction (Fig. 2a, Table S3).
The seven are six partners of one library plus its folding energy: a check that the result does not
depend on which partner is asked, not seven validations.

A second test carries no inferred quantity. Scored against the library's deposited *raw*
fitness, the matching energy wins seven of seven tests —
one for the abundance assay and one for what each binding assay shows beyond abundance — and wins
six of them significantly (Table S7), so the result does not depend on sharing
a model family with the thing it is scored against.

Three further held-out proteins are measured both ways without their energies being inferred: CYP2C9,
G6PD and CRX. Here the test is whether abundance follows the folding energy, and whether what activity
shows beyond abundance follows the functional one. The folding axis holds in all three; the functional
axis holds in CRX and G6PD and fails in CYP2C9 (Fig. 2b, Table S4). Each test asks whether an energy
beats the other one, which is coherence rather than accuracy, so the same panel carries a zero-shot ESM-2 [6] log-odds score. Our folding energy ranks abundance better than ESM-2 does on three of
the three proteins and on KRAS as well, with
two of those margins surviving the position-level test; our
functional energy is ahead of ESM-2 on none of the three and behind it on
KRAS binding. The folding axis is therefore ahead of a free score and the functional axis is not.

The ordering transfers to a new protein and the absolute scale does not: read straight off in kcal/mol,
the predicted folding energies of KRAS lie a root-mean-square 0.89 kcal/mol
from the diagonal, where the best constant scores 0.55 (Fig. 2d). The error is
specific enough to fix: the folding energies are over-dispersed, spread
1.54 times wider than the measurements, and the functional energy is
under-dispersed. Twenty measured variants put both axes of a new protein on its own kcal/mol scale, the
folding energy at an error of 0.51 kcal/mol against the best
constant's
0.57 (Table S12). A free ESM-2 score calibrated from the same
twenty lands in the same place, so the recipe is not a property of this decomposition; what two
energies add is two axes to calibrate.

### Two energies answer two questions; one score has one answer

The claim is not that these energies are more accurate than a good single predictor; it is that a single
predictor cannot be asked the question at all. Call a predictor's *preference* on a protein how much
better it tracks the folding measurement than the functional one. A single score has one preference per protein; a decomposition has two, and they can
differ. On KRAS ours are +0.167 for the folding energy and
-0.067 for the functional one, against a single preference of +0.004 for ESM-2 and
-0.091 for AlphaMissense [7] on the same substitutions. Across the four held-out proteins where this can be measured
the two energies lean opposite ways on three; on CYP2C9 they both lean towards
folding, and the two questions are told apart there by a margin rather than by a sign (Fig. 2c).

Two numbers that lean apart are, on their own, cheap: relative solvent accessibility and the language
model's positional entropy are untrained and lean apart further on KRAS than our energies do. The claim
has to be that each number tracks the measurement it is supposed to, and the two axes answer that
differently. On the folding axis the decomposition is clearly ahead: burial passes
one of the three held-out tests where the folding energy passes all three.
On the functional axis it is not: untrained positional entropy passes
three of the three tests where our functional energy passes two, and we are
ahead only on the median (0.438 against
0.413), so the two are level at best. The functional energy's case is therefore that it is the term a thermodynamic
readout *defines*, with the units and the additivity that follow, rather than that it is the more
accurate number.

### The energies are additive, so the decomposition predicts combinations

Free energy is additive on its own scale; a fitness readout is not, because an assay saturates. The
first claim concerns the readout, not the network. On PSD95's PDZ3 domain [4], where one
variant library was measured both for abundance and for binding, each single mutant's two energies are
obtained by inverting the readout on its *measured* fitness, under assumed wild-type energies, and the
doubles are then
predicted by adding the two singles' energies and pushing the sums back out through the readout. That
reaches R² 0.742 on 4,891 held-out abundance doubles
and 0.840 on 5,629 binding ones, where summing the
measured single-mutant fitnesses directly gives -0.041 and
-0.127. What that establishes is narrower than the gap suggests: a
monotone link fitted on the data does at least as well, and on rank correlation, where no link matters,
the two routes are indistinguishable (Supplementary Note 1, Table S10). But the readout's link is
*pre-specified*, fixed by the physics before any double mutant is seen, where the alternative has to be
learned from double mutants of the protein in question. For a protein nobody has measured twice over,
that is the whole difference.

The second claim is about the model. On the published double-mutant benchmark [8] of 20
held-out domains our summed singles reach 0.496 Spearman pooled over all
doubles, which is 4th of 9 entries: behind SPURS predicting doubles directly
(0.59), MutateEverything [9] (0.54) and SPURS
summed (0.52), ahead of ThermoMPNN [10]
(0.45; Supplementary Fig. S1a). Without the
10.9% of benchmark rows whose second substitution is synonymous, our summed
singles reach 0.474.

### The functional energy finds residues the model was never trained on

Averaging each position's nineteen substitutions and taking the top quarter of each energy sorts every
position into structural, functional, both, or tolerant. Against the active sites, non-metal binding sites and other residues annotated in Swiss-Prot
[11], none of which the model sees, functionally costly
positions are enriched 6.33-fold and positions costly on both axes
2.75-fold, while structurally costly positions are *depleted* to
0.36 and tolerant ones to 0.17 (Fig. 3a). A single score
cannot produce that pattern: with one ranking there is only one direction to move in, so two classes
cannot sit on opposite sides of 1.

The control is two scores that could. Classes built the same way from burial and a language model's
log-odds get the functional half and not the structural one, and with each
axis taken whole our functionally costly quartile is enriched 7.41-fold against
the conservation baseline's 5.27. Our folding-costly quartile is enriched as
well (1.94-fold against burial's 2.24), so the depletion of
the structural class is a property of how the classes are defined, not evidence that the folding axis
is specifically structural. The same split holds against a denser and independent truth:
ligand, peptide and nucleic-acid contacts from co-crystal structures [12,13] — 1,582 residues
across 45 proteins, metals excluded — are enriched 4.51-fold
among functionally costly positions and depleted among structural (0.65) and
tolerant ones (0.23) (Fig. 3b).

Those enrichments are statements about 118 proteins, and the quartile that defines a
costly position was chosen while looking at them. Scoring both energies for every possible substitution
of the human reference proteome, 217,670,004 in all, makes the harder version of the
test available. Removing every protein that contributed a label, a parameter or a threshold
(136 of them) leaves 20,516 proteins and
11,343,043 positions. The pattern is the
same, and three of its four classes are sharper: the functionally costly class
is enriched 7.23-fold for annotated active and binding sites
(6.93 to 7.51, bootstrapped over proteins), the
mixed class 2.53-fold, and the structural and tolerant classes are depleted to
0.28 and 0.16, every class at the floor of a within-protein
null (p = 0.0005). The control built from burial and log-odds reaches
5.32 on the functional class and depletes the structural one only to
0.51, and in none of the four classes does its interval overlap ours
(Table S13). Leaving out the further 737 proteins with a detectable homologue among the
fitted sequences leaves the functional class at 7.14-fold. This is the one result in the paper whose sample size is not a limitation.

It holds, less strongly, for the pockets that marketed drugs occupy. A pocket's residues touch one
another, so the null that respects it draws compact patches of the same size from the same protein.
Against it, 9 of the 21 pockets listed before
the analysis remain significant — all of them active-site pockets except MEK1's allosteric one —
where a conventional residue-level test would have called 17 significant
(Fig. 3c, d; Table S8). Allosteric pockets are where the method is weakest (Limitations).

### Ranking the variants an approved chaperone rescues

Migalastat is an approved pharmacological chaperone for Fabry disease, and the variants of
α-galactosidase A that respond to it were measured in a cell assay [14]. The protein is
absent from every split and unrelated to any training protein. Ranking its
555 labelled substitutions (254 of them rescued) by the
functional energy alone, with nothing fitted, separates responders at an AUROC of
0.760, against 0.729 for a zero-shot language model,
0.715 for a zero-parameter baseline (burial × language-model log-odds [15]) and 0.693 for our own
folding energy (Fig. 4). On the same position-level resamples the functional energy beats the baseline
(gap 0.045, p = 0.009) and our own folding energy (gap
0.067, p = 0.006); its lead over the language model
(0.031, p = 0.095) is not significant.

What this ranking is *not* is a demonstration that the decomposition identified the mechanism.
Migalastat works by stabilising the fold, so the axis that should separate responders is the folding
one, and our folding energy is the worst of the four scores tested. Rescued variants are milder on every
axis at once — folding energy -0.80 against
-1.36 kcal/mol, functional energy -0.14 against
-0.58, and more solvent-exposed (0.11 against
0.03) — and the contrast between the two energies, the only quantity that
isolates mechanism rather than severity, separates responders at an AUROC of
0.47: chance.

### A census of the paired experiments that exist

Since identifiability rests on proteins measured both ways, we counted them. Of
2,777 score sets in the public MaveDB release [16], 748 are human,
current and protein-coding, and 16 proteins carry at least 500 variants
under *both* readouts once curation on what each assay actually measured is applied (Table S1) —
13 of them on the training side, the rest the held-out proteins tested above
(Fig. 5a, b). Over the whole release one correction is needed that the human part never meets: 64% of current
protein-coding sets are proteolysis assays, which measure folding but, with no abundance word in their
titles, are read as activity assays, and so manufacture identifiable proteins out of two readings of
one energy. Counted correctly the whole corpus
offers one non-human candidate, SARS-CoV-2 PLpro, and it fails on its
deposit rather than on its size, for reasons that sit in free-text methods rather than in any field a
query can reach: the deposited scores are raw pipeline output the depositors say is superseded, and the
activity arm needs a second deposited set before it can be read as activity. So the corpus supplies
no usable non-human proteins. The candidate's folding arm needs no second set, and on it the transfer is
clean: over 4,511 variants of a viral protease
with no human relative, abundance follows the folding energy at
0.51 against the functional energy's 0.29 and ESM-2's
0.21.

The paired proteins that exist and are unused do not help. The published model uses
9 of the 13 on the training side;
adding the other four moves the separation on a held-out protein from 0.137 to
0.116, which is not a significant change
(p = 0.11), and of the seven readout configurations
compared by holding out one training protein at a time, none differs from any other on the functional
axis (Fig. 5c). The experiment that makes the decomposition identifiable — one library measured for
both abundance and activity — has been done for
16 human proteins, 13 of them where a model could
train on it. The constraint on this class of method is the experiments, not the architecture.

### Head-to-head with the other published decomposition

Several methods separate stability from function — Cagiada et al. [17], FunC-ESMs
[18], DETANGO [19], and Otwinowski's three-state model [20], the direct
ancestor of the readout used here. Another, Galpern et al. [21], publishes
precomputed per-variant values for a set of cancer genes, five of which are locked test proteins here,
giving 13 measurements on 5 proteins (Table S5), a comparison their paper
does not run. On the three measurements
that see folding alone
the two methods are comparable — we are closer on two of them. On the activity and
binding measurements our functional energy is closer in ten of
ten, with a median correlation of 0.349
against 0.051 for their second term, whose per-protein medians never exceed
0.13 (Supplementary Fig. S2); with the protein as the unit all
three go our way, a sign test p of 0.125.

Two comparisons temper that. Their second term is a residual, not meant to be read on its own, and
against their *combined* prediction the median is 0.349 to
0.331, with ours closer on five of
ten: a draw. And a single ESM-2 log-odds score reaches a median
0.376 and is ahead of our functional energy on nine of
them. The claim that survives is specific: their second term cannot be read alone where ours can, and
on accuracy the three are close.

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

**The functional axis is the weaker of the two.** Leaving out each of the 13 paired training
proteins in turn, the folding axis holds across them (p = 0.0004) and the functional
axis does not (p = 0.08), though with 13 proteins either test has little
power. The same weakness shows on CYP2C9, where the functional axis is not significant, and on the
chaperone list, where it works as a severity score rather than as a mechanism detector.

**Two assumptions in the readout are untested here.** Two-state folding does not hold for a protein
with a folding intermediate, an obligate partner or a membrane to reach, and several of the paired
training proteins are membrane receptors. And conformation-dependent antibody selections, which report
surface presentation as much as function, supervise two of the paired training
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

## Materials and Methods

The full Methods are in Supplementary Note 1; this section summarises them.

### Data and labels

Training uses the MaveDB bulk release of 25 June 2026 [16] (Zenodo 20840937), 2,777 score
sets of which 748 are human, current and protein-coding, including the Domainome AbundancePCA scans [2] (468 score sets covering 388 proteins). Stability
in kcal/mol comes from the mega-scale dataset of Tsuboyama et al. [22] (Zenodo 7992926) under the split
published with ThermoMPNN [10]. Sequences are the UniProt human reference proteome 2026_03 [11] and structures
AlphaFold DB v4 [23], each pinned to a release in `config/sources.toml`.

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
giving a 20% test share. The fit sees no locked test proteins. Set
cover does not follow chains, so the guarantee is that no test protein's own group reaches training,
not that no test protein has a relative there. Supplementary Note 1 measures the difference against an independent MMseqs2 clustering [24]; none of the
held-out proteins scored against a measurement has a detectable sequence homologue among the sequences
the fit sees. The mega-scale data keep their published
split, minus the training and validation domains homologous to a locked test protein.

### Model and readout

Each residue is represented by ESM-2 650M's embedding [6] and nine further features: relative solvent
accessibility, pLDDT, contact counts within 8 Å and 12 Å, half-sphere exposure up and down, and the
language model's log-odds for the substitution, wild-type log-probability and positional entropy. Two
hidden layers (512 then 128 units) feed two linear heads of twenty outputs each,
giving ΔΔG_fold and ΔΔG_func in kcal/mol.

Writing *f* for the folded fraction and *g* for the functional fraction of folded molecules, an abundance assay
reads *f*, an activity assay reads *f·g*, a kcal/mol measurement reads ΔΔG_fold itself, and a stability
score reads an affine function of it. Each protein carries a learned wild-type folding stability and
each dataset a learned wild-type functional energy with a scale and an offset. The per-variant ΔΔG_fold head is detached for activity rows, so only
assays that see folding alone decide it, while each protein's wild-type stability still receives
gradient from activity rows; with that one exception this is MoCHI's two-step fit [3] expressed as one network.

*Functional energy* is a convenience: the second term is not a free energy of catalysis but whatever
makes a folded protein score worse in the activity assay that supervises it — turnover, binding,
localisation or growth — and should be read as the cost beyond folding, as that assay reads it.

### Training rows and fitting

An assay that sees only the product of the two energies cannot separate them, so the label rows are
restricted to proteins with at least 500 variants measured
*both* ways, alongside all kcal/mol rows. The published model was fitted before the census existed, on
the 9 such proteins ingested by then, a subset of the
13 the rule identifies on the training side: 128,166 human
measurements, 14.4% of those the training table holds, together with
193,600 mega-scale rows. Every configuration compared in Results is a different training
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
136 that contributed a label, a parameter or a threshold, and each is reported with a
pooled odds ratio, a percentile interval over resampled proteins and a p-value from the within-protein
null.

### Reproducibility

Every number in this paper is read from a stored artefact by a registry that the manuscript is rendered
through, and a test fails if the text cites a number the registry does not hold. Of its
501 numbers, 472 are recomputed from stored artefacts, 17
are quoted from other papers, and 12 are parsed from a notebook's recorded output and
are the softest numbers here (Table S6).

---

## CRediT authorship contribution statement

**Peng Chen:** Conceptualization, Supervision, Project administration, Writing – review & editing. **Lan Wang:** Investigation, Validation, Writing – review & editing. **Shaopei Ye:** Conceptualization, Methodology, Software, Formal analysis, Investigation, Data curation, Writing – original draft, Visualization.

## Declaration of competing interest

The authors declare that they have no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper.

## Funding

This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors.

## Data availability

Every input is public. Those that are released in versions are pinned in `config/sources.toml` and
fetched by the repository's own ingestion step: MaveDB's bulk release, ProteinGym [25], the Tsuboyama
mega-scale stability set with the split published for ThermoMPNN, the AlphaFold human proteome, the
UniProt reference proteome with its Swiss-Prot annotations, ESM-2 650M at a fixed Hugging Face revision,
AlphaMissense's predictions, the supplementary energies of Galpern et al., and the sequencing reads of
the PSD95-PDZ3 library with the fitness deposited for them (GEO GSE184042), which the repository's
pipeline recomputes with DiMSum [26]. Three are read where their
publishers keep them, by the notebooks and scripts that use them: BioLiP, which is updated weekly and
carries no version, the Protein Data Bank entries listed with the drug pockets, and the migalastat
amenability table of Benjamin et al. No input is redistributed here.

Every figure, table and number in the manuscript is produced from an intermediate artefact on disk, and
those artefacts — the per-variant predictions, the per-fold cross-validation results, the per-pocket
ranks, the orientation and exclusion tables, the survey's score-set listing, the fitness recomputed from
one library's reads — are the layer a reader needs in order to check a figure without a GPU or a week
of compute. They are archived with the code rather than regenerated on trust: every file that computing
the manuscript's numbers and building its figures and tables opens, apart from public inputs, which is
74 files and 45 MB, 41 MB of it
Parquet, listed in `paper/artefacts.txt` and deposited at the release DOI below.

Three public inputs are opened as well, and are fetched rather than archived. Recomputing the numbers
reads the pinned Swiss-Prot flat file and the fitness deposited with the PDZ3 library. It also reads the
AlphaMissense scores for KRAS, which could not be archived in any case, because the predictions are
distributed under a non-commercial licence. The figures and the tables are built from the archive
alone. BioLiP is the one input that
carries no version, and the archive is what fixes it: Fig. 3 is drawn, and its numbers are quoted, from
the tables derived from the copy used here, and the file itself is read only if those tables are
derived again.

The code is at https://github.com/pipi0616/qafi-ml-platform under the MIT licence, and the release this manuscript was
produced from, with those artefacts at the paths the scripts read them from, is archived on
Zenodo as release v1.1.0 (https://doi.org/10.5281/zenodo.25086470, the DOI that covers every release).
The repository also carries the trained weights and a worked example, with sample input and expected
output, that scores every substitution of a protein.

The manuscript itself is in the repository as a template whose numbers are placeholders, with the script
that fills them from the registry. Rendering it is the fastest way to check that a number in the text is
the number in the artefact, and it fails rather than guessing if an artefact is missing.

All novel components are open source.

## Appendix A. Supplementary material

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

## Declaration of generative AI and AI-assisted technologies in the manuscript preparation process

During the preparation of this work the authors used Claude (Anthropic) to draft and revise the text, to write and review the analysis and plotting code, and to check the manuscript against its registry of results. After using this tool, the authors reviewed and edited the content as needed and take full responsibility for the content of the published article. The tool was not used to generate data or results. Every number in the manuscript and in the supplementary note is computed by the accompanying code from a stored artefact and inserted into the text from a registry, and a test fails if the text states a result the registry does not hold, so no reported value originates from a language model. Every figure, the graphical abstract included, is drawn from the underlying data by that code; no image was generated by an AI model.

## Acknowledgements

This work rests on public deep mutational scanning data, and we thank the groups who deposited
it and the curators of MaveDB, ProteinGym, Swiss-Prot and BioLiP for making it usable; each
release is cited with the identifier the work actually used.

## References

[1] K.A. Matreyek, L.M. Starita, J.J. Stephany, B. Martin, M.A. Chiasson, V.E. Gray, M. Kircher, A. Khechaduri, J.N. Dines, R.J. Hause, S. Bhatia, W.E. Evans, M.V. Relling, W. Yang, J. Shendure, D.M. Fowler, Multiplex assessment of protein variant abundance by massively parallel sequencing, Nat. Genet. 50 (2018) 874–882. https://doi.org/10.1038/s41588-018-0122-z.

[2] A. Beltran, X. Jiang, Y. Shen, B. Lehner, Site-saturation mutagenesis of 500 human protein domains, Nature 637 (2025) 885–894. https://doi.org/10.1038/s41586-024-08370-4.

[3] A.J. Faure, B. Lehner, MoCHI: neural networks to fit interpretable models and quantify energies, energetic couplings, epistasis, and allostery from deep mutational scanning data, Genome Biol. 25 (2024) 303. https://doi.org/10.1186/s13059-024-03444-y.

[4] A.J. Faure, J. Domingo, J.M. Schmiedel, C. Hidalgo-Carcedo, G. Diss, B. Lehner, Mapping the energetic and allosteric landscapes of protein binding domains, Nature 604 (2022) 175–183. https://doi.org/10.1038/s41586-022-04586-4.

[5] C. Weng, A.J. Faure, A. Escobedo, B. Lehner, The energetic and allosteric landscape for KRAS inhibition, Nature 626 (2024) 643–652. https://doi.org/10.1038/s41586-023-06954-0.

[6] Z. Lin, H. Akin, R. Rao, B. Hie, Z. Zhu, W. Lu, N. Smetanin, R. Verkuil, O. Kabeli, Y. Shmueli, A. dos Santos Costa, M. Fazel-Zarandi, T. Sercu, S. Candido, A. Rives, Evolutionary-scale prediction of atomic-level protein structure with a language model, Science 379 (2023) 1123–1130. https://doi.org/10.1126/science.ade2574.

[7] J. Cheng, G. Novati, J. Pan, C. Bycroft, A. Žemgulytė, T. Applebaum, A. Pritzel, L.H. Wong, M. Zielinski, T. Sargeant, R.G. Schneider, A.W. Senior, J. Jumper, D. Hassabis, P. Kohli, Ž. Avsec, Accurate proteome-wide missense variant effect prediction with AlphaMissense, Science 381 (2023) eadg7492. https://doi.org/10.1126/science.adg7492. Data: https://doi.org/10.5281/zenodo.8360242.

[8] Z. Li, Y. Luo, Generalizable and scalable protein stability prediction with rewired protein generative models, Nat. Commun. 17 (2026) 891. https://doi.org/10.1038/s41467-025-67609-4.

[9] J. Ouyang-Zhang, D. Diaz, A. Klivans, P. Kraehenbuehl, Predicting a Protein's Stability under a Million Mutations, Adv. Neural Inf. Process. Syst. 36 (2023) 76229–76247. https://doi.org/10.52202/075280-3332.

[10] H. Dieckhaus, M. Brocidiacono, N.Z. Randolph, B. Kuhlman, Transfer learning to leverage larger datasets for improved prediction of protein stability changes, Proc. Natl. Acad. Sci. U. S. A. 121 (2024) e2314853121. https://doi.org/10.1073/pnas.2314853121.

[11] The UniProt Consortium, UniProt: the Universal Protein Knowledgebase in 2025, Nucleic Acids Res. 53 (2025) D609–D617. https://doi.org/10.1093/nar/gkae1010.

[12] J. Yang, A. Roy, Y. Zhang, BioLiP: a semi-manually curated database for biologically relevant ligand–protein interactions, Nucleic Acids Res. 41 (2013) D1096–D1103. https://doi.org/10.1093/nar/gks966.

[13] C. Zhang, X. Zhang, L. Freddolino, Y. Zhang, BioLiP2: an updated structure database for biologically relevant ligand–protein interactions, Nucleic Acids Res. 52 (2024) D404–D412. https://doi.org/10.1093/nar/gkad630.

[14] E.R. Benjamin, M.C. Della Valle, X. Wu, E. Katz, F. Pruthi, S. Bond, B. Bronfin, H. Williams, J. Yu, D.G. Bichet, D.P. Germain, R. Giugliani, D. Hughes, R. Schiffmann, W.R. Wilcox, R.J. Desnick, J. Kirk, J. Barth, C. Barlow, K.J. Valenzano, J. Castelli, D.J. Lockhart, The validation of pharmacogenetics for the identification of Fabry patients to be treated with migalastat, Genet. Med. 19 (2017) 430–438. https://doi.org/10.1038/gim.2016.122.

[15] M. Tsishyn, P. Hermans, M. Rooman, F. Pucci, Residue conservation and solvent accessibility are (almost) all you need for predicting mutational effects in proteins, Bioinformatics 41 (2025) btaf322. https://doi.org/10.1093/bioinformatics/btaf322.

[16] A.F. Rubin, J. Stone, A.H. Bianchi, B.J. Capodanno, E.Y. Da, M. Dias, D. Esposito, J. Frazer, Y. Fu, S.B. Grindstaff, M.R. Harrington, I. Li, A.E. McEwen, J.K. Min, N. Moore, O.G. Moscatelli, J. Ong, P.V. Polunina, J.E. Rollins, N.J. Rollins, A.E. Snyder, A. Tam, M.J. Wakefield, S.S. Ye, L.M. Starita, V.L. Bryant, D.S. Marks, D.M. Fowler, MaveDB 2024: a curated community database with over seven million variant effects from multiplexed functional assays, Genome Biol. 26 (2025) 13. https://doi.org/10.1186/s13059-025-03476-y. Data: https://doi.org/10.5281/zenodo.20840937.

[17] M. Cagiada, S. Bottaro, S. Lindemose, S.M. Schenstrøm, A. Stein, R. Hartmann-Petersen, K. Lindorff-Larsen, Discovering functionally important sites in proteins, Nat. Commun. 14 (2023) 4175. https://doi.org/10.1038/s41467-023-39909-0.

[18] M. Cagiada, N. Jonsson, K. Lindorff-Larsen, Decoding molecular mechanisms for loss-of-function variants in the human proteome, eLife (preprint) (2025). https://doi.org/10.7554/elife.108160.1.

[19] K. Ding, Z. Li, T. Tu, J. Luo, Y. Luo, Deconvolving mutation effects on protein stability and function with disentangled protein language models, bioRxiv (preprint) (2026). https://doi.org/10.64898/2026.02.03.703560.

[20] J. Otwinowski, Biophysical Inference of Epistasis and the Effects of Mutations on Protein Stability and Function, Mol. Biol. Evol. 35 (2018) 2345–2354. https://doi.org/10.1093/molbev/msy141.

[21] E.A. Galpern, X.S. Sanchis, C.W.J. Pugh, F. Billeci, J. Frazer, M. Dias, Blending physics-based and inverse folding models to disentangle variant effects on stability and function, bioRxiv (preprint) (2026). https://doi.org/10.64898/2026.07.30.741764. Data: https://doi.org/10.5281/zenodo.21241135.

[22] K. Tsuboyama, J. Dauparas, J. Chen, E. Laine, Y. Mohseni Behbahani, J.J. Weinstein, N.M. Mangan, S. Ovchinnikov, G.J. Rocklin, Mega-scale experimental analysis of protein folding stability in biology and design, Nature 620 (2023) 434–444. https://doi.org/10.1038/s41586-023-06328-6. Data: https://doi.org/10.5281/zenodo.7992926.

[23] M. Varadi, S. Anyango, M. Deshpande, S. Nair, C. Natassia, G. Yordanova, D. Yuan, O. Stroe, G. Wood, A. Laydon, A. Žídek, T. Green, K. Tunyasuvunakool, S. Petersen, J. Jumper, E. Clancy, R. Green, A. Vora, M. Lutfi, M. Figurnov, A. Cowie, N. Hobbs, P. Kohli, G. Kleywegt, E. Birney, D. Hassabis, S. Velankar, AlphaFold Protein Structure Database: massively expanding the structural coverage of protein-sequence space with high-accuracy models, Nucleic Acids Res. 50 (2022) D439–D444. https://doi.org/10.1093/nar/gkab1061.

[24] M. Steinegger, J. Söding, MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets, Nat. Biotechnol. 35 (2017) 1026–1028. https://doi.org/10.1038/nbt.3988.

[25] P. Notin, A. Kollasch, D. Ritter, L. Van Niekerk, S. Paul, H. Spinner, N. Rollins, A. Shaw, R. Orenbuch, R. Weitzman, J. Frazer, M. Dias, D. Franceschi, Y. Gal, D. Marks, ProteinGym: Large-Scale Benchmarks for Protein Fitness Prediction and Design, Adv. Neural Inf. Process. Syst. 36 (2023) 64331–64379. https://doi.org/10.52202/075280-2810.

[26] A.J. Faure, J.M. Schmiedel, P. Baeza-Centurion, B. Lehner, DiMSum: an error model and pipeline for analyzing deep mutational scanning data and diagnosing common experimental pathologies, Genome Biol. 21 (2020) 207. https://doi.org/10.1186/s13059-020-02091-3.

---

## Figure captions

**Figure 1. The readout, and why paired measurements are needed.** (a) What each kind of assay sees:
an abundance assay reads the folded fraction, an activity assay reads folded-and-functional, and a
kcal/mol measurement reads the folding energy itself. (b) Trained on every protein the two predicted
energies are not separated; restricting the readout to proteins measured both ways separates them, while
two standard remedies do not.

**Figure 2. The decomposition on proteins the model never saw.** (a) KRAS's seven measured free
energies against both predicted energies and against a zero-shot ESM-2 score, with the gap between the
two energies and its position-level bootstrap. (b) Every held-out protein measured both ways, folding
axis and functional axis. (c) How differently each predictor answers "is the fold broken" and "is the
binding broken". (d) Predicted against measured folding energy on KRAS, in kcal/mol, with the diagonal
dashed: the ordering transfers, the absolute scale does not.

**Figure 3. The position classes against annotations the model was not trained on.** (a) Enrichment
for Swiss-Prot active and binding sites; above 1 is enrichment, below 1 depletion. (b) The same classes
against ligand, peptide and nucleic-acid contacts from co-crystal structures, which are denser and
independently derived. (c) Active-site and (d) allosteric pockets of marketed drugs, each ranked within
its own protein by functional cost, where 0.5 is random. A filled mark is a pocket that beats its own
protein's compact patches at p < 0.05, uncorrected; pockets added after the analysis was run are drawn
in italics, never filled and never counted in the panel titles.

**Figure 4. Which variants a pharmacological chaperone rescues.** (a) Ranking α-galactosidase A's
labelled substitutions by each score, nothing fitted, with 95% bootstrap intervals over whole positions.
The intervals overlap, so each comparison is made on the same resampled variants for both scores; that
paired difference is printed under the axis. (b) The two predicted energies of the variants the drug
rescues against those it does not, with each group's median marked.

**Figure 5. How much paired data exists.** (a) What survives from the public corpus, step by step.
(b) Variants carrying both readouts, per candidate protein, against the threshold identifiability
requires — counted from the model's own label tables, which is why PTEN appears here although the survey
in (a) cannot see its activity assay. (c) The seven readout configurations, each scored
by holding out one paired training protein at a time. Two quantities per configuration: how correlated
the two predicted energies are on the held-out protein, where low is good, and the separation they
achieve there, where high is good. The separation barely distinguishes the configurations; the
correlation distinguishes them cleanly, and the configuration the model uses has the lowest.

**Supplementary Figure S1. Additivity.** (a) The published double-mutant benchmark, with the ceiling's
row support marked. (b) On one library measured both ways: each single mutant's two energies, obtained
by inverting the readout on its own measured fitness, summed and pushed back through the readout,
against the same doubles predicted by summing the measured fitnesses directly. This panel tests the
readout's functional form, not the network.

**Supplementary Figure S2. Both decompositions on every measurement they share.** Thirteen
measurements on five proteins. Folding rows compare the two methods' folding terms; activity and
binding rows compare their second terms, which is where they diverge.

---
