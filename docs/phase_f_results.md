# Phase F: the science, in numbers

What these numbers add up to is in [`contributions.md`](contributions.md); this page is the numbers themselves.

Every number below is produced by a notebook in `notebooks/F_science/` and recorded in MLflow. The test
proteins were fixed in notebook 07a and the exam was opened once; each chapter says what it held out.

## 14a · Folding stability in kcal/mol

Trained on the mega-scale dataset (Tsuboyama et al. 2023) using the split published with ThermoMPNN, so
the numbers sit beside theirs. 28 held-out domains, 28,172 mutations.

| Model | Spearman | Pearson | Median per domain | RMSE (kcal/mol) |
|---|---|---|---|---|
| Burial × ESM-2 log-odds (zero parameters) [†](#baseline) | 0.442 | 0.515 | 0.582 | — |
| **Ours, comparable (270 domains)** | **0.691** | **0.723** | **0.764** | **0.736** |
| Ours, decontaminated (218 domains) | 0.681 | 0.711 | 0.759 | 0.744 |
| ThermoMPNN (published) | 0.725 | 0.754 | 0.77 | 0.708 |
| SPURS (published) | 0.74 | 0.78 | 0.83 | — |

<a id="baseline"></a>† **What the zero-parameter baseline is, exactly.** Tsishyn et al. 2025 argue that residue conservation
times solvent accessibility is almost all you need, using a log-odds ratio taken from a multiple
sequence alignment. The baseline here keeps the form and the burial term but substitutes **ESM-2's
log-odds for the alignment's**, because the alignments were not built. It is therefore a
language-model variant of their baseline, not a reproduction of it, and it should be read as "burial
plus a free zero-shot score" rather than "conservation". The same column appears in 14e.

Reproduced the published filtering chain exactly (776,298 → 607,839 → 391,090 → 272,712) and traced a
140-row discrepancy in the paper's stated test size to wild-type control rows.

**Cross-dataset leakage:** 56 mega-scale domains are homologous to this project's locked test proteins.
52 of them are on the mega-scale train or validation side and are the ones removed (270 domains → 218);
the other 4 sit in the mega-scale test split and stay, since removing test rows would change the
benchmark rather than clean the training set. Removing the 52 costs 0.010 Spearman, and everything
downstream uses the decontaminated model.

**Double mutants** (added 2026-10-21). SPURS publishes a second benchmark on the same split: the 22,081
doubles of those 20 test domains. A single-substitution model enters by summing its two components, as
the `-additive` rows do. Spearman:

| Method | Spearman | |
|---|---|---|
| Summing *measured* singles | **0.744** | the ceiling for any additive method, on the 17,920 rows that have it |
| SPURS (predicts doubles directly) | 0.59 | |
| MutateEverything | 0.54 | |
| SPURS-additive | 0.52 | |
| **Ours-additive** | **0.496** | 4th of 9 |
| ThermoMPNN-additive | 0.45 | |
| ESM2-additive | 0.40 | |
| DDGun-3D / DDGun-seq | 0.36 / 0.33 | |
| ProteinMPNN-additive | 0.16 | |

0.474 on the 19,682 genuine doubles (2,399 of the 22,081 carry a synonymous component such as
`V9Q:F19F` and are singles in disguise; SPURS counts them, so the headline figure keeps its convention).
Median per domain 0.724.

**The ceiling is not on the same rows as the rest of the table.** Summing *measured* singles needs both
components to have been measured, which holds for 17,920 of the 22,081 doubles; the predicted rows are
scored on all 22,081, as the published numbers are. On the matched 17,920 our additive entry scores
0.4605 rather than 0.496, so the distance to the ceiling is larger than reading down the column
suggests. The table keeps the published convention so the rows stay comparable with SPURS', and this
paragraph is the correction.

The gap to SPURS is smaller on doubles than on singles, but the two figures are different metrics and
should be named: 0.024 is ours-additive against SPURS-additive on pooled doubles, while 0.066 is the
median-per-domain gap on singles (the pooled singles gap is 0.049, and SPURS predicting doubles directly
is 0.094 ahead of us). Either way it is single-mutant accuracy that lags, not the summing. And every
published model sits far below the 0.744 ceiling, which agrees with chapter 15: most of the apparent
non-additivity in this dataset is assay range compression, not epistasis left on the table.

## 14b · Sequencing reads to fitness

Reprocessed a published ddPCA experiment (PSD95-PDZ3, Faure et al. 2022) from the raw FASTQ with the
authors' own DiMSum version and settings, wrapped in Nextflow on AWS Batch.

| | Binding | Abundance |
|---|---|---|
| Variants shared with the deposited table | 7,901 | 6,291 |
| **Pearson** | **1.0000** | **1.0000** |
| Median absolute difference | 9.1e-05 | 1.9e-04 |

Slope 0.9998, intercept −0.0001. The variants only one side has are the noisy ones (median sigma 0.197
against 0.107 for the shared set).

## 14c · Two energies instead of one score

A thermodynamic readout layer: abundance assays see the folded fraction, activity assays see
folded-and-functional. The decomposition is only identifiable for proteins measured both ways, so the
readout is fitted on the nine such proteins.

**Held out: KRAS**, whose only relative HRAS is also on the locked test side, against the folding and six
binding free energies Weng et al. 2024 inferred in kcal/mol.

| Measured | Our folding energy | Our functional energy | ESM-2 (one score) |
|---|---|---|---|
| Folding ΔΔG | **0.369** | 0.245 | 0.366 |
| Binding, median of six partners | 0.202 | **0.312** | 0.362 |

The right energy wins all seven comparisons. Resampling whole positions rather than mutations (the 19
substitutions at a position are not independent), six of the seven stay significant (p ≤ 0.016) and
DARPin K27 does not (p = 0.06). Two more held-out proteins measured both ways: abundance follows the
folding energy in both CYP2C9 and G6PD (100% of position resamples); activity beyond what abundance
explains follows the functional energy in G6PD (100%) but not in CYP2C9 (72%). A single ESM-2 score
gives essentially the same answer for folding and for binding; two energies tell them apart. We do not
beat ESM-2 on absolute binding accuracy.

**Against another two-energy method** (added 2026-10-21). Galpern et al. 2026 decompose a variant's cost
into a folding energy and a "dark energy" for constraints beyond folding, also in kcal/mol, by blending
an inverse-folding model with the AWSEM potential; their precomputed scores are public (Zenodo
10.5281/zenodo.21241135). On the same 3,076 KRAS substitutions, matched on position and substitution:

| | Measured folding | Measured binding, mean over six partners | Function term wins on |
|---|---|---|---|
| **Ours** (fold / func) | **0.368** / 0.243 | 0.205 / **0.320** | **6 of 6 partners** |
| **Theirs** (fold / dark) | **0.416** / 0.248 | 0.188 / 0.062 | **0 of 6 partners** |

Signs are opposite because the conventions are; magnitudes are compared. Their folding energy is the
better of the two, by 0.416 to 0.368. Their dark energy does not track binding: it averages 0.062 and
loses to their own folding term on every partner, while our functional energy averages 0.320 and wins on
all six. The likely reason is supervision — their decomposition is unsupervised, a subtraction of physics
from an evolutionary score, while the functional energy here is pinned by activity and binding assays.

Stated fairly: their paper does not run this test. It uses KRAS qualitatively, to point out regions that
cost folding but carry no dark energy, and never reports dark energy against measured binding energies.
This is a new comparison, not a failure to reproduce their results — though binding is the case their own
discussion calls the clearest for dark energy's thermodynamic interpretation.

**Extended to every overlap, 2026-11-20** (14g). One protein is not a benchmark. Four more of their
genes are locked test proteins here with measurements attached — EP300 and PBRM1 with abundance assays,
TP53 and SPOP with activity assays — for 13 measurements on five proteins:

| Axis | Measurements | Ours, median | Theirs, median | Ours wins |
|---|---|---|---|---|
| Folding (two abundance assays and KRAS's measured folding energy) | 3 | 0.368 | 0.416 | **2 of 3** |
| Function (activity and binding) | 10 | **0.349** | 0.051 | **10 of 10** |

So the concession above has to be narrowed: **their folding axis is better on KRAS, not in general** —
we win on EP300 (0.354 to 0.330) and PBRM1 (0.626 to 0.604). Their dark energy sits at or below zero on
all five proteins (−0.18 to +0.13). TP53 and SPOP have no abundance assay of their own, so those rows
compare accuracy rather than separation; on p53 our folding energy (0.646) beats our functional one
(0.619), which is what an activity assay seeing folding too looks like.

**Energies add, fitness does not.** Single mutants alone fix each substitution's two energies; the
doubles are then predicted with nothing fitted to them:

| | Abundance R² | Binding R² |
|---|---|---|
| **Energies add** | **0.742** | **0.840** |
| Fitness adds | −0.041 | −0.127 |
| Worse of the two | 0.675 | 0.711 |

## 14d · What each position is for

The two energies averaged over a position's 19 substitutions: structural, functional, both or tolerant.
118 proteins, 103,744 positions, 1.97M substitutions.

**Against UniProt's annotated functional sites** (never shown to the model):

| Position is | Positions | Odds ratio | p (enrichment) | p (depletion) |
|---|---|---|---|---|
| Both | 17,851 | **7.16** | 4e-77 | — |
| Functional | 8,133 | **3.33** | 6e-18 | — |
| Structural | 8,133 | 0.22 | 1.0 | 2e-07 |
| Tolerant | 69,627 | 0.10 | 1.0 | 2e-92 |

Fisher's exact test, one position per row, against the 58,252 positions Swiss-Prot annotates as active
or binding sites across 6,379 human proteins. A feature covering a range of residues contributes every
residue in it; an earlier parse kept only each range's first position, which discarded 21,997 annotated
residues and gave 9.31 / 2.72 / 0.21 / 0.08 instead. The last two rows are *depletions*, so their enrichment
p of 1.0 is not a null result — read the depletion column.

**Against pockets that marketed drugs bind** — where their residues rank inside their own protein by
functional cost (0 = most sensitive):

| Pocket | Residues | Pocket | Elsewhere | p |
|---|---|---|---|---|
| KRAS switch-II (sotorasib, 6OIM) | 17 | **0.233** | 0.532 | 0.0012 |
| ABL1 myristoyl (asciminib, 5MO4) | 18 | **0.235** | 0.506 | 0.0014 |
| SHP2 tunnel (SHP099, 5EHR) | 15 | 0.504 | 0.500 | 0.41 |

One-sided Mann–Whitney, the pocket's residues against the rest of that protein's positions.

SHP2's tunnel is a conformational switch at a three-domain junction, which a folded-and-functional model
does not represent — a real boundary of the method.

**More checks, all on proteins the model never saw:**

| Check | Truth | Result |
|---|---|---|
| Four classes against measured ones | KRAS energies; CYP2C9 and G6PD abundance + activity beyond abundance | agreement 59% / 55% / 65% vs chance 42% / 40% / 38%, kappa 0.29 / 0.24 / 0.43, p = 1e-4 (0 of 10,000 label permutations reached it, which is the floor of the test) |
| Folding axis | abundance assays of 102 test proteins | abundance tracks the folding cost better than the functional cost in **75 of 102 proteins** (sign test, p 1e-6). Pooling positions across proteins, functional ones lose far less protein than structural ones (p 5e-30) — but that test ignores clustering within a protein, so the per-protein figure is the one to quote |
| Functional axis | BioLiP ligand, peptide and nucleic-acid contacts (1,582 residues, 5.6x as many as UniProt annotates here) | functional positions enriched 4.5x, structural 0.65x, tolerant 0.23x; same direction in 42 of 44 proteins (p 6e-11) |
| Drug pockets | BioLiP co-crystals of 21 approved drugs (28 listed in advance) | active-site pockets significant in 15 of 16, allosteric in 2 of 5 (4 of 8 with the three above); the functional cost ranks the pocket ahead of ESM-2 in 19 of 21 (p 1e-4) |

The classes are good for prioritising positions, not a verdict on each one: per class they recover
between 1.8 and 4 in ten measured positions. Allosteric pockets at subunit interfaces (IDH1, IDH2) and in the membrane
(CFTR) join SHP2 as the method's blind spot.

The map is served: 103,744 rows in the S3 lake behind a Glue table and a `sites_current` view, a
`/v1/proteins/{protein}/sites` route on the API, and a `get_site_map` tool for the agent. KRAS's three
oncogenic hotspots G12, G13 and Q61 rank 11th, 26th and 44th of its 189 positions by functional cost.

## 14e · Which variants a pharmacological chaperone rescues

Migalastat is approved for Fabry disease, and Benjamin et al. (Genet Med 2017; published online 2016)
report which GLA variants respond in a cell assay and which do not — 600 mutant forms tested in HEK-293
lysates, called amenable at ≥1.20-fold activity over baseline *and* ≥3.0% of wild-type. 555 labelled
substitutions parsed (254 rescued). GLA is absent from every split and unrelated to any training
protein (smallest E-value to any of them 8.5e-04, against a 1e-05 threshold).

**Two protocols, not one.** The single-score table is plain ranking over all 555 with nothing fitted, so
there is nothing to leak. Only the combined table fits anything — a logistic regression on two or three
coefficients, over GLA's own labels, under five-fold cross-validation grouped by residue position. The
energies themselves are zero-shot either way; the combination weights are not.

| Score, nothing fitted | AUROC | 95% interval | AUPRC |
|---|---|---|---|
| **Our functional energy alone** | **0.759** | 0.720–0.799 | 0.650 |
| ESM-2 log-odds | 0.729 | 0.686–0.772 | 0.646 |
| Burial × ESM-2 log-odds | 0.715 | 0.668–0.758 | 0.597 |
| Our folding energy alone | 0.693 | 0.652–0.737 | 0.629 |
| Solvent accessibility alone | 0.631 | — | 0.539 |

| Combined, grouped cross-validation | AUROC | AUPRC |
|---|---|---|
| **Two energies + burial** | **0.769** | 0.684 |
| Two energies | 0.764 | 0.646 |
| ESM-2 + two energies | 0.763 | 0.649 |
| ESM-2 | 0.725 | 0.636 |

Three things the tables do not say on their own. **The intervals overlap**: 0.759 against ESM-2's 0.729
is not a separated comparison, and no paired test over the same resamples has been run, so the
difference is suggestive rather than established. **Adding ESM-2 to the two energies does not help**
(0.763 against 0.764), which is the row that bears on whether the energies carry anything the language
model does not. **Nine variants that appear in both the amenable and the non-amenable table were
dropped**, and two of the 555 are not single substitutions but the trailing residue of a compound
change, so 553 is the defensible count; neither changes the ranking.

The labels are also a binarisation of a continuous measurement: the supplement reports fold-change and
percent of wild-type per variant, and regressing against those directly would be a stronger test than
AUROC against the threshold.

The direction on the folding energy was the opposite of the prior: rescued variants are mildly
destabilised (median folding energy −0.80 against −1.36) with the functional side comparatively intact
(−0.14 against −0.58). The reading that the drug's binding site is what stays intact is an
interpretation of migalastat's known mechanism, not something this chapter measures — no
distance-to-active-site quantity is computed anywhere in it.

## 14g · How much paired data exists, and what more of it buys

14c says the nine proteins measured both ways are what limits the method. This chapter measures that
claim instead of repeating it, by surveying MaveDB's whole public corpus.

**The ceiling.** Of 2,777 score sets, 748 are human, current and protein-coding; 23 proteins carry both
an abundance and an activity readout. Curation on what the assay measured removes a predictor's output
deposited beside real assays, two score sets that merge an abundance and an activity column, a
gain-of-function toxicity assay, a no-selection control arm and two antibody-epitope assays used as
surface-display controls. What survives has to clear one more bar that follows from the identifiability
argument itself: identifiability comes from a *variant* measured both ways, so a protein counts only
when at least 500 variants carry both readouts. SRC fails it outright — its abundance assay covers one
small domain and its activity assays the catalytic domain, with **zero** variants in common.

**The public corpus holds eleven such proteins. The published model already used nine.**

**What the two extra proteins buy: nothing measurable.** Five readout configurations were compared by
leave-one-protein-out over the paired training proteins — the choice is made on training proteins
because picking it on KRAS would turn the locked test set into a selection set. Mean separation runs
from 0.133 to 0.179 and **none beats the published nine significantly** (best Wilcoxon p = 0.12), while
the same configuration varies by ±0.12 from protein to protein. Adding ProteinGym's 14 activity-only
proteins does not improve separation either.

**A new held-out protein, and the cleanest functional result of the four.** CRX is paired, locked on the
test side, and was never scored by the published model:

| Held-out protein | Abundance ~ folding energy | Activity beyond abundance ~ functional energy |
|---|---|---|
| KRAS (measured kcal/mol) | 0.368 vs 0.244 | binding 0.312 vs 0.202, 7 of 7 in direction |
| CYP2C9 | 0.618 vs 0.453 | 0.253 vs 0.237 (not significant) |
| G6PD | 0.520 vs 0.367 | 0.563 vs 0.402 |
| **CRX** (new) | **0.613 vs 0.405** | **0.435 vs 0.112** |

Folding axis: significant on all four. Functional axis: three of four, CYP2C9 still the exception.

**Adding activity-only proteins helps accuracy slightly, not separation.** With ProteinGym's assays the
binding median rises from 0.312 to 0.323 and CRX's functional side from 0.435 to 0.458, keeping 7 of 7
in direction and 6 significant — still below a single ESM-2 score's 0.362 on binding. Worth noting: that
configuration was *last* of the five on the cross-validated separation and among the best on the exam,
which is itself a measure of how little signal there is to select on.

**Four data problems found and fixed**, each pinned by a unit test: the abundance word list missed
"trafficking" and "membrane proximity", so rhodopsin's and KCNH2's surface assays were being read as
activity; three gain-of-function screens (Aβ42 aggregation, two MPL transformation assays) were entering
the training set as loss-of-function; a cached model could not score (it loads onto the CPU while
scoring happens on the GPU); and the cache rebuilt the network at the module's default size rather than
the size it was trained at. A tempting shortcut was measured and rejected: orienting an unanchored assay
by the skew of its score distribution is wrong for one set in eight, and wrong exactly where most
variants are damaging.

## Appendix 14x · How many measurements are worth it

Not on the main line: this chapter does not use the two energies. It asks a deployment question —
what the released model is worth to a lab that can only measure a few dozen variants.

128 assays of 92 locked test proteins treated as new projects, scored by the model 09b registered as
`@champion`. A few-shot model has to beat the prediction the project already has for free, so every table
is run twice: starting from the public ESM-2 zero-shot score, and starting from ours. Median Spearman on
the variants not measured:

| Measured variants | 24 | 48 | 96 | 192 | 288 | 384 |
|---|---|---|---|---|---|---|
| ESM-2 zero-shot (measure nothing) | 0.420 | 0.420 | 0.419 | 0.422 | 0.419 | 0.419 |
| **Our stability score** (measure nothing) | **0.588** | **0.588** | **0.588** | 0.589 | 0.588 | 0.587 |
| **Our function score** (measure nothing) | **0.576** | **0.576** | **0.576** | 0.577 | 0.576 | 0.577 |
| One-hot + ridge | 0.175 | 0.272 | 0.396 | 0.506 | 0.555 | 0.580 |
| ESM-2 + ridge | 0.323 | 0.388 | 0.448 | 0.512 | 0.542 | 0.559 |
| ESM-2 + zero-shot + ridge | 0.347 | 0.414 | 0.479 | 0.547 | 0.580 | 0.597 |
| ESM-2 + our stability score + ridge | 0.361 | 0.427 | 0.493 | 0.561 | 0.595 | 0.612 |
| **ESM-2 + our function score + ridge** | **0.361** | **0.429** | **0.495** | **0.564** | **0.597** | **0.614** |

Our function score beats the zero-shot one as a free starting line in 97% of assays (mean +0.156,
p = 2e-22); the stability score in 92% (+0.168). Both are reported because neither is picked per assay
type — choosing by assay kind would be choosing with knowledge of the answer.

**The released score is worth about 300 measurements.** The standard pipeline has to measure 288 variants
to reach 0.580, which is where our score starts for free. Accordingly the crossover moves: fitting beats
the zero-shot start after a median of 48 measured variants, but beats our score only after a median of
288, and in 37% of assays 384 measurements still do not beat it. As a ridge feature the same score adds
only 0.014–0.017 at every budget — almost all of its value is in the starting point, not the fitting.

**Design loop**, 96 per round, four rounds, 3 seeds, median over assays (mean in brackets):

| | Best variant found | Top 1% found |
|---|---|---|
| Random | 0.960 | 4 (6.40) |
| Greedy, from zero-shot | 0.998 | 6 (9.25) |
| UCB, from zero-shot | 0.999 | 7 (9.30) |
| **UCB, from our score** | **1.000** | **7 (9.51)** |

Paired per assay: guided picking finds +3.11 more of the top 1% than random (91% of assays, p = 3e-20),
but our prior beats the zero-shot prior by only +0.21 variants (p = 1e-4), and UCB does not beat greedy
(p = 0.65). Once the first 96 real measurements are in, the data outweighs the prior: **the model's value
is front-loaded**, which is visible only because our own model was compared against the public one.

These proteins were already opened once in 09a, so this is a second question asked of the same exam —
the numbers are estimates, not a fresh test.

## What is not claimed

- Absolute accuracy is not state of the art: 14a is behind SPURS, and 14c does not beat a single ESM-2
  score on binding. What the two energies add is **which kind of damage**, not a higher score.
- Nothing here is a clinical tool. 14e's labels are an in-vitro cell assay used as an ML benchmark.
- The decomposition needs proteins measured both ways; there are nine in this training set. 14g went
  looking for more and found that the whole public corpus holds only two, and that adding them changes
  nothing measurable — so this is a limit of the available measurements, not a backlog of data
  engineering.
