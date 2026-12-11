# Scoring a protein

The published model, its weights and one worked example: every substitution of KRAS scored on both
energies.

```
uv run python examples/score_protein.py
```

This takes a few seconds, downloads nothing, and writes `examples/kras/two_energies.csv`. The script
then compares what it wrote with `expected_two_energies.csv` and says whether they match.

## What goes in

Three files in `examples/kras/` describe the protein.

`P01116.fasta` is the sequence, from the UniProt human reference proteome.

`residues.csv` has one row per residue with the structure features the model reads: pLDDT, relative
solvent accessibility, the number of residues within 8 and within 12 ångströms, and half-sphere
exposure on the side-chain side and the other. They are computed from the protein's AlphaFold model.

`language_model.npz` holds what ESM-2 650M returns for the sequence, at the revision the paper pins:
the log-probability of each of the twenty amino acids at every position, and the last layer's vector
for every residue. Storing it is what lets the example run without the model, which is 2.6 GB.

`examples/weights/two_energy_model.pt` is the model of the paper: three seeds of the network, fitted on
the nine paired proteins and the mega-scale stability domains, with the feature scaling they were
trained under. It holds no training data.

## What comes out

One row per substitution, 3,591 for KRAS's 189 residues:

| column | meaning |
|---|---|
| `position`, `wt_aa`, `mut_aa` | the substitution |
| `ddg_fold` | the folding energy, kcal/mol; more negative is more destabilising |
| `ddg_func` | the functional energy, kcal/mol; more negative costs more function beyond folding |
| `esm_delta` | the language model's own log-odds for the substitution, for comparison |

The two energies order the substitutions of a protein. Their absolute scale does not transfer to a new
protein as it stands; the paper shows what goes wrong with it and that about twenty measured variants
put both axes on the protein's own kcal/mol scale.

The values in `expected_two_energies.csv` are the ones the paper's KRAS results are computed from, and
the ones the proteome-wide run gives for KRAS, to within rounding.

## A protein of your own

```
uv run python examples/score_protein.py --sequence mine.fasta --structure AF-XXXX-F1-model_v4.pdb --out mine.csv
```

Given a structure file instead of a residue table, the script computes the residue features from it,
and with no stored language-model outputs it runs ESM-2 650M itself. The first run downloads the model
from Hugging Face. The sequence in the FASTA file has to be the one the structure was predicted for.

For every human protein this has already been done: the paper scores all 217,670,004 substitutions of
the reference proteome, and `notebooks/F_science/scripts/proteome_atlas.py` is the script that did it.
