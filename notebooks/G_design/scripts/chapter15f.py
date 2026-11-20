"""15f: what the designs 15d produced actually cost, under our own two energies.

Chapters 15b and 15c measured the scorer: given substitutions somebody else had already measured, does
our ranking match the measurements. Chapter 15d built the loop that produces designs. Nothing so far has
put the two together -- the four sequences 15d wrote were audited for whether they touched a protected
position, and never scored.

This script closes that gap for one protein. It scores *every* substitution at *every* position of the
design target, not only the ones a design happened to make, for two reasons: a design is then a lookup
rather than a separate model run, and it makes a second question answerable -- of the 19 amino acids the
generator could have put at a position, where does the one it chose rank under our energies?

The models are cached. Phase G's functional energy is being retrained on ProteinGym's activity assays,
so these numbers will move; caching keeps the re-run cheap and the cache key is the training
configuration, not the date.

Writes:
  data/models/design_substitutions.parquet -- 560 positions x 19 alternatives, both energies
  data/models/design_changes.parquet       -- one row per change per design, joined to those energies
"""

from pathlib import Path

import numpy as np
import pandas as pd

from qafi_core import design, energy, stability

MODELS = Path("data/models")
WORK = Path("data/stability")
CACHE = MODELS / "energy_models_15f.pt"
DESIGNS = Path("results/design/O00257/seqs/AF-O00257-F1-model_v6.fa")
TARGET = "O00257"
SEEDS = (0, 1, 2)


def read_fasta(path: Path) -> list[tuple[str, str]]:
    """ProteinMPNN's output: the input sequence first, then one record per design."""
    records, header, buffer = [], None, []
    for line in path.read_text().splitlines():
        line = line.strip()
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(buffer)))
            header, buffer = line[1:], []
        elif line:
            buffer.append(line)
    records.append((header, "".join(buffer)))
    return records


# --- the models, trained on train-split proteins only ----------------------------------------------
def train():
    """14c's training set, decontaminated the way 15b has it; returns one model per seed."""
    splits = stability.load_splits(WORK / "mega_splits.pkl")
    mega = stability.add_features(
        stability.megascale(WORK / "Tsuboyama2023_Dataset2_Dataset3_20230416.csv", splits),
        pd.read_parquet(WORK / "structure.parquet"),
        pd.read_parquet(WORK / "residue_index.parquet"),
        np.load(WORK / "logprobs.npy"),
    )
    related = set(
        pd.read_parquet(WORK / "related_to_locked.parquet").query("domain_split in ['train', 'val']").domain
    )
    mega_train = mega[mega.split.isin(["train", "val"]) & ~mega.domain.isin(related)]
    print(
        f"stability rows {len(mega_train):,} on {mega_train.domain.nunique()} domains "
        f"(dropped {len(related)} homologous to the locked test proteins)"
    )
    labels = pd.read_parquet(MODELS / "train_variants.parquet")
    titles = pd.read_parquet(MODELS / "dataset_titles.parquet").set_index("dataset_id").title.to_dict()
    rows, vectors = energy.stack(
        mega_train,
        np.load(WORK / "vectors.npy", mmap_mode="r"),
        labels,
        pd.read_parquet(MODELS / "train_embeddings.parquet"),
        np.asarray(np.load(MODELS / "train_embeddings.npy", mmap_mode="r")),
        titles,
    )
    print(
        f"training rows {len(rows):,}: "
        + ", ".join(f"{k} {v:,}" for k, v in rows.kind.value_counts().items())
    )
    return [energy.fit(rows, vectors, energy.FEATURES, seed=s) for s in SEEDS]


def load_or_train():
    """The cache lives in ``qafi_core.energy`` so 15h scores on the same models without retraining."""
    models = energy.load(CACHE)
    if models is not None:
        print(f"loaded {len(models)} cached models from {CACHE}")
        return models
    models = train()
    energy.save(CACHE, models)
    print(f"trained {len(models)} seeds and cached them to {CACHE}")
    return models


models = load_or_train()

# --- the target's residues: features and vectors are already on disk -------------------------------
residues = pd.read_parquet(MODELS / "proteome_residues.parquet", filters=[("uniprot_id", "in", [TARGET])])
residues = residues.sort_values("position").reset_index(drop=True)
sequence = pd.read_parquet(MODELS / "proteome_sequences.parquet").set_index("uniprot_id").sequence[TARGET]
if "".join(residues.aa) != sequence:
    raise SystemExit("the residue table and the sequence disagree for " + TARGET)

index = residues[["position"]].assign(domain=TARGET)[["domain", "position"]]
logprobs = np.stack(residues.logprobs.values)
structure = residues.rename(columns={"uniprot_id": "domain"})[
    ["domain", "position", "aa", "plddt", "rsa", "contacts_8", "contacts_12", "hse_up", "hse_down"]
]

embed_index = pd.read_parquet(MODELS / "test_embeddings.parquet").query("uniprot_id == @TARGET")
embed_index = embed_index.sort_values("position")
if list(embed_index.position) != list(residues.position):
    raise SystemExit("the embedding index does not cover every residue of " + TARGET)
vectors = np.asarray(np.load(MODELS / "test_embeddings.npy", mmap_mode="r"))[embed_index.row.values]
print(f"{TARGET}: {len(residues)} residues, median pLDDT {residues.plddt.median():.1f}")

# --- score every alternative at every position -----------------------------------------------------
every = pd.DataFrame(
    {
        "domain": TARGET,
        "position": np.repeat(residues.position.values, len(energy.AMINO_ACIDS)),
        "wt_aa": np.repeat(residues.aa.values, len(energy.AMINO_ACIDS)),
        "mut_aa": np.tile(list(energy.AMINO_ACIDS), len(residues)),
    }
)
every = every[every.wt_aa != every.mut_aa].assign(ddg=0.0).reset_index(drop=True)
every = stability.add_features(every, structure, index, logprobs)
fold, func = zip(*(energy.energies(m, s, every, vectors, energy.FEATURES) for m, s, _ in models), strict=True)
every["ours_fold"] = np.mean(fold, axis=0)
every["ours_func"] = np.mean(func, axis=0)
print(f"scored {len(every):,} substitutions ({len(residues)} positions x 19 alternatives)")

# Where the chosen amino acid ranks among the 19 available at that position; 1 = our energies' favourite.
for column in ("ours_fold", "ours_func"):
    every[f"rank_{column.split('_')[1]}"] = (
        every.groupby("position")[column].rank(ascending=False, method="min").astype(int)
    )

keep = ["position", "wt_aa", "mut_aa", "plddt", "rsa", "ours_fold", "ours_func", "rank_fold", "rank_func"]
every[keep].to_parquet(MODELS / "design_substitutions.parquet", index=False)

# --- read the designs back as substitutions and join ----------------------------------------------
records = read_fasta(DESIGNS)
native, designs = records[0], records[1:]
if native[1] != sequence:
    raise SystemExit("the first FASTA record is not the wild-type sequence")
print(f"{len(designs)} designs read from {DESIGNS}")

sites = pd.read_parquet("data/sites/positions.parquet").query("uniprot_id == @TARGET")
ranked = design.rank_positions(sites[["position", "fold_cost", "func_cost"]], by="func")

changes = []
for n, (header, seq) in enumerate(designs, start=1):
    subs = design.substitutions(sequence, seq).assign(design=n, header=header)
    changes.append(subs)
changes = pd.concat(changes, ignore_index=True).merge(
    every[keep], on=["position", "wt_aa", "mut_aa"], how="left"
)
if changes.ours_fold.isna().any():
    raise SystemExit(f"{int(changes.ours_fold.isna().sum())} changes found no score")
changes.to_parquet(MODELS / "design_changes.parquet", index=False)

print(f"\n{'设计':>4} {'改动数':>6} {'落在最贵 10% 位置':>16} {'低 pLDDT 区的改动':>16}")
for n, g in changes.groupby("design"):
    protected = design.changes_on_protected(g, ranked, share=0.1)
    disordered = int((g.plddt < 70).sum())
    print(f"{n:>4} {len(g):>6} {protected:>16} {disordered:>16}")

print("\n--- 聚合方式：每条设计一个数（能量为正=有利）---")
table = []
for n, g in changes.groupby("design"):
    row = {"设计": n, "改动数": len(g)}
    for how in design.AGGREGATIONS:
        row[f"fold·{how}"] = round(design.score_design(g.ours_fold, how), 2)
        row[f"func·{how}"] = round(design.score_design(g.ours_func, how), 2)
    table.append(row)
print(pd.DataFrame(table).to_string(index=False))

print("\n--- 生成器挑的氨基酸，在我们的能量里排第几（19 个里，1=我们的首选）---")
print(
    changes.groupby("design")[["rank_fold", "rank_func"]]
    .median()
    .rename(columns={"rank_fold": "折叠能排名中位", "rank_func": "功能能排名中位"})
    .to_string()
)

print(f"\nwrote {MODELS / 'design_substitutions.parquet'} and {MODELS / 'design_changes.parquet'}")
