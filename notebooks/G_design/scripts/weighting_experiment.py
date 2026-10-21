"""Does equalising the loss across proteins, not only across assays, help the functional energy?

The functional energy's only supervision is 49 activity assays on 24 proteins, and one protein carries 8
of them. Under the existing weighting every assay counts the same, so that protein carries a sixth of the
signal; under per-protein weighting every protein counts the same.

Two models are trained, identical but for that flag, and compared on the same two exams the phase already
uses: the 128 held-out assays, and KRAS's binding axis, which is where the functional energy is actually
tested.
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from qafi_core import energy, stability

MODELS = Path("data/models")
WORK = Path("data/stability")
MPNN = Path("data/mpnn_probs")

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

# how lopsided the functional supervision is, before anything is trained
act = rows[rows.kind == energy.ACTIVITY]
per = act.groupby("protein").dataset.nunique().sort_values(ascending=False)
print(
    f"activity supervision: {len(per)} proteins, {int(per.sum())} assays; "
    f"the largest holds {per.iloc[0]} of them ({per.iloc[0] / per.sum():.1%})"
)

# --- the two models --------------------------------------------------------------------------------
trained = {}
for flag in (False, True):
    trained[flag] = [
        energy.fit(rows, vectors, energy.FEATURES, {"per_protein": flag}, seed=s) for s in (0, 1, 2)
    ]
    print(f"trained per_protein={flag}")


def predict(models, frame, emb):
    f = [energy.energies(m, sc, frame, emb, energy.FEATURES) for m, sc, _ in models]
    return np.mean([x[0] for x in f], axis=0), np.mean([x[1] for x in f], axis=0)


# --- exam 1: the 128 held-out assays ---------------------------------------------------------------
test = pd.read_parquet(MODELS / "test_variants.parquet")
index = pd.read_parquet(MODELS / "test_embeddings.parquet").set_index(["uniprot_id", "position"]).row
test["row"] = index.reindex(pd.MultiIndex.from_arrays([test.uniprot_id, test.uniprot_position])).values
test = test.dropna(subset=["row"]).copy()
test["row"] = test.row.astype(int)
test["mut_aa"] = test.alt_aa
test["esm_wt"] = test.esm_wt_logprob
emb = np.asarray(np.load(MODELS / "test_embeddings.npy", mmap_mode="r"))

mpnn_ok = set(pd.read_parquet(MPNN / "mpnn_logp_index.parquet").uniprot_id.unique())
test = test[test.uniprot_id.isin(mpnn_ok)]
span = test.groupby("dataset_id").plddt.median()
test = test[test.dataset_id.map(span) >= 70]
test = test.groupby("dataset_id").filter(lambda g: len(g) >= 200 and g.label.nunique() > 10)
print(
    f"\nexam 1: {test.dataset_id.nunique()} assays, {test.uniprot_id.nunique()} proteins, "
    f"{len(test):,} variants"
)

out = []
for flag, models in trained.items():
    f, u = predict(models, test, emb)
    t = test.assign(fold=f, func=u, both=f + u)
    row = {"per_protein": flag}
    for name, col in (("折叠能", "fold"), ("功能能", "func"), ("两个相加", "both")):
        row[name] = round(
            float(
                np.median([stats.spearmanr(g.label, g[col]).statistic for _, g in t.groupby("dataset_id")])
            ),
            3,
        )
    out.append(row)
print(pd.DataFrame(out).to_string(index=False))

# --- exam 2: KRAS, where the functional energy is actually tested ----------------------------------
k = pd.read_parquet("data/kras/kras_predictions.parquet")
k["mut_aa"] = k.alt_aa
# the frame's `row` indexes the big test matrix; KRAS has its own 189-row one, so rebuild the pointer
kidx = pd.read_parquet("data/kras/kras_index.parquet").reset_index(drop=True)
kidx["krow"] = np.arange(len(kidx))
k["row"] = kidx.set_index("position").krow.reindex(k.position).values
if k.row.isna().any():
    raise SystemExit("some KRAS positions have no residue vector")
k["row"] = k.row.astype(int)
kv = np.load("data/kras/kras_vectors.npy", mmap_mode="r")
BIND = [
    "binding_RAF1",
    "binding_PIK3CG",
    "binding_RALGDS",
    "binding_SOS1",
    "binding_DARPinK27",
    "binding_DARPinK55",
]
k["binding"] = k[BIND].mean(axis=1)

print(f"\nexam 2: KRAS, {len(k):,} substitutions (held out with its only relative)")
out = []
for flag, models in trained.items():
    f, u = predict(models, k, np.asarray(kv))

    def rho(measured, predicted):
        """Not every substitution was measured against every partner, so drop the pairs that are not."""
        ok = measured.notna().values
        return round(stats.spearmanr(measured[ok], predicted[ok]).statistic, 3)

    row = {
        "per_protein": flag,
        "折叠能 vs 实测折叠": rho(k.folding, f),
        "功能能 vs 实测结合": rho(k.binding, u),
    }
    for b in BIND:
        row[b.replace("binding_", "")] = rho(k[b], u)
    out.append(row)
print(pd.DataFrame(out).to_string(index=False))
print("\n（KRAS 的实测是 ddG，高=损伤大；我们的能量高=有利，所以负相关是对的，看绝对值）")
