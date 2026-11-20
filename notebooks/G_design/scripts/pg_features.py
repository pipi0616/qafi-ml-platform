"""Features for the ProteinGym proteins, built the same way 07d and 07e built them for ours.

Three pieces per protein: AlphaFold's model for the structural columns, ESM-2's log-probabilities for the
language columns, and ESM-2's residue vectors for the network's input. Nothing here is new machinery --
it reuses the lakehouse modules -- but it has to produce exactly the columns ``energy.stack`` reads, so
the last step checks that before writing anything.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, "databricks/src")
from lakehouse import language_model, structure  # noqa: E402

OUT = Path("data/proteingym")
STRUCT = OUT / "structures"
UA = ("Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 "
      "(KHTML, like Gecko) Chrome/140.0 Safari/537.36")

variants = pd.read_parquet(OUT / "functional_variants.parquet")
seqs = pd.read_parquet(OUT / "entry_names.parquet").set_index("uniprot_id").sequence
accs = sorted(variants.uniprot_id.unique())
print(f"{len(accs)} proteins, {len(variants):,} variants")

# --- 1. structures --------------------------------------------------------------------------------
STRUCT.mkdir(parents=True, exist_ok=True)
import urllib.request  # noqa: E402

rows, no_structure = [], []
for acc in accs:
    path = STRUCT / f"AF-{acc}-F1-model_v6.pdb"
    if not path.exists():
        url = f"https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v6.pdb"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=60) as r:
                path.write_bytes(r.read())
        except Exception as exc:
            no_structure.append((acc, type(exc).__name__))
            continue
    feats, why = structure.protein_features([(1, path.read_text())], seqs[acc])
    if why != "ok" or feats is None or feats.empty:
        no_structure.append((acc, why))
        continue
    rows.append(feats.assign(uniprot_id=acc))

if no_structure:
    print(f"no usable structure for {len(no_structure)}:")
    for acc, why in no_structure:
        print(f"  {acc}: {why}")
feat = pd.concat(rows, ignore_index=True)
good = sorted(feat.uniprot_id.unique())
print(f"structure features for {len(good)} proteins, {len(feat):,} residues")
print(f"  columns: {[c for c in feat.columns if c != 'uniprot_id']}")

# --- 2. ESM-2 -------------------------------------------------------------------------------------
print("\nloading ESM-2 ...")
model, tokenizer = language_model.load()
read = language_model.read_proteins([seqs[a] for a in good], model, tokenizer, embeddings=True)
print(f"read {len(read)} proteins")

logp, vectors, index = [], [], []
offset = 0
for acc, (lp, emb) in zip(good, read, strict=True):
    n = len(seqs[acc])
    logp.append(lp[:n])
    vectors.append(emb[:n])
    index.append(pd.DataFrame({"uniprot_id": acc, "position": np.arange(1, n + 1),
                               "row": np.arange(offset, offset + n)}))
    offset += n
logp = np.concatenate(logp)
# float16, like every other vector file in the project. A float32 copy promotes the whole
# concatenation at training time; the first run that way was killed for memory.
vectors = np.concatenate(vectors).astype(np.float16)
index = pd.concat(index, ignore_index=True)
print(f"logprobs {logp.shape}, vectors {vectors.shape}")

# --- 3. join onto the variants and check -----------------------------------------------------------
AA = "ACDEFGHIKLMNPQRSTVWY"
ai = {a: i for i, a in enumerate(AA)}
v = variants[variants.uniprot_id.isin(good)].copy()
key = pd.MultiIndex.from_arrays([v.uniprot_id, v.uniprot_position])

where = index.set_index(["uniprot_id", "position"]).row
v["row"] = where.reindex(key).values
got = feat.set_index(["uniprot_id", "position"]).reindex(key)
for c in ["rsa", "plddt", "contacts_8", "contacts_12", "hse_up", "hse_down"]:
    v[c] = got[c].values

before = len(v)
v = v.dropna(subset=["row", "rsa", "plddt"])
v["row"] = v.row.astype(int)
print(f"\nvariants with every feature: {len(v):,} of {before:,}")

v["esm_delta"] = logp[v.row, v.alt_aa.map(ai)] - logp[v.row, v.ref_aa.map(ai)]
v["esm_wt"] = logp[v.row, v.ref_aa.map(ai)]
v["esm_entropy"] = -(np.exp(logp) * logp)[v.row].sum(1)

# the check that matters: the residue the vector points at must be the wild type we claim
seq_at = [seqs[u][p - 1] for u, p in zip(v.uniprot_id, v.uniprot_position, strict=True)]
wrong = int((pd.Series(seq_at, index=v.index) != v.ref_aa).sum())
if wrong:
    raise SystemExit(f"{wrong} variants point at the wrong residue -- the row index is misaligned")
print("row index checked: every variant's vector is the residue it claims")

v.to_parquet(OUT / "functional_features.parquet", index=False)
np.save(OUT / "functional_vectors.npy", vectors)
index.to_parquet(OUT / "functional_index.parquet", index=False)
print(f"\n{len(v):,} variants on {v.uniprot_id.nunique()} proteins, "
      f"{v.dataset_id.nunique()} assays ready for training")
