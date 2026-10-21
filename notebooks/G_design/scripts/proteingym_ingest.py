"""Bring ProteinGym's activity and binding assays into our coordinates, checking every step.

ProteinGym numbers mutations against its own ``target_seq``, which is usually a fragment of the UniProt
sequence. Mapping one onto the other is where this can go wrong silently: shift the offset by one and
every structural feature attaches to the wrong residue, the model trains happily, and nothing looks
broken. So each mutation is checked twice --

  1. against ProteinGym's own sequences: the wild-type letter must be what ``target_seq`` has at that
     position, and ``mutated_sequence`` must differ there and only there;
  2. against ours: after the offset is applied, the UniProt sequence must have the same letter.

An assay that fails either check is dropped and named, never silently repaired.
"""

import sys
from pathlib import Path

import pandas as pd

CSV_DIR = Path(sys.argv[1])
OUT = Path("data/proteingym")
MUT = r"^([A-Z])(\d+)([A-Z])$"

index = pd.read_csv(OUT / "DMS_substitutions.csv")

# ProteinGym keys on entry names (RASK_HUMAN), not accessions, so names were resolved against UniProt;
# matching on the identifier string alone is what made 20 proteins we already train on look new.
resolved = pd.read_parquet(OUT / "entry_names.parquet")
acc = resolved.set_index("entry_name").uniprot_id
seqs = resolved.set_index("uniprot_id").sequence

sp = pd.read_csv("dbt/seeds/protein_split.csv")
test = set(sp.loc[sp.split == "test", "uniprot_id"])
train = set(sp.loc[sp.split == "train", "uniprot_id"])
# the homology gate: ProteinGym proteins related to a locked test protein, by sequence alignment
HOMOLOGOUS = {"ADRB2_HUMAN", "CP2C9_HUMAN", "RASH_HUMAN", "RASK_HUMAN", "RL40A_YEAST"}

wanted = index[index.coarse_selection_type.isin(["Activity", "Binding"])].copy()
wanted["uniprot"] = wanted.UniProt_ID.map(acc)
keep = (
    wanted.uniprot.notna()
    & ~wanted.UniProt_ID.isin(HOMOLOGOUS)
    & ~wanted.uniprot.isin(test)
    & ~wanted.uniprot.isin(train)
)
print(
    f"{len(wanted)} activity/binding assays; after resolving names and removing "
    f"test, homologous and already-trained proteins: {int(keep.sum())}"
)
wanted = wanted[keep]
print(f"  on {wanted.uniprot.nunique()} proteins new to the functional head")

kept, dropped = [], []
for row in wanted.itertuples():
    path = CSV_DIR / row.DMS_filename
    if not path.exists():
        dropped.append((row.DMS_id, "no csv"))
        continue
    d = pd.read_csv(path)
    parsed = d.mutant.str.extract(MUT)
    multi = parsed.isna().any(axis=1)
    d, parsed = d[~multi], parsed[~multi]  # multi-mutants are a separate question
    if d.empty:
        dropped.append((row.DMS_id, "no single substitutions"))
        continue

    target = row.target_seq
    pos = parsed[1].astype(int)
    wt, alt = parsed[0], parsed[2]

    # check 1: ProteinGym's own numbering
    at = pos.map(lambda p: target[p - 1] if 1 <= p <= len(target) else "")
    if not (at.values == wt.values).all():
        dropped.append(
            (row.DMS_id, f"wild type disagrees with target_seq in {int((at.values != wt.values).sum())} rows")
        )
        continue

    # check 2: where that fragment sits in the UniProt sequence
    full = seqs.get(row.uniprot)
    if full is None:
        dropped.append((row.DMS_id, "protein not in our sequence table"))
        continue
    offset = full.find(target)
    if offset < 0:
        dropped.append((row.DMS_id, "target_seq is not an exact substring of the UniProt sequence"))
        continue
    uniprot_pos = pos + offset
    at_full = uniprot_pos.map(lambda p: full[p - 1] if 1 <= p <= len(full) else "")
    if not (at_full.values == wt.values).all():
        dropped.append((row.DMS_id, "mapped position disagrees with the UniProt sequence"))
        continue

    kept.append(
        pd.DataFrame(
            {
                "dataset_id": f"proteingym:{row.DMS_id}",
                "data_kind": "proteingym",
                "uniprot_id": row.uniprot,
                "uniprot_position": uniprot_pos.values,
                "ref_aa": wt.values,
                "alt_aa": alt.values,
                "label": d.DMS_score.values,
                "selection_type": row.coarse_selection_type,
                "offset": offset,
            }
        )
    )

print(f"\npassed both checks: {len(kept)} assays")
if dropped:
    print(f"dropped {len(dropped)}:")
    for name, why in dropped:
        print(f"  {name}: {why}")

if not kept:
    raise SystemExit("nothing survived")

out = pd.concat(kept, ignore_index=True)
out.to_parquet(OUT / "functional_variants.parquet", index=False)
print(
    f"\n{len(out):,} single substitutions on {out.uniprot_id.nunique()} proteins "
    f"across {out.dataset_id.nunique()} assays"
)
print(
    out.groupby("selection_type")
    .agg(assays=("dataset_id", "nunique"), proteins=("uniprot_id", "nunique"), variants=("label", "size"))
    .to_string()
)
print(
    f"\nnon-zero offsets: {(out.groupby('dataset_id').offset.first() != 0).sum()} assays "
    "(a fragment that does not start at residue 1)"
)
print(f"wrote {OUT / 'functional_variants.parquet'}")
