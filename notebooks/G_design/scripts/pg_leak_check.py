"""Leakage self-check for the 14 ProteinGym proteins now in the training set.

Three things have to be true, and only the first is cheap:

  1. none of the 14 is a test protein by accession;
  2. none is homologous to any locked test protein, by the project's own rule (local alignment,
     identity >= 30%, coverage >= 50%) -- the gate was applied during ingestion, this re-runs it
     against the full locked set rather than trusting the recorded list;
  3. none appears in the two exams: the 128 held-out assays and KRAS.
"""

from pathlib import Path

import pandas as pd

from qafi_core import validation

PG = Path("data/proteingym")

feat = pd.read_parquet(PG / "functional_features.parquet")
new = sorted(feat.uniprot_id.unique())
seqs = pd.read_parquet(PG / "entry_names.parquet").set_index("uniprot_id").sequence
print(f"checking {len(new)} proteins: {', '.join(new)}\n")

split = pd.read_csv("dbt/seeds/protein_split.csv")
test_ids = set(split.loc[split.split == "test", "uniprot_id"])
overlap = sorted(set(new) & test_ids)
print(f"1. in the locked test split by accession: {overlap or 'none'}")

ours = pd.read_parquet("data/models/proteome_sequences.parquet").set_index("uniprot_id").sequence
locked = {u: ours[u] for u in test_ids if u in ours.index}
print(f"2. re-running the homology rule against all {len(locked)} locked test proteins ...")
hits = [(a, u) for a in new for u, s in locked.items() if validation.related(seqs[a], s)]
print(f"   homologous pairs found: {hits or 'none'}")

exam1 = set(pd.read_parquet("data/models/test_variants.parquet").uniprot_id.unique())
print(f"3. in exam 1's assays: {sorted(set(new) & exam1) or 'none'}")
print(f"   is KRAS (P01116) or HRAS (P01112) among them: "
      f"{sorted(set(new) & {'P01116', 'P01112'}) or 'none'}")

clean = not overlap and not hits and not (set(new) & exam1) and not (set(new) & {"P01116", "P01112"})
print(f"\n{'CLEAN' if clean else 'LEAK'}")
raise SystemExit(0 if clean else 1)
