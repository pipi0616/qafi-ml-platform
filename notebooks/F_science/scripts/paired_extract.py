"""The measurements of every protein MaveDB scores both ways, on UniProt numbering.

`paired_census.py` found 23 human proteins with at least one abundance assay and at least one activity
assay. This reads those proteins' score sets out of the dump and puts their variants on UniProt
numbering with the same code the lakehouse uses, so the rows are comparable with the ones the model was
trained on.

Two things decide whether a set is usable here, and neither is the anchor requirement the label pipeline
imposes:

* **numbering** -- the reference residue the assay reports has to be the residue UniProt has at that
  position, for at least 95% of the variants. Below that the set is numbered against something else and
  is dropped.
* **direction** -- higher score has to mean "more like the wild type". Nonsense variants settle it when
  the set has them: they must sit below the synonymous ones. Without nonsense variants the set is
  oriented against *another measured assay of the same protein* (Spearman over shared variants), never
  against a model score, and the rule used is recorded per set.

Writes data/mavedb_paired/variants.parquet and set_stats.parquet.
"""

from __future__ import annotations

import io
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parents[3] / "databricks" / "src"))
sys.path.insert(0, str(Path(__file__).parents[3] / "src"))

from lakehouse.mavedb import urn_from_file  # noqa: E402
from lakehouse.mavedb_variants import process_score_set, target_protein  # noqa: E402

DUMP = Path("data/mavedb_dump/mavedb-dump.tar.gz")
OUT = Path("data/mavedb_paired")
MODELS = Path("data/models")
MIN_MISSENSE = 50
MIN_NUMBERING = 0.95


def scores_from_dump(dump: Path, wanted: set[str]) -> dict[str, pd.DataFrame]:
    """The scores CSV of each wanted score set, read in one pass over the archive.

    The dump was packed on a Mac, so every file has a "._" metadata twin; those are skipped the way
    ``lakehouse.mavedb`` skips them.
    """
    found: dict[str, pd.DataFrame] = {}
    with tarfile.open(dump, "r|gz") as tar:
        for member in tar:
            name = Path(member.name).name
            if not member.isfile() or name.startswith("._") or not name.endswith(".scores.csv"):
                continue
            urn = urn_from_file(member.name)
            if urn not in wanted:
                continue
            handle = tar.extractfile(member)
            if handle is None:
                continue
            table = pd.read_csv(io.BytesIO(handle.read()), dtype=str)
            # The CSV calls the main score "scores.score"; bronze renames it, and so do we.
            found[urn] = table.rename(columns={"scores.score": "score"})
            if len(found) == len(wanted):
                break
    return found


def orientation(variants: pd.DataFrame) -> tuple[float, str]:
    """+1 or -1, and how it was decided: nonsense variants below synonymous means the set is upright."""
    missense = variants[variants.kind == "missense"]
    nonsense = variants[variants.kind == "nonsense"]
    synonymous = variants[variants.kind == "synonymous"]
    if len(nonsense) >= 3 and len(synonymous) >= 1:
        return (1.0 if nonsense.score.median() < synonymous.score.median() else -1.0), "nonsense anchor"
    if len(nonsense) >= 3 and len(missense) >= MIN_MISSENSE:
        # No synonymous variants: nonsense should still sit at the damaged end, i.e. below the bulk.
        return (1.0 if nonsense.score.median() < missense.score.median() else -1.0), "nonsense vs missense"
    return np.nan, "needs a sibling assay"


def main() -> None:
    candidates = pd.read_parquet(OUT / "candidates.parquet")
    sequences = pd.read_parquet(MODELS / "proteome_sequences.parquet").set_index("uniprot_id").sequence
    print(f"candidate sets {len(candidates)} on {candidates.uniprot_id.nunique()} proteins")

    scores = scores_from_dump(DUMP, set(candidates.urn))
    print(f"read scores for {len(scores)} of them")

    processed, stats = [], []
    for row in candidates.itertuples():
        table = scores.get(row.urn)
        if table is None or "hgvs_pro" not in table.columns:
            stats.append({"urn": row.urn, "status": "no protein-level variants"})
            continue
        uniprot = sequences.get(row.uniprot_id)
        if not isinstance(uniprot, str):
            stats.append({"urn": row.urn, "status": "protein not in the reference proteome"})
            continue
        # A DNA target has to be translated before its positions mean anything in protein space, and
        # MaveDB's offset is what places a set numbered against the full-length protein.
        target = target_protein(row.sequence, row.sequence_type)
        offset = int(row.offset) if pd.notna(row.offset) else None
        variants = process_score_set(table, target, uniprot, offset, row.sequence_type)
        if variants.empty:
            stats.append({"urn": row.urn, "status": "nothing parsed"})
            continue
        variants = variants.assign(
            urn=row.urn, uniprot_id=row.uniprot_id, kind_readout=row.kind, data_kind=row.data_kind
        )
        located = variants[variants.uniprot_position.notna()]
        agreement = float(located.ref_matches_uniprot.fillna(False).mean()) if len(located) else 0.0
        sign, rule = orientation(variants)
        counts = variants.kind.value_counts()
        stats.append(
            {
                "urn": row.urn,
                "uniprot_id": row.uniprot_id,
                "title": row.title,
                "kind_readout": row.kind,
                "data_kind": row.data_kind,
                "missense": int(counts.get("missense", 0)),
                "synonymous": int(counts.get("synonymous", 0)),
                "nonsense": int(counts.get("nonsense", 0)),
                "numbering_agreement": agreement,
                "sign": sign,
                "sign_rule": rule,
                "status": (
                    "too few missense"
                    if counts.get("missense", 0) < MIN_MISSENSE
                    else "numbering disagrees with UniProt"
                    if agreement < MIN_NUMBERING
                    else "usable"
                ),
            }
        )
        processed.append(variants)

    all_variants = pd.concat(processed, ignore_index=True)
    set_stats = pd.DataFrame(stats)
    print("\nstatus of the candidate sets:")
    print(set_stats.status.value_counts().to_string())

    usable = set_stats[set_stats.status == "usable"]
    print(f"\nusable sets {len(usable)} on {usable.uniprot_id.nunique()} proteins")
    print(
        usable.groupby("kind_readout")
        .agg(sets=("urn", "size"), proteins=("uniprot_id", "nunique"))
        .to_string()
    )

    both = usable.groupby("uniprot_id").kind_readout.apply(set)
    paired = sorted(both[both.apply(lambda s: {"abundance", "activity"} <= s)].index)
    print(f"\nproteins still paired after the numbering and size filters: {len(paired)}")
    print(paired)

    unsigned = usable[usable.sign.isna()]
    print(
        f"\nsets needing a sibling assay for direction: {len(unsigned)} "
        f"on {unsigned.uniprot_id.nunique()} proteins"
    )

    OUT.mkdir(parents=True, exist_ok=True)
    all_variants.to_parquet(OUT / "variants.parquet", index=False)
    set_stats.to_parquet(OUT / "set_stats.parquet", index=False)
    print(f"\nwrote {len(all_variants):,} variant rows and {len(set_stats)} set rows to {OUT}")


if __name__ == "__main__":
    main()
