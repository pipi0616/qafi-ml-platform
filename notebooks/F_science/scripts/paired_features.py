"""Features and residue vectors for the newly paired proteins, computed the way the trained ones were.

The measurements are new; the inputs are not. Every residue of every human protein already has its
structure features and its ESM-2 log-probabilities on disk from the proteome scoring run, so a new
protein needs only its 1,280-wide residue vectors, which ESM-2 produces here for the five proteins no
earlier chapter embedded.

Because the features now come from a parquet file rather than from the SQL that built the training
table, the script first re-computes the features of a protein that *is* in the training table and
compares them value by value. Two implementations of one feature is how training-serving skew happens,
so the comparison runs every time and the script stops if anything differs.

Writes data/mavedb_paired/new_features.parquet, new_embeddings.npy and new_embeddings.parquet.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parents[3] / "src"))
sys.path.insert(0, str(Path(__file__).parents[3] / "databricks" / "src"))

from qafi_core import energy, stability  # noqa: E402

OUT = Path("data/mavedb_paired")
MODELS = Path("data/models")
REVISION = "08e4846e537177426273712802403f7ba8261b6c"
CACHE = Path("data/esm2-650m") / f"{REVISION}-stage2" / "embeddings"
FEATURE_COLUMNS = ["rsa", "plddt", "contacts_8", "contacts_12", "hse_up", "hse_down"]


def residues_of(proteins: list[str]) -> pd.DataFrame:
    """Every residue of these proteins: structure features and the 20 ESM-2 log-probabilities."""
    table = pd.read_parquet(MODELS / "proteome_residues.parquet", filters=[("uniprot_id", "in", proteins)])
    return table.sort_values(["uniprot_id", "position"]).reset_index(drop=True)


def variant_features(rows: pd.DataFrame, residues: pd.DataFrame) -> pd.DataFrame:
    """``rows`` (uniprot_id, uniprot_position, ref_aa, alt_aa) with the features the model reads."""
    index = residues[["uniprot_id", "position"]].rename(columns={"uniprot_id": "domain"})
    logprobs = np.stack(residues.logprobs.values)
    structure = residues.rename(columns={"uniprot_id": "domain"})[
        ["domain", "position", "aa", *FEATURE_COLUMNS]
    ]
    mutations = rows.rename(
        columns={
            "uniprot_id": "domain",
            "uniprot_position": "position",
            "ref_aa": "wt_aa",
            "alt_aa": "mut_aa",
        }
    )
    out = stability.add_features(mutations, structure, index, logprobs)
    return out.rename(
        columns={
            "domain": "uniprot_id",
            "position": "uniprot_position",
            "wt_aa": "ref_aa",
            "mut_aa": "alt_aa",
        }
    )


def parity_check() -> None:
    """Re-compute a trained protein's features from the proteome table and compare with the training table."""
    train = pd.read_parquet(MODELS / "train_variants.parquet")
    protein = train.uniprot_id.value_counts().idxmax()
    sample = train[train.uniprot_id == protein].reset_index(drop=True)
    again = variant_features(
        sample[["uniprot_id", "uniprot_position", "ref_aa", "alt_aa"]], residues_of([protein])
    )
    worst = {}
    for column in [*FEATURE_COLUMNS, "esm_delta", "esm_entropy"]:
        worst[column] = float(np.nanmax(np.abs(sample[column].values - again[column].values)))
    stored = sample["esm_wt_logprob"].values
    worst["esm_wt"] = float(np.nanmax(np.abs(stored - again["esm_wt"].values)))
    print(f"parity check on {protein} ({len(sample):,} variants), largest absolute difference per feature:")
    print(pd.Series(worst).to_string())
    if max(worst.values()) > 1e-6:
        raise SystemExit("the locally computed features differ from the training table")
    print("  features agree to 1e-6\n")


def embeddings_for(proteins: list[str], residues: pd.DataFrame) -> tuple[np.ndarray, pd.DataFrame]:
    """Residue vectors for these proteins, from the cache where it has them and from ESM-2 otherwise."""
    sequences = pd.read_parquet(MODELS / "proteome_sequences.parquet").set_index("uniprot_id").sequence
    cached = {p: CACHE / f"{p}.parquet" for p in proteins}
    missing = [p for p, path in cached.items() if not path.exists()]
    vectors: dict[str, np.ndarray] = {}
    for protein, path in cached.items():
        if path.exists():
            table = pd.read_parquet(path).sort_values("position")
            vectors[protein] = np.stack(table.embedding.values).astype(np.float32)
    if missing:
        from lakehouse import language_model

        print(f"embedding {len(missing)} proteins with ESM-2 650M: {', '.join(missing)}")
        model, tokenizer = language_model.load()
        from qafi_core.proteome import embed

        produced = embed([sequences[p] for p in missing], model, tokenizer)
        for protein, matrix in zip(missing, produced, strict=True):
            vectors[protein] = matrix.astype(np.float32)
            frame = pd.DataFrame(
                {
                    "uniprot_id": protein,
                    "position": np.arange(1, len(matrix) + 1),
                    "embedding": list(matrix),
                }
            )
            CACHE.mkdir(parents=True, exist_ok=True)
            frame.to_parquet(CACHE / f"{protein}.parquet", index=False)
        language_model.free_memory()

    index_rows, matrices, offset = [], [], 0
    for protein in proteins:
        matrix = vectors[protein]
        theirs = residues[residues.uniprot_id == protein]
        if len(matrix) != len(theirs):
            raise SystemExit(f"{protein}: {len(matrix)} vectors for {len(theirs)} residues")
        index_rows.append(
            pd.DataFrame(
                {
                    "uniprot_id": protein,
                    "position": theirs.position.values,
                    "row": np.arange(offset, offset + len(matrix)),
                }
            )
        )
        matrices.append(matrix)
        offset += len(matrix)
    return np.concatenate(matrices), pd.concat(index_rows, ignore_index=True)


def main() -> None:
    parity_check()
    labels = pd.read_parquet(OUT / "new_labels.parquet")
    # KRAS is the held-out protein the whole chapter is tested on; its new sets are not used at all here.
    labels = labels[labels.uniprot_id != "P01116"].reset_index(drop=True)
    proteins = sorted(labels.uniprot_id.unique())
    print(f"proteins to prepare: {len(proteins)} -- {', '.join(proteins)}")

    residues = residues_of(proteins)
    print(f"residues on disk: {len(residues):,}")

    # A measurement whose reference residue is not the residue the proteome table has is dropped: the
    # assay and the reference disagree about the sequence, and features would be read off the wrong row.
    known = residues.set_index(["uniprot_id", "position"]).aa
    keys = pd.MultiIndex.from_arrays([labels.uniprot_id, labels.uniprot_position])
    labels["reference_aa"] = known.reindex(keys).values
    mismatched = labels.reference_aa.isna() | (labels.reference_aa != labels.ref_aa)
    print(f"dropped {int(mismatched.sum()):,} rows whose reference residue disagrees with the proteome table")
    labels = labels[~mismatched].drop(columns="reference_aa").reset_index(drop=True)

    vectors, index = embeddings_for(proteins, residues)
    print(f"residue vectors: {vectors.shape}")

    features = variant_features(labels[["uniprot_id", "uniprot_position", "ref_aa", "alt_aa"]], residues)
    out = labels.join(features[[*FEATURE_COLUMNS, "esm_delta", "esm_wt", "esm_entropy"]])
    out = out.rename(columns={"esm_wt": "esm_wt_logprob"})
    missing = out[[*FEATURE_COLUMNS, "esm_delta", "esm_wt_logprob", "esm_entropy"]].isna().any(axis=1)
    print(f"rows with a missing feature: {int(missing.sum()):,} (kept; the network reads the training mean)")

    out.to_parquet(OUT / "new_features.parquet", index=False)
    np.save(OUT / "new_embeddings.npy", vectors)
    index.to_parquet(OUT / "new_embeddings.parquet", index=False)
    print(
        f"\nwrote {len(out):,} rows, {out.uniprot_id.nunique()} proteins, {out.dataset_id.nunique()} datasets"
    )
    print(
        out.groupby(["side", "kind_readout"])
        .agg(rows=("label", "size"), proteins=("uniprot_id", "nunique"))
        .to_string()
    )
    print(f"features used by the model: {energy.FEATURES}")


if __name__ == "__main__":
    main()
