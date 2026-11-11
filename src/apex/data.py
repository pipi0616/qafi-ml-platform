"""Dataset plumbing for APEX: FASTA in, label table out, cached features -> PyG graphs."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from apex.embed import load_cached
from apex.graph import cmap_to_graph


def read_fasta(path: str | Path) -> dict[str, str]:
    """Minimal FASTA reader.  Keys are the full header without '>'."""
    records: dict[str, str] = {}
    key = None
    chunks: list[str] = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if key is not None:
                    records[key] = "".join(chunks)
                key = line[1:]
                chunks = []
            else:
                chunks.append(line)
    if key is not None:
        records[key] = "".join(chunks)
    return records


def parse_header(header: str) -> tuple[str, str, str]:
    """'sp|P00533|EGFR_HUMAN' -> ('P00533', 'EGFR_HUMAN', 'HUMAN')."""
    parts = header.split("|")
    if len(parts) >= 3:
        acc, name = parts[1], parts[2].split()[0]
    else:
        acc, name = header.split()[0], header.split()[0]
    organism = name.rsplit("_", 1)[-1] if "_" in name else ""
    return acc, name, organism


def build_label_table(positive_fasta: str | Path, negative_fasta: str | Path) -> pd.DataFrame:
    """One row per protein: accession, entry name, organism code, sequence, label.

    Accessions listed in both FASTA files are dropped -- their label is undefined.
    """
    rows = []
    for path, label in ((positive_fasta, 1), (negative_fasta, 0)):
        for header, seq in read_fasta(path).items():
            acc, name, organism = parse_header(header)
            rows.append(
                {
                    "accession": acc,
                    "entry_name": name,
                    "organism": organism,
                    "label": label,
                    "length": len(seq),
                    "sequence": seq,
                }
            )
    table = pd.DataFrame(rows)
    clashing = table.groupby("accession")["label"].nunique()
    bad = set(clashing[clashing > 1].index)
    table = table[~table["accession"].isin(bad)].drop_duplicates("accession")
    return table.reset_index(drop=True).assign(_dropped_conflicts=len(bad))


def to_pyg(
    table: pd.DataFrame,
    feature_dir: str | Path,
    ratio: float = 0.2,
    dtype=np.float16,
):
    """Build the PyG graph list once; node features stay float16 to fit in RAM."""
    import torch
    from torch_geometric.data import Data

    graphs = []
    for row in table.itertuples():
        emb, cmap = load_cached(feature_dir, row.accession)
        x, edge_index, _, _ = cmap_to_graph(emb, cmap, ratio=ratio)
        graphs.append(
            Data(
                x=torch.from_numpy(np.ascontiguousarray(x, dtype=dtype)),
                edge_index=torch.from_numpy(edge_index.astype(np.int32)),
                y=torch.tensor([float(row.label)]),
                acc=row.accession,
            )
        )
    return graphs


def mean_pooled_matrix(table: pd.DataFrame, feature_dir: str | Path) -> np.ndarray:
    """N x 1280 matrix of mean-pooled residue embeddings -- the ESM-only feature set."""
    out = np.zeros((len(table), 1280), dtype=np.float32)
    for i, acc in enumerate(table["accession"]):
        emb, _ = load_cached(feature_dir, acc)
        out[i] = emb.astype(np.float32).mean(axis=0)
    return out
