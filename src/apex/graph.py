"""Contact map -> graph, exactly as APEX does it.

Port of `cmap_to_graph` in `src/gat_pipeline/utils.py`.  Two details of the original are kept
because they change the result: the quantile threshold is taken over the *whole* flattened
contact matrix (diagonal included) before the diagonal is zeroed, and residues left without any
edge are dropped from the graph entirely.
"""

from __future__ import annotations

import numpy as np


def cmap_to_graph(
    features: np.ndarray,
    contact_map: np.ndarray,
    ratio: float = 0.2,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    """Threshold a contact map and return (node_features, edge_index, kept_residues, length).

    ratio -- fraction of residue pairs kept as edges; the paper's default is 0.2, i.e. the
    threshold is the 80th percentile of the contact probabilities.
    """
    cmap = np.asarray(contact_map, dtype=np.float32)
    threshold = np.quantile(cmap.ravel(), 1.0 - ratio)

    adj = (cmap > threshold).astype(np.int8)
    np.fill_diagonal(adj, 0)

    row_sums = adj.sum(axis=1)
    keep = np.where(row_sums != 0)[0]
    node_features = np.asarray(features)[keep]
    adj = adj[np.ix_(keep, keep)]

    # upper triangle only, then mirrored -> the undirected edge list PyG expects
    rows, cols = np.where(np.triu(adj, k=1) == 1)
    if rows.size == 0:
        edge_index = np.empty((2, 0), dtype=np.int64)
    else:
        edge_index = np.concatenate([np.stack([rows, cols]), np.stack([cols, rows])], axis=1).astype(np.int64)
    return node_features, edge_index, keep, cmap.shape[0]
