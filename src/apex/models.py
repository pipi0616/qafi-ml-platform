"""The APEX graph classifiers.

Port of `src/gat_pipeline/models/{gat,gcn,sageconv}.py` from the APEX repository.
Shapes follow the paper's Methods: node features stay at the ESM-2 width (1,280) all the way
through, the first layer concatenates its heads, global max pooling collapses the graph to one
vector, and a two-layer MLP (1280 -> 16 -> 1) emits a single logit.
"""

from __future__ import annotations

import torch
import torch.nn as nn
import torch.nn.functional as F
from torch_geometric.nn import GATConv, GCNConv, SAGEConv
from torch_geometric.nn import global_max_pool as gmp


class _ApexBase(nn.Module):
    """Shared head: max-pool over residues, then 1280 -> 16 -> 1."""

    def __init__(self, esm_embeds: int, drop_prob: float, n_output: int) -> None:
        super().__init__()
        self.drop_prob = drop_prob
        self.fc_g1 = nn.Linear(esm_embeds, 16)
        self.fc_g2 = nn.Linear(16, n_output)
        self.relu = nn.ReLU()

    def _head(self, x: torch.Tensor, batch: torch.Tensor) -> torch.Tensor:
        x = self.relu(x)
        x = gmp(x, batch)
        x = self.relu(self.fc_g1(x))
        return self.fc_g2(x)


class GATNet(_ApexBase):
    """Two graph-attention layers (2 heads, then 1 head), as in the paper."""

    def __init__(
        self,
        esm_embeds: int = 1280,
        n_heads: int = 2,
        drop_prob: float = 0.3,
        n_output: int = 1,
    ) -> None:
        super().__init__(esm_embeds, drop_prob, n_output)
        self.gcn1 = GATConv(esm_embeds, esm_embeds, heads=n_heads, dropout=drop_prob)
        self.gcn2 = GATConv(esm_embeds * n_heads, esm_embeds, dropout=drop_prob)

    def forward(self, data) -> torch.Tensor:
        x, edge_index, batch = data.x, data.edge_index, data.batch
        x = F.dropout(x, p=self.drop_prob, training=self.training)
        x = F.elu(self.gcn1(x, edge_index))
        x = F.dropout(x, p=self.drop_prob, training=self.training)
        x = self.gcn2(x, edge_index)
        return self._head(x, batch)


class GCNNet(_ApexBase):
    """Same shape with plain graph convolutions (the paper's GCN variant)."""

    def __init__(self, esm_embeds: int = 1280, drop_prob: float = 0.3, n_output: int = 1) -> None:
        super().__init__(esm_embeds, drop_prob, n_output)
        self.gcn1 = GCNConv(esm_embeds, esm_embeds)
        self.gcn2 = GCNConv(esm_embeds, esm_embeds)

    def forward(self, data) -> torch.Tensor:
        x, edge_index, batch = data.x, data.edge_index, data.batch
        x = F.dropout(x, p=self.drop_prob, training=self.training)
        x = F.relu(self.gcn1(x, edge_index))
        x = F.dropout(x, p=self.drop_prob, training=self.training)
        x = self.gcn2(x, edge_index)
        return self._head(x, batch)


class SAGENet(_ApexBase):
    """GraphSAGE variant."""

    def __init__(self, esm_embeds: int = 1280, drop_prob: float = 0.3, n_output: int = 1) -> None:
        super().__init__(esm_embeds, drop_prob, n_output)
        self.gcn1 = SAGEConv(esm_embeds, esm_embeds)
        self.gcn2 = SAGEConv(esm_embeds, esm_embeds)

    def forward(self, data) -> torch.Tensor:
        x, edge_index, batch = data.x, data.edge_index, data.batch
        x = F.dropout(x, p=self.drop_prob, training=self.training)
        x = F.relu(self.gcn1(x, edge_index))
        x = F.dropout(x, p=self.drop_prob, training=self.training)
        x = self.gcn2(x, edge_index)
        return self._head(x, batch)


class MeanPoolMLP(nn.Module):
    """ESM-only control: mean-pool the residue embeddings, then the *same* MLP head.

    This isolates the graph: identical classifier capacity, no edges, no attention.
    """

    def __init__(self, esm_embeds: int = 1280, drop_prob: float = 0.3, n_output: int = 1) -> None:
        super().__init__()
        self.drop_prob = drop_prob
        self.fc_g1 = nn.Linear(esm_embeds, 16)
        self.fc_g2 = nn.Linear(16, n_output)
        self.relu = nn.ReLU()

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        x = F.dropout(x, p=self.drop_prob, training=self.training)
        x = self.relu(self.fc_g1(x))
        return self.fc_g2(x)


MODELS = {"gat": GATNet, "gcn": GCNNet, "sage": SAGENet}


def count_parameters(model: nn.Module) -> int:
    """Trainable parameters, to compare against the paper's '~6.6 M'."""
    return sum(p.numel() for p in model.parameters() if p.requires_grad)
