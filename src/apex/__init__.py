"""Reimplementation of the APEX architecture (Mesa-Marquez et al., bioRxiv 10.64898/2026.02.27.708593).

APEX turns a protein sequence into a graph -- ESM-2 per-residue embeddings as nodes, ESM-2
predicted residue contacts as edges -- and classifies the graph with a small GNN.  The paper
trains two heads on the same backbone: APEX-Drug (is this protein druggable?) and APEX-Tar
(is this pathogen protein essential?).  Only the backbone lives here, so chapter 18
(druggability) and chapter 19 (essentiality) can share it.

Reference implementation: https://github.com/Brunxi/APEX (`src/gat_pipeline/`).
The modules below are faithful ports of its maths, rewritten to run on Apple MPS/CPU and to
cache features on disk instead of SLURM scratch.
"""

from apex.graph import cmap_to_graph
from apex.models import GATNet, GCNNet, SAGENet, count_parameters

__all__ = ["cmap_to_graph", "GATNet", "GCNNet", "SAGENet", "count_parameters"]
