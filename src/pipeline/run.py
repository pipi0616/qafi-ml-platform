"""Runs the three stages end to end and joins them into the product table.

    python -m pipeline.run        # smoke test on two made-up proteins, no data needed

Everything in this module is real orchestration, not a stub: the stubs are the three stages it calls.
It exists so that filling in a stage changes one import and nothing else.
"""

from __future__ import annotations

import glob
import os
from dataclasses import dataclass

import pandas as pd

from .contracts import DESIGNS, MOLECULES, POCKETS, PROTEINS, TARGETS
from .molecules import design_molecules
from .pockets import find_pockets
from .targets import score_targets, select_targets


@dataclass(frozen=True)
class PipelineResult:
    """Every table the run produced, each one already validated against its contract."""

    proteins: pd.DataFrame
    targets: pd.DataFrame
    selected: pd.DataFrame
    pockets: pd.DataFrame
    molecules: pd.DataFrame
    designs: pd.DataFrame

    def shapes(self) -> pd.DataFrame:
        return pd.DataFrame(
            [
                {"表": name, "行": len(df), "列": df.shape[1]}
                for name, df in [
                    ("proteins（入口）", self.proteins),
                    ("targets（① 出）", self.targets),
                    ("selected（①→② 闸门）", self.selected),
                    ("pockets（② 出）", self.pockets),
                    ("molecules（③ 出）", self.molecules),
                    ("designs（产品）", self.designs),
                ]
            ]
        )


def attach_structures(proteins_df: pd.DataFrame, directory: str | os.PathLike) -> pd.DataFrame:
    """Fill ``structure_path`` by looking for an AlphaFold model per protein in ``directory``.

    Not a stub: this is how the column is meant to be filled. Proteins with no model keep a null, and
    stage 2 drops them -- visible at the entrance instead of as a crash three stages in.
    """
    out = proteins_df.copy()
    found = {}
    for uniprot_id in out["uniprot_id"]:
        hits = sorted(glob.glob(os.path.join(str(directory), f"AF-{uniprot_id}-F*-model_v*.pdb")))
        found[uniprot_id] = hits[0] if hits else None
    out["structure_path"] = out["uniprot_id"].map(found)
    return PROTEINS.validate(out)


def final_table(targets_df: pd.DataFrame, pockets_df: pd.DataFrame, molecules_df: pd.DataFrame):
    """Join the three stages into the product: one row per (target, candidate molecule).

    The join is part of the contract, not glue: a molecule row keeps the modality of its pocket and
    the score and rank of its target, so one row answers all three questions at once.
    """
    targets = TARGETS.validate(targets_df)
    pockets = POCKETS.validate(pockets_df)
    molecules = MOLECULES.validate(molecules_df)

    out = molecules.merge(
        pockets[["uniprot_id", "pocket_id", "modality"]], on=["uniprot_id", "pocket_id"], how="left"
    ).merge(targets[["uniprot_id", "target_score", "rank"]], on="uniprot_id", how="left")
    if out["modality"].isna().any() or out["rank"].isna().any():
        orphans = out.loc[out["modality"].isna() | out["rank"].isna(), "molecule_id"].tolist()
        raise ValueError(f"molecules with no pocket or no target row: {orphans}")
    out = out.sort_values(["rank", "dock_score"], kind="stable").reset_index(drop=True)
    return DESIGNS.validate(out[DESIGNS.names])


def run_pipeline(
    proteins_df: pd.DataFrame,
    *,
    top_k: int = 3,
    max_pockets: int = 2,
    n_per_pocket: int = 2,
    seed: int = 0,
) -> PipelineResult:
    """proteins -> targets -> pockets -> molecules -> designs, with every boundary validated."""
    proteins = PROTEINS.validate(proteins_df)
    targets = score_targets(proteins, seed=seed)
    selected = select_targets(targets, top_k=top_k)
    pockets = find_pockets(selected, max_pockets=max_pockets, seed=seed)
    molecules = design_molecules(pockets, n_per_pocket=n_per_pocket, seed=seed)
    designs = final_table(selected, pockets, molecules)
    return PipelineResult(proteins, targets, selected, pockets, molecules, designs)


def _demo_proteins() -> pd.DataFrame:
    """Two made-up proteins for the smoke test: no data files, no network, no models."""
    return PROTEINS.validate(
        pd.DataFrame(
            {
                "uniprot_id": ["DEMO0001", "DEMO0002"],
                "sequence": ["MKVLAAGIVGLNLGGK" * 4, "MSTAVLENPGLGRKLSDFGQETSYIEDNS" * 2],
                "structure_path": ["demo-1.pdb", "demo-2.pdb"],  # never opened by the stubs
            }
        )
    )


def main() -> None:
    result = run_pipeline(_demo_proteins(), top_k=2)
    print("STUB pipeline, fake results:")
    print(result.shapes().to_string(index=False))
    print(result.designs.to_string(index=False))


if __name__ == "__main__":
    main()
