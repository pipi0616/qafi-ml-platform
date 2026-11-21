"""Could two obvious features have produced the same position classes?

The site-map result says positions the model calls functionally costly are enriched for annotated
active and binding sites, while structurally costly ones are depleted. The control a reader will want
is whether that needs the decomposition at all: burial says what is structural and a language model's
log-odds says what is conserved, so classes built the same way from those two are the baseline the
result has to beat. A reviewer ran it and it supports us, which is a reason to put it in the paper
rather than leave it to the next reviewer to rerun.

Writes data/sites/trivial_classes.parquet.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, "src")

from qafi_core import energy, sites  # noqa: E402

OUT = Path("data/sites")
SWISSPROT = Path("data/knowledge/uniprot_sprot_human.dat.gz")


def non_metal_sites() -> pd.DataFrame:
    """The annotations the site map is judged against: metal-binding positions are not among them.

    A residue holding a structural zinc is annotated as a binding site and is not evidence about
    function, which is why the BioLiP panel excludes metals; everything that reads these annotations
    has to use the same rule or the panels cannot be compared.
    """
    every = sites.known_sites_from_flatfile(SWISSPROT)
    return every[~every.metal]


def leave_one_protein_out() -> None:
    """Fisher's test treats 103,744 positions as independent; they are 118 proteins' worth.

    The honest summary of an effect at this unit is not a p-value over positions but how far the effect
    moves when any one protein is removed. Writes data/sites/enrichment_robustness.parquet.
    """
    positions = pd.read_parquet(OUT / "positions.parquet")
    annotated = non_metal_sites()
    rows = []
    for dropped in [None, *sorted(positions.uniprot_id.unique())]:
        kept = positions if dropped is None else positions[positions.uniprot_id != dropped]
        table = sites.enrichment(kept, annotated).set_index("position_is")
        rows.append(
            {
                "dropped": dropped or "none",
                "functional": float(table.loc["functional", "odds ratio"]),
                "structural": float(table.loc["structural", "odds ratio"]),
            }
        )
    frame = pd.DataFrame(rows)
    full = frame[frame.dropped == "none"].iloc[0]
    rest = frame[frame.dropped != "none"]
    print(
        f"\nleave-one-protein-out over {len(rest)} proteins: functional enrichment "
        f"{full.functional:.2f} overall, {rest.functional.min():.2f} to {rest.functional.max():.2f} "
        f"with any one protein removed; structural {full.structural:.2f}, "
        f"{rest.structural.min():.2f} to {rest.structural.max():.2f}"
    )
    frame.to_parquet(OUT / "enrichment_robustness.parquet", index=False)
    print(f"wrote {OUT}/enrichment_robustness.parquet")


def main() -> None:
    ours = pd.read_parquet(OUT / "positions.parquet")
    annotated = non_metal_sites()

    # The control has to run on the same positions as the result it controls -- all of them, not only
    # the ones that happen to carry a DMS measurement. Both features exist for every residue of every
    # mapped protein, so restricting it has no justification, and a first version of this control that
    # did restrict it reached the opposite conclusion about the structural class.
    residues = pd.read_parquet(
        "data/models/proteome_residues.parquet",
        columns=["uniprot_id", "position", "aa", "logprobs", "rsa"],
    ).merge(ours[["uniprot_id", "position"]], on=["uniprot_id", "position"])
    order = {a: i for i, a in enumerate(energy.AMINO_ACIDS)}
    logprobs = np.stack(residues.logprobs.to_numpy())
    wild_type = logprobs[np.arange(len(residues)), [order[a] for a in residues.aa]]
    # The position's mean log-odds over its nineteen substitutions: the single conservation score a
    # reader would reach for, signed as the energies are, so that lower means costlier.
    mean_odds = (logprobs.sum(axis=1) - wild_type) / (logprobs.shape[1] - 1) - wild_type

    # Burial stands in for "structural" and that score for "functional"; neither is negated, since a
    # buried position already has a low relative accessibility and a conserved one low log-odds.
    trivial = residues.assign(fake_fold=residues.rsa, fake_func=mean_odds)
    classes = sites.classify(trivial, fold="fake_fold", func="fake_func")
    print(f"control built on {len(classes):,} positions of {classes.uniprot_id.nunique()} proteins")

    rows = []
    for label, frame in [("ours", ours), ("burial and language model", classes)]:
        enrichment = sites.enrichment(frame, annotated)
        rows.append(enrichment.assign(classes=label))
        print(f"\n=== {label} ===")
        print(enrichment.round(3).to_string())

    result = pd.concat(rows).reset_index()
    result.to_parquet(OUT / "trivial_classes.parquet", index=False)
    print(f"\nwrote {OUT}/trivial_classes.parquet")
    leave_one_protein_out()


if __name__ == "__main__":
    main()
