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

import pandas as pd

sys.path.insert(0, "src")

from qafi_core import sites  # noqa: E402

OUT = Path("data/sites")
SWISSPROT = Path("data/knowledge/uniprot_sprot_human.dat.gz")


def leave_one_protein_out() -> None:
    """Fisher's test treats 103,744 positions as independent; they are 118 proteins' worth.

    The honest summary of an effect at this unit is not a p-value over positions but how far the effect
    moves when any one protein is removed. Writes data/sites/enrichment_robustness.parquet.
    """
    positions = pd.read_parquet(OUT / "positions.parquet")
    annotated = sites.known_sites_from_flatfile(SWISSPROT)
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
    benchmark = pd.read_parquet(OUT / "ranking_benchmark.parquet").rename(
        columns={"uniprot_position": "position"}
    )
    annotated = sites.known_sites_from_flatfile(SWISSPROT)

    # Burial stands in for "structural" and the language model's log-odds for "functional". Both are
    # already signed the way the energies are -- lower is costlier, since a buried position has a low
    # relative accessibility and a conserved one a low log-odds -- so neither is negated.
    trivial = benchmark.assign(fake_fold=benchmark.rsa, fake_func=benchmark.esm_delta)
    classes = sites.classify(
        trivial.assign(uniprot_id=trivial.uniprot_id, position=trivial.position),
        fold="fake_fold",
        func="fake_func",
    )
    ours = benchmark.drop_duplicates(["uniprot_id", "position"])[["uniprot_id", "position", "position_is"]]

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


if __name__ == "__main__":
    main()
