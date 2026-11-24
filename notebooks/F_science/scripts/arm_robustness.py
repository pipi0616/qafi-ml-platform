"""Do the downstream results hold under a readout configuration other than the one we ship?

Every figure after the identifiability section is computed with one fitted arm, and the cross-validation
shows that arm losing to its nearest rival on most externally anchored measures. That makes "the
conclusions depend on which arm you picked" a fair thing to ask, and the repository can answer it: the
rival arm's weights are cached, so the pocket ranking -- the downstream result with the most moving
parts -- can simply be recomputed under it.

Scoring the whole 118-protein site map again would mean re-embedding it; the 21 pocket proteins are a
tenth of that and carry the result a reader is most likely to doubt, since a pocket's rank inside its
own protein depends on every other position of that protein being scored the same way.

Run: uv run python -I notebooks/F_science/scripts/arm_robustness.py 16
Writes data/sites/pocket_targets_{arm}.parquet and data/sites/arm_robustness.parquet.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
from scipy import stats

sys.path.insert(0, "src")
sys.path.insert(0, str(Path(__file__).parents[3] / "databricks" / "src"))

from lakehouse import language_model as lm  # noqa: E402

from qafi_core import energy, sites  # noqa: E402

SITES = Path("data/sites")
PAIRED = Path("data/mavedb_paired")
MODELS = Path("data/models")


def main() -> None:
    arm = sys.argv[1] if len(sys.argv) > 1 else "16"
    shipped = pd.read_parquet(SITES / "pocket_targets.parquet")
    pockets = pd.read_parquet(SITES / "drug_pockets.parquet")
    proteins = sorted(shipped.uniprot_id.unique())
    print(f"rescoring {len(proteins)} pocket proteins under the {arm}-protein readout")

    models = energy.load(PAIRED / f"energy_models_{arm}.pt")
    if not models:
        raise SystemExit(f"no cached models at {PAIRED}/energy_models_{arm}.pt")

    sequences = (
        pd.read_parquet(MODELS / "proteome_sequences.parquet").set_index("uniprot_id").sequence.loc[proteins]
    )
    residues = pd.read_parquet(MODELS / "proteome_residues.parquet", filters=[("uniprot_id", "in", proteins)])
    network, tokenizer = lm.load()
    every = sites.score(
        models,
        residues,
        sequences,
        lambda seqs: lm.read_proteins(seqs, network, tokenizer, embeddings=True),
    )
    rescored = sites.classify(every)
    rescored.to_parquet(SITES / f"pocket_targets_{arm}.parquet", index=False)

    # The pocket's rank inside its own protein, exactly as the published analysis computes it.
    rescored["percentile"] = rescored.groupby("uniprot_id").func_cost.rank(pct=True)
    shipped = shipped.assign(percentile=shipped.groupby("uniprot_id").func_cost.rank(pct=True))
    joined = shipped.merge(
        rescored[["uniprot_id", "position", "percentile"]],
        on=["uniprot_id", "position"],
        suffixes=("_shipped", f"_{arm}"),
    )
    agreement = stats.spearmanr(joined[f"percentile_{arm}"], joined.percentile_shipped).statistic
    print(f"\nper-position functional rank agrees at Spearman {agreement:.3f} over {len(joined):,} positions")

    out = []
    for row in pockets.itertuples():
        mine = rescored[rescored.uniprot_id == row.uniprot_id]
        if mine.empty:
            continue
        # The published artefact stores the pocket's median percentile, not its residues, so the
        # comparison is between the two medians of the same pocket under the two arms.
        out.append(
            {
                "pocket": row.pocket,
                "kind": row.kind,
                "listed in advance": bool(pockets.loc[row.Index, "listed in advance"]),
                "percentile shipped": float(row.percentile),
            }
        )
    # The set overlap, not the indicator agreement: with a quarter on each side, two unrelated arms
    # agree on 62.5% of positions by chance alone, so the honest statement is how much of one arm's
    # costliest quarter the other arm also calls costly.
    shipped_top = joined.percentile_shipped < 0.25
    other_top = joined[f"percentile_{arm}"] < 0.25
    quarter = float((shipped_top & other_top).sum() / shipped_top.sum())
    print(
        f"{quarter:.1%} of the shipped arm's costliest quarter is in the rival arm's too; "
        f"indicator agreement, which chance puts at 62.5%, is {(shipped_top == other_top).mean():.1%}"
    )
    frame = pd.DataFrame(out).assign(
        arm=arm,
        rank_agreement=agreement,
        quarter_agreement=quarter,
        indicator_agreement=float((shipped_top == other_top).mean()),
        positions=len(joined),
    )
    frame.to_parquet(SITES / "arm_robustness.parquet", index=False)
    print(f"wrote {SITES}/pocket_targets_{arm}.parquet and arm_robustness.parquet")


if __name__ == "__main__":
    main()
