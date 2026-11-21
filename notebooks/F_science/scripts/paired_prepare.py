"""The new paired measurements, curated by what the assay measured and oriented so that high means intact.

Two decisions are made here, both before any model is fitted, so that neither can be made to favour a
result.

**What counts as a measurement of this protein's function.** A score set is excluded when its readout is
not a loss-of-function phenotype of the protein itself. The exclusions and their reasons are listed in
``EXCLUDED`` -- a predictor's output deposited beside real assays, score sets that combine an abundance
and an activity readout into one column, an antibody-epitope assay used in its own paper as a surface
display control, a gain-of-function toxicity assay, and a no-selection control arm. One experiment
deposited as nine time points of the same continuous selection is taken once, at its last time point.

**Which direction is intact.** Nonsense and synonymous variants settle it when a set has them. When it
has neither, the set is oriented against an *anchored assay of the same protein*, over the variants the
two share. A set with neither its own anchors nor an anchored sibling is dropped, which costs the
insulin receptor's five assays -- the richest paired protein on offer -- and is the price of never
guessing a direction.

The obvious shortcut is measured and rejected here rather than used. A loss-of-function assay should
have a bulk of tolerated variants and a tail of damaged ones, so the skew of the missense distribution
should give the direction for free. Checked against every anchored set it is wrong about one set in
eight, and wrong exactly where it matters: on assays where most variants are damaging, the bulk sits at
the damaged end and the tail points the other way. No model score is ever used to orient a set.

Writes data/mavedb_paired/new_labels.parquet and orientation.parquet.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parents[3] / "src"))

OUT = Path("data/mavedb_paired")
MODELS = Path("data/models")
MIN_MISSENSE = 50
WINSOR = 0.002  # each set's scores are clipped to this quantile at both ends, against single-variant outliers

# Two score sets whose readout the title rule gets wrong. The rule looks for abundance words, and
# "trafficking" is not one of them, but an assay that stains the cell surface or measures proximity to
# the membrane is asking whether the protein folded and arrived -- a folding readout, not a functional
# one. Rhodopsin's own third assay, already in the training table, is titled "surface expression" and is
# read as abundance, so leaving these two as activity would have had one protein's identical readout
# entering the model under both names.
RECLASSIFIED = {
    "urn:mavedb:00001275-a-1": "abundance",  # flow cytometry cell-surface immunostaining
    "urn:mavedb:00001275-a-2": "abundance",  # membrane proximity
}

# The PSD95 PDZ3 set carries no usable description ("This contains the single mutations found in the
# dataset") and no publication, so which arm of the ddPCA experiment it holds was settled against the
# authors' own deposited files, which chapter 14b already has on disk: over the variants they share it
# correlates 0.54 with the binding arm and 0.28 with the abundance arm. It is the binding arm.

EXCLUDED = {
    "urn:mavedb:00001200-0-1": "a predictor trained on the assays, not a measurement",
    "urn:mavedb:00000055-0-1": "combines the stability and the cytotoxicity readout into one column",
    "urn:mavedb:00001267-0-1": "combines two domains and two readouts into one column",
    "urn:mavedb:00001266-0-1": "combines the growth and the abundance readout into one column",
    "urn:mavedb:00000060-a-1": "TDP-43 toxicity is a gain-of-function phenotype, not loss of function",
    "urn:mavedb:00000060-a-2": "TDP-43 toxicity is a gain-of-function phenotype, not loss of function",
    "urn:mavedb:00001266-c-1": "the control arm of the growth assay, grown without selection",
    "urn:mavedb:00001239-a-2": "antibody-epitope binding, used in its paper as a surface-display readout",
    "urn:mavedb:00001239-a-3": "antibody-epitope binding, used in its paper as a surface-display readout",
    "urn:mavedb:00001244-a-1": "imaging of GFP-tagged PTEN: an abundance readout under an activity title",
    "urn:mavedb:00001244-b-1": "imaging of GFP-tagged PTEN: an abundance readout under an activity title",
}
# Zinkus-Boltz 2019 deposited one continuous selection as nine time points of the same library; the last
# one carries the strongest selection, and taking all nine would weight that one experiment ninefold.
RAF_SERIES = [f"urn:mavedb:00000061-{letter}-1" for letter in "abcdefgh"]
EXCLUDED.update(
    {urn: "an earlier time point of the same continuous selection (72 h is kept)" for urn in RAF_SERIES}
)


def skew_direction(scores: pd.Series) -> float:
    """+1 when the distribution's tail points down, which is where damage sits in a functional assay.

    Pearson's moment skewness of the missense scores. A functional assay is a bulk of tolerated variants
    with a tail of broken ones, so a negative skew means high scores are the intact end.
    """
    centred = scores - scores.mean()
    spread = scores.std()
    if not np.isfinite(spread) or spread == 0:
        return np.nan
    return -1.0 if (centred**3).mean() / spread**3 > 0 else 1.0


MIN_SHARED = 50  # variants two assays must share before their correlation can orient one of them
MIN_RHO = 0.2


def sibling_orientation(usable: pd.DataFrame, missense: pd.DataFrame) -> None:
    """Fill in ``final_sign`` for unanchored sets from an anchored assay of the same protein, in place.

    Two assays of one protein need not agree closely -- an abundance assay and a binding assay are not
    the same measurement -- but over hundreds of shared variants the sign of their correlation is not in
    doubt: destabilising substitutions lower both. A weak or short overlap leaves the set unoriented, and
    unoriented sets are dropped.
    """
    scores = {
        urn: table.set_index(["uniprot_position", "alt_aa"]).score for urn, table in missense.groupby("urn")
    }
    for row in usable[usable.final_sign.isna()].itertuples():
        siblings = usable[
            (usable.uniprot_id == row.uniprot_id) & usable.sign.notna() & (usable.urn != row.urn)
        ]
        votes = []
        for sibling in siblings.itertuples():
            mine, theirs = scores.get(row.urn), scores.get(sibling.urn)
            if mine is None or theirs is None:
                continue
            shared = mine.index.intersection(theirs.index)
            if len(shared) < MIN_SHARED:
                continue
            rho = mine.loc[shared].corr(theirs.loc[shared], method="spearman")
            if pd.notna(rho) and abs(rho) >= MIN_RHO:
                votes.append((np.sign(rho) * sibling.sign, len(shared), rho, sibling.urn))
        if not votes:
            continue
        signs = {vote[0] for vote in votes}
        best = max(votes, key=lambda v: v[1])
        usable.loc[usable.urn == row.urn, "final_sign"] = best[0] if len(signs) == 1 else np.nan
        usable.loc[usable.urn == row.urn, "orientation_rule"] = (
            f"sibling {best[3]} (rho {best[2]:+.2f} on {best[1]} shared)"
            if len(signs) == 1
            else "siblings disagree"
        )


def main() -> None:
    stats = pd.read_parquet(OUT / "set_stats.parquet")
    variants = pd.read_parquet(OUT / "variants.parquet")
    usable = stats[stats.status == "usable"].copy()
    corrected = usable.urn.map(RECLASSIFIED)
    print(f"readout corrected on {int(corrected.notna().sum())} sets (trafficking assays read folding)")
    usable["kind_readout"] = corrected.fillna(usable.kind_readout)

    # The skew rule, measured against the sets whose anchors already decide the direction.
    missense = variants[(variants.kind == "missense") & variants.score.notna()]
    skew = missense.groupby("urn").score.apply(skew_direction)
    usable["skew_sign"] = usable.urn.map(skew)
    anchored = usable[usable.sign.notna() & usable.skew_sign.notna()]
    agree = (anchored.sign == anchored.skew_sign).mean()
    print(
        f"the skew rule agrees with the anchors on {int((anchored.sign == anchored.skew_sign).sum())} "
        f"of {len(anchored)} anchored sets ({agree:.1%})"
    )
    print("  disagreements:")
    print(
        anchored[anchored.sign != anchored.skew_sign][
            ["urn", "uniprot_id", "title", "sign", "skew_sign"]
        ].to_string()
    )

    usable["final_sign"] = usable.sign
    usable["orientation_rule"] = usable.sign_rule
    sibling_orientation(usable, missense)

    # Curation, and what is already in the model's tables.
    already = set(
        pd.read_parquet(MODELS / "train_variants.parquet", columns=["dataset_id"]).dataset_id.unique()
    ) | set(pd.read_parquet(MODELS / "test_variants.parquet", columns=["dataset_id"]).dataset_id.unique())
    split = pd.read_csv("dbt/seeds/protein_split.csv").set_index("uniprot_id").split.to_dict()

    usable["excluded_because"] = usable.urn.map(EXCLUDED)
    kept = usable[usable.excluded_because.isna() & usable.final_sign.notna()].copy()
    print(f"\ncurated out: {usable.excluded_because.notna().sum()} sets; kept {len(kept)}")

    kept["already_used"] = kept.urn.isin(already)
    kept["side"] = kept.uniprot_id.map(split).fillna("unassigned")

    # A protein counts as paired only if both readouts survive curation.
    readouts = kept.groupby("uniprot_id").kind_readout.apply(set)
    paired = sorted(readouts[readouts.apply(lambda s: {"abundance", "activity"} <= s)].index)
    print(f"\nproteins paired after curation: {len(paired)}")
    table = (
        kept[kept.uniprot_id.isin(paired)]
        .groupby(["uniprot_id", "side", "kind_readout"])
        .agg(sets=("urn", "size"), new_sets=("already_used", lambda s: int((~s).sum())))
        .unstack("kind_readout")
    )
    print(table.to_string())

    # The rows to add: sets not already in the model's tables, on proteins that are paired after curation.
    additions = kept[kept.uniprot_id.isin(paired) & ~kept.already_used]
    rows = variants.drop(columns=["kind_readout"]).merge(
        additions[["urn", "final_sign", "kind_readout", "side"]], on="urn", how="inner"
    )
    rows = rows[
        (rows.kind == "missense")
        & rows.uniprot_position.notna()
        & rows.ref_matches_uniprot.fillna(False)
        & rows.score.notna()
    ].copy()
    low = rows.groupby("urn").score.transform(lambda s: s.quantile(WINSOR))
    high = rows.groupby("urn").score.transform(lambda s: s.quantile(1 - WINSOR))
    rows["label"] = rows.final_sign * rows.score.clip(low, high)
    out = rows.rename(columns={"urn": "dataset_id"})[
        [
            "dataset_id",
            "data_kind",
            "uniprot_id",
            "uniprot_position",
            "ref_aa",
            "alt_aa",
            "label",
            "side",
            "kind_readout",
        ]
    ]
    out["uniprot_position"] = out.uniprot_position.astype(int)

    print(
        f"\nnew measurement rows: {len(out):,} on {out.uniprot_id.nunique()} proteins, "
        f"{out.dataset_id.nunique()} sets"
    )
    print(
        out.groupby(["side", "kind_readout"])
        .agg(rows=("label", "size"), proteins=("uniprot_id", "nunique"))
        .to_string()
    )
    print("\nper protein:")
    print(
        out.groupby(["uniprot_id", "side"])
        .agg(rows=("label", "size"), sets=("dataset_id", "nunique"))
        .to_string()
    )

    out.to_parquet(OUT / "new_labels.parquet", index=False)
    usable.to_parquet(OUT / "orientation.parquet", index=False)
    print(f"\nwrote {OUT}/new_labels.parquet and orientation.parquet")


if __name__ == "__main__":
    main()
