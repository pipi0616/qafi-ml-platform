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
from scipy.stats import fisher_exact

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
    # Only the proteins that carry an annotation can move the enrichment; dropping any of the others
    # changes it by construction, so a jackknife over all 118 would report a reassuringly narrow range
    # that means nothing. The jackknife is over the proteins the evidence actually sits on.
    carries = sorted(set(annotated.uniprot_id) & set(positions.uniprot_id))
    rows = []
    for dropped in [None, *carries]:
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
        f"\nleave-one-protein-out over the {len(rest)} annotation-carrying proteins: functional enrichment "
        f"{full.functional:.2f} overall, {rest.functional.min():.2f} to {rest.functional.max():.2f} "
        f"with any one protein removed; structural {full.structural:.2f}, "
        f"{rest.structural.min():.2f} to {rest.structural.max():.2f}"
    )
    frame.to_parquet(OUT / "enrichment_robustness.parquet", index=False)
    print(f"wrote {OUT}/enrichment_robustness.parquet")


def permutation_test(draws: int = 2000) -> None:
    """The enrichment at a unit the paper does not disown, for ours and for the baseline.

    Fisher's exact test treats 103,744 positions as independent and the paper says so two paragraphs
    before resting a comparison on its p-values. A within-protein permutation keeps each protein's
    class sizes and shuffles which positions carry them, so the null respects both the clustering and
    the fact that proteins differ in how much they are annotated.

    Writes data/sites/enrichment_permutation.parquet.
    """
    rng = np.random.default_rng(0)
    annotated = non_metal_sites()
    marked = set(zip(annotated.uniprot_id, annotated.position, strict=True))
    ours = pd.read_parquet(OUT / "positions.parquet")
    trivial = pd.read_parquet(OUT / "trivial_classes_positions.parquet")

    rows = []
    for label, frame in [("ours", ours), ("burial and language model", trivial)]:
        frame = frame.assign(
            annotated=[(u, p) in marked for u, p in zip(frame.uniprot_id, frame.position, strict=True)]
        )
        groups = [part for _, part in frame.groupby("uniprot_id", sort=False)]
        for name in ("functional", "structural"):
            observed = frame.loc[frame.position_is == name, "annotated"].mean()
            null = np.empty(draws)
            for draw in range(draws):
                shares = [
                    part.annotated.to_numpy()[rng.permutation(len(part))][
                        (part.position_is == name).to_numpy()
                    ]
                    for part in groups
                ]
                kept = np.concatenate([s for s in shares if len(s)])
                null[draw] = kept.mean()
            side = (null >= observed).mean() if name == "functional" else (null <= observed).mean()
            rows.append(
                {
                    "classes": label,
                    "class": name,
                    "annotated share": float(observed),
                    "null share": float(null.mean()),
                    "p": float((side * draws + 1) / (draws + 1)),
                }
            )
            print(
                f"  {label:26s} {name:11s} observed {observed:.5f} "
                f"null {null.mean():.5f} p {rows[-1]['p']:.4f}"
            )

    pd.DataFrame(rows).to_parquet(OUT / "enrichment_permutation.parquet", index=False)
    print(f"wrote {OUT}/enrichment_permutation.parquet")


def quantile_sweep() -> None:
    """The enrichment against the quantile that defines the classes, which is a default nobody set.

    `position_classes` calls the worst quarter of each energy costly. A quarter is a choice, and the
    headline enrichment is a strong function of it: tightening it concentrates the class on the most
    costly positions and raises the odds ratio. The direction survives a wide range and the number does
    not, so the number should not be quoted without the range.

    Writes data/sites/quantile_sweep.parquet.
    """
    positions = pd.read_parquet(OUT / "positions.parquet")
    annotated = non_metal_sites()
    rows = []
    for quantile in (0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50):
        classed = positions.assign(
            position_is=positions.groupby("uniprot_id", group_keys=False)[["fold_cost", "func_cost"]].apply(
                lambda part, q=quantile: pd.Series(
                    sites.position_classes(part.fold_cost, part.func_cost, q), index=part.index
                )
            )
        )
        table = sites.enrichment(classed, annotated).set_index("position_is")
        rows.append(
            {
                "quantile": quantile,
                "functional": float(table.loc["functional", "odds ratio"]),
                "structural": float(table.loc["structural", "odds ratio"]),
                "annotated in the functional class": int(table.loc["functional", "annotated"]),
                "annotated in the structural class": int(table.loc["structural", "annotated"]),
            }
        )
        latest = rows[-1]
        print(
            f"  q={quantile:.2f}: functional {latest['functional']:6.2f}x, "
            f"structural {latest['structural']:.2f}x"
        )

    pd.DataFrame(rows).to_parquet(OUT / "quantile_sweep.parquet", index=False)
    print(f"wrote {OUT}/quantile_sweep.parquet")


def main() -> None:
    ours = pd.read_parquet(OUT / "positions.parquet")
    annotated = non_metal_sites()
    marked = set(zip(annotated.uniprot_id, annotated.position, strict=True))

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
    classes.to_parquet(OUT / "trivial_classes_positions.parquet", index=False)
    print(f"control built on {len(classes):,} positions of {classes.uniprot_id.nunique()} proteins")

    rows = []
    for label, frame in [("ours", ours), ("burial and language model", classes)]:
        enrichment = sites.enrichment(frame, annotated)
        rows.append(enrichment.assign(classes=label))
        print(f"\n=== {label} ===")
        print(enrichment.round(3).to_string())

    # The four classes are not four independent findings: "structural" is defined as folding-costly
    # AND NOT functionally-costly, so part of its depletion is the subtraction rather than the folding
    # axis. The axis-level table asks the question without that interaction -- the whole folding-costly
    # quartile, and the whole functionally-costly one -- and it is the comparison that decides which
    # half of the decomposition the two ordinary features can already do.
    axes = []
    for label, frame in [("ours", ours), ("burial and language model", classes)]:
        hit = pd.Series(
            [(u, q) in marked for u, q in zip(frame.uniprot_id, frame.position, strict=True)],
            index=frame.index,
        )
        for axis, members in [
            ("folding-costly quartile", frame.position_is.isin({"structural", "mixed"})),
            ("functionally costly quartile", frame.position_is.isin({"functional", "mixed"})),
        ]:
            odds, p_value = fisher_exact(
                [
                    [int((members & hit).sum()), int((members & ~hit).sum())],
                    [int((~members & hit).sum()), int((~members & ~hit).sum())],
                ],
                alternative="greater",
            )
            axes.append(
                {
                    "classes": label,
                    "axis": axis,
                    "positions": int(members.sum()),
                    "annotated": int((members & hit).sum()),
                    "odds ratio": odds,
                    "p": p_value,
                }
            )
    axis_table = pd.DataFrame(axes)
    print("\n=== the same question at the axis level, where the classes do not subtract each other ===")
    print(axis_table.round(3).to_string(index=False))
    axis_table.to_parquet(OUT / "trivial_axes.parquet", index=False)

    result = pd.concat(rows).reset_index()
    result.to_parquet(OUT / "trivial_classes.parquet", index=False)
    print(f"\nwrote {OUT}/trivial_classes.parquet")
    leave_one_protein_out()
    permutation_test()
    quantile_sweep()


if __name__ == "__main__":
    main()
