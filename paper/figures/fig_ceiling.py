"""Main figure: how much paired data exists, and what more of it buys.

a  What survives from MaveDB's whole public corpus. Identifiability needs a variant measured both ways,
   so the funnel ends at proteins carrying both readouts on the same variants, not at proteins with two
   assays attached.
b  Why that last step matters: the number of variants each candidate protein has under both readouts.
   Two of the five proteins the survey added clear it; SRC has none at all, because its two assays cover
   different domains.
c  What changing the readout's training proteins does, measured by leaving one paired protein out at a
   time. Nothing separates the configurations: the spread between them is an order of magnitude smaller
   than the spread between proteins.

Run: uv run python -I paper/figures/fig_ceiling.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, "paper")
sys.path.insert(0, "src")

import style  # noqa: E402

import results  # noqa: E402

OUT = Path("data/mavedb_paired")
MIN_SHARED = 500
BASELINE = "published 9"


def funnel_counts() -> list[tuple[str, int]]:
    """The survey, step by step, each number read from the artefact the step wrote."""
    sets = pd.read_parquet(OUT / "score_sets.parquet")
    candidates = pd.read_parquet(OUT / "candidates.parquet")
    orientation = pd.read_parquet(OUT / "orientation.parquet")
    folds = pd.read_parquet(OUT / "cv_folds.parquet")

    kept = orientation[orientation.excluded_because.isna() & orientation.final_sign.notna()]
    readouts = kept.groupby("uniprot_id").kind_readout.apply(set)
    curated = sorted(readouts[readouts.apply(lambda s: {"abundance", "activity"} <= s)].index)
    # The last three steps are three different numbers and were once labelled as if two of them were
    # the same: how many proteins clear the threshold anywhere, how many of those are on the training
    # side, and how many the model uses. Each is read from the same registry the prose reads.
    everywhere = len(results.shared_both_ways(MIN_SHARED, side=None))
    return [
        ("score sets in the release", 2777),
        ("human, current, protein-coding", len(sets)),
        ("proteins with both readouts", candidates.uniprot_id.nunique()),
        ("after curating on what was measured", len(curated)),
        (f"≥{MIN_SHARED} variants under both, anywhere", everywhere),
        (f"≥{MIN_SHARED} and on the training side", folds.protein.nunique()),
        ("used by the model here", len(results.published_paired())),
    ]


def panel_funnel(ax) -> None:
    steps = funnel_counts()
    y = np.arange(len(steps))[::-1]
    values = [count for _, count in steps]
    colours = [style.NEUTRAL] * 3 + [style.FUNCTIONAL, style.FOLDING, style.COMPETITOR]
    ax.barh(y, values, color=colours, height=0.62)
    for yi, (_, count) in zip(y, steps, strict=True):
        ax.text(count * 1.25, yi, f"{count:,}", fontsize=7.5, color=style.INK, va="center")
    ax.set_yticks(y)
    ax.set_yticklabels([label for label, _ in steps])
    ax.set_xscale("log")
    ax.set_xlim(5, 9000)
    ax.set_xlabel("count (log scale)")
    ax.set_title("What a survey of the public corpus leaves", loc="left")
    style.frame(ax)


def shared_counts() -> pd.DataFrame:
    """Per candidate protein, how many variants carry both readouts.

    Counted from the label tables on (position, substitution), which is what identifiability needs; no
    embeddings or model are involved, so this panel can be redrawn from the data alone.
    """
    import sys as _sys

    _sys.path.insert(0, "notebooks/F_science/scripts")
    from qafi_core.energy import ABUNDANCE, ACTIVITY, readout_kind

    titles = pd.read_parquet("data/models/dataset_titles.parquet").set_index("dataset_id").title.to_dict()
    survey = pd.read_parquet(OUT / "set_stats.parquet").set_index("urn").title.to_dict()
    titles.update(survey)
    columns = ["dataset_id", "data_kind", "uniprot_id", "uniprot_position", "alt_aa"]
    labels = pd.concat(
        [
            pd.read_parquet("data/models/train_variants.parquet", columns=columns),
            pd.read_parquet(OUT / "new_features.parquet", columns=columns),
        ],
        ignore_index=True,
    )
    labels["kind"] = [
        readout_kind(k, titles.get(d)) for k, d in zip(labels.data_kind, labels.dataset_id, strict=True)
    ]
    rows = []
    for protein, group in labels.groupby("uniprot_id"):
        keys = {
            kind: set(zip(part.uniprot_position, part.alt_aa, strict=True))
            for kind, part in group.groupby("kind")
        }
        if ABUNDANCE in keys and ACTIVITY in keys:
            rows.append({"protein": protein, "variants": len(keys[ABUNDANCE] & keys[ACTIVITY])})
    return pd.DataFrame(rows).sort_values("variants")


def panel_shared(ax) -> None:
    """Variants carrying both readouts, per candidate protein, with the admission line."""
    table = shared_counts()
    y = np.arange(len(table))
    colours = [style.FOLDING if v >= MIN_SHARED else style.NEUTRAL for v in table.variants]
    ax.barh(y, table.variants.clip(lower=20), color=colours, height=0.62)
    for yi, row in zip(y, table.itertuples(), strict=True):
        ax.text(
            max(row.variants, 20) * 1.2,
            yi,
            f"{row.variants:,}" if row.variants else "none",
            fontsize=7,
            color=style.INK,
            va="center",
        )
    ax.axvline(MIN_SHARED, color=style.INK, linewidth=1, linestyle="--")
    ax.text(MIN_SHARED * 1.1, len(table) - 0.3, f"{MIN_SHARED} variants", fontsize=7, color=style.MUTED)
    ax.set_yticks(y)
    genes = pd.read_parquet("data/models/gene_names.parquet").set_index("uniprot_id").gene
    ax.set_yticklabels([genes.get(p, p) for p in table.protein])
    ax.set_xscale("log")
    ax.set_xlim(15, 60000)
    ax.set_xlabel("variants measured by both an abundance and an activity assay")
    ax.set_title("A protein counts only where the same variants carry both", loc="left")
    style.frame(ax)


def panel_configurations(ax) -> None:
    folds = pd.read_parquet(OUT / "cv_folds.parquet")
    order = folds.groupby("configuration").separation.mean().sort_values().index.tolist()
    rng = np.random.default_rng(0)
    for y, configuration in enumerate(order):
        values = folds.loc[folds.configuration == configuration, "separation"].values
        colour = style.COMPETITOR if configuration == BASELINE else style.NEUTRAL
        ax.scatter(
            values,
            np.full(len(values), y) + rng.uniform(-0.14, 0.14, len(values)),
            s=16,
            facecolor=colour,
            edgecolor="none",
            alpha=0.8,
            zorder=3,
        )
        mean = values.mean()
        ax.plot([mean, mean], [y - 0.3, y + 0.3], color=style.INK, linewidth=1.8, zorder=4)
        ax.text(0.56, y, f"{mean:.3f}", fontsize=7.5, color=style.INK, va="center")
    ax.axvline(0, color=style.MUTED, linewidth=0.8)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([c.replace(" + ", "\n+ ") for c in order])
    ax.set_xlim(-0.09, 0.68)
    ax.set_xlabel(
        "separation on a held-out protein (folding gap + functional gap);"
        f"\nbar: mean over {folds.protein.nunique()} proteins"
    )
    ax.set_title("No configuration separates better than the one used here", loc="left")
    style.frame(ax)


def main() -> None:
    style.use()
    fig = plt.figure(figsize=(style.DOUBLE_COLUMN, 6.4))
    grid = fig.add_gridspec(3, 1, height_ratios=[0.75, 1.5, 0.95], hspace=1.0)
    axes = [fig.add_subplot(grid[i, 0]) for i in range(3)]
    panel_funnel(axes[0])
    panel_shared(axes[1])
    panel_configurations(axes[2])
    for ax, letter in zip(axes, "abc", strict=True):
        style.panel_label(ax, letter, dx=-0.30)
    path = style.save(fig, "fig_ceiling")

    print("funnel:", funnel_counts())
    folds = pd.read_parquet(OUT / "cv_folds.parquet")
    print(folds.groupby("configuration").separation.agg(["mean", "std", "count"]).round(3).to_string())
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
