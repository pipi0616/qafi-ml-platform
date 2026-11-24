"""Supplementary figure: both published decompositions on every measurement they share.

One protein is not a benchmark. Five of the other method's genes are locked test proteins here with
measurements attached, which gives thirteen measurements: three that see folding alone, and ten that
read activity or binding. The question each row asks is which predictor's corresponding term tracks that
measurement, so the folding rows compare folding terms and the activity rows compare the second term of
each method.

Run: uv run python -I paper/figures/fig_competitor.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, "paper")

import style  # noqa: E402

PAIRED = Path("data/mavedb_paired")


def rows() -> pd.DataFrame:
    comparison = pd.read_parquet(PAIRED / "model_comparison.parquet")
    model = str(comparison.sort_values("proteins").iloc[0].model)
    table = pd.read_parquet(PAIRED / f"galpern_comparison_{model}.parquet")
    functional = table.reads.isin(["activity", "binding"])
    return table.assign(
        axis=np.where(functional, "functional", "folding"),
        ours=np.where(functional, table.our_func, table.our_fold),
        theirs=np.where(functional, table.their_dark, table.their_fold),
        # Their second term is a residual; on an activity row their combined prediction is the
        # comparison that is actually fair, and the text reports both, so the panel must show both.
        combined=np.where(functional, table.their_total, table.their_fold),
        label=[f"{p} · {m[:30]}" for p, m in zip(table.protein, table.measurement, strict=True)],
    ).sort_values(["axis", "ours"], ascending=[True, True])


def main() -> None:
    style.use()
    frame = rows()
    fig, ax = plt.subplots(figsize=(style.DOUBLE_COLUMN, 0.3 * len(frame) + 1.6))
    y = np.arange(len(frame))
    for yi, row in zip(y, frame.itertuples(), strict=True):
        ax.plot([row.theirs, row.ours], [yi, yi], color=style.GRID, linewidth=1.8, zorder=2)
        ax.scatter(row.theirs, yi, s=36, color=style.COMPETITOR, zorder=3)
        ax.scatter(
            row.ours, yi, s=38, color=style.FOLDING if row.axis == "folding" else style.FUNCTIONAL, zorder=4
        )
        ax.scatter(row.esm2, yi, s=26, marker="D", color=style.LANGUAGE_MODEL, zorder=3)
        if row.axis == "functional":
            ax.scatter(
                row.combined,
                yi,
                s=30,
                marker="s",
                facecolor="none",
                edgecolor=style.COMPETITOR,
                linewidth=1.2,
                zorder=3,
            )
    ax.axvline(0, color=style.MUTED, linewidth=0.8, zorder=1)
    ax.set_yticks(y)
    ax.set_yticklabels(frame.label, fontsize=7)
    ax.set_xlabel(
        "Spearman with the measurement, signs aligned so higher is better\n"
        "folding rows compare the two folding terms; activity rows compare the two second terms"
    )
    ax.set_title("Both decompositions on every measurement they share", loc="left", pad=20)
    handles = [
        plt.Line2D([], [], marker="o", linestyle="", color=style.FOLDING, label="our folding energy"),
        plt.Line2D([], [], marker="o", linestyle="", color=style.FUNCTIONAL, label="our functional energy"),
        plt.Line2D(
            [], [], marker="o", linestyle="", color=style.COMPETITOR, label="their corresponding term"
        ),
        plt.Line2D(
            [],
            [],
            marker="s",
            linestyle="",
            markerfacecolor="none",
            markeredgecolor=style.COMPETITOR,
            color="none",
            label="their combined prediction",
        ),
        plt.Line2D([], [], marker="D", linestyle="", color=style.LANGUAGE_MODEL, label="ESM-2 log-odds"),
    ]
    # The legend used to sit inside the axes and covered the bottom rows; above the panel it covers
    # nothing, and the rows are the point of the figure.
    ax.legend(
        handles=handles,
        frameon=False,
        ncol=4,
        loc="lower center",
        bbox_to_anchor=(0.5, 1.0),
        fontsize=7,
        handletextpad=0.3,
        columnspacing=1.2,
    )
    style.frame(ax)
    path = style.save(fig, "fig_competitor")
    for axis, part in frame.groupby("axis"):
        print(
            f"{axis}: {len(part)} measurements, ours median {part.ours.median():.3f} vs "
            f"theirs {part.theirs.median():.3f}, ours ahead on {int((part.ours > part.theirs).sum())}"
        )
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
