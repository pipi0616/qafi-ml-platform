"""Figures for the paired-data chapter: the configuration comparison, and the held-out proteins."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path("data/mavedb_paired")
SURFACE = "#FFFFFF"
INK = "#0b0b0b"
MUTED = "#52514e"
GRID = "#dedcd6"
MATCHING = "#2a78d6"  # the energy the measurement should track
OTHER = "#eb6834"  # the other energy
THIRD = "#1baf7a"


def _frame(ax) -> None:
    ax.set_facecolor(SURFACE)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(GRID)
    ax.tick_params(colors=MUTED, labelsize=9, length=3)


def configuration_comparison(path: Path | None = None):
    """One row per readout configuration, one dot per held-out protein, the mean as a bar."""
    folds = pd.read_parquet(OUT / "cv_folds.parquet")
    order = (
        folds.groupby("configuration").separation.mean().sort_values().index.tolist()
    )
    fig, ax = plt.subplots(figsize=(9.2, 3.4), facecolor=SURFACE)
    _frame(ax)
    rng = np.random.default_rng(0)
    for y, configuration in enumerate(order):
        values = folds.loc[folds.configuration == configuration, "separation"].values
        jitter = rng.uniform(-0.13, 0.13, len(values))
        ax.scatter(
            values,
            np.full(len(values), y) + jitter,
            s=34,
            facecolor=MATCHING,
            edgecolor=SURFACE,
            linewidth=0.8,
            alpha=0.75,
            zorder=3,
        )
        mean = values.mean()
        ax.plot([mean, mean], [y - 0.32, y + 0.32], color=INK, linewidth=2, zorder=4)
        # The means sit in a column at the right rather than above each tick, where they would collide
        # with the row above's dots.
        ax.text(0.58, y, f"mean {mean:.3f}", color=INK, fontsize=9, ha="left", va="center")
    ax.set_xlim(-0.08, 0.72)
    ax.axvline(0, color=GRID, linewidth=1, zorder=1)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order, fontsize=9, color=INK)
    ax.set_xlabel("Separation on a held-out protein  (folding gap + functional gap)", fontsize=9, color=MUTED)
    ax.set_title(
        "Separation by readout configuration, leave-one-protein-out",
        fontsize=11,
        color=INK,
        loc="left",
        pad=10,
    )
    ax.grid(axis="x", color=GRID, linewidth=0.6, alpha=0.7, zorder=0)
    ax.set_axisbelow(True)
    fig.tight_layout()
    if path:
        fig.savefig(path, dpi=200, facecolor=SURFACE)
    return fig


def held_out_proteins(model: str = "9", path: Path | None = None):
    """For each held-out paired protein and each of its two tests, the matching energy against the other."""
    table = pd.read_parquet(OUT / "paired_test_comparison.parquet")
    table = table[table.model == model].copy()
    table["axis"] = np.where(table.test.str.startswith("abundance"), "folding axis", "functional axis")
    table["label"] = table.protein + "  ·  " + table.axis
    table = table.sort_values(["axis", "protein"], ascending=[False, True]).reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(9.2, 3.6), facecolor=SURFACE)
    _frame(ax)
    for y, row in table.iterrows():
        ax.plot(
            [row.wrong_energy, row.right_energy],
            [y, y],
            color=GRID,
            linewidth=2,
            solid_capstyle="round",
            zorder=2,
        )
        ax.scatter(row.wrong_energy, y, s=70, facecolor=OTHER, edgecolor=SURFACE, linewidth=1.2, zorder=3)
        ax.scatter(row.right_energy, y, s=70, facecolor=MATCHING, edgecolor=SURFACE, linewidth=1.2, zorder=4)
        mark = "" if row.p_one_sided < 0.05 else "   not significant"
        ax.text(
            max(row.right_energy, row.wrong_energy) + 0.025,
            y,
            f"{row.right_energy:.2f} vs {row.wrong_energy:.2f}{mark}",
            fontsize=9,
            color=INK,
            va="center",
        )
    ax.scatter([], [], s=70, facecolor=MATCHING, label="the energy the assay should see")
    ax.scatter([], [], s=70, facecolor=OTHER, label="the other energy")
    ax.legend(frameon=False, fontsize=9, labelcolor=MUTED, loc="lower right", bbox_to_anchor=(1.0, -0.02))
    ax.set_yticks(range(len(table)))
    ax.set_yticklabels(table.label, fontsize=9, color=INK)
    ax.set_xlim(-0.02, 0.95)
    ax.set_xlabel("Spearman correlation with the measurement", fontsize=9, color=MUTED)
    ax.set_title(
        "Held-out proteins measured both ways, scored once",
        fontsize=11,
        color=INK,
        loc="left",
        pad=10,
    )
    ax.grid(axis="x", color=GRID, linewidth=0.6, alpha=0.7, zorder=0)
    ax.set_axisbelow(True)
    fig.tight_layout()
    if path:
        fig.savefig(path, dpi=200, facecolor=SURFACE)
    return fig


def galpern(model: str = "9", path: Path | None = None):
    """Our two energies against the other published decomposition, on every protein both methods cover."""
    table = pd.read_parquet(OUT / f"galpern_comparison_{model}.parquet")
    table = table.copy()
    # "folding" and "abundance" rows both see folding alone; only activity and binding read function.
    table["functional"] = table.reads.isin(["activity", "binding"])
    rows = []
    for _, row in table.iterrows():
        ours = row.our_func if row.functional else row.our_fold
        theirs = row.their_dark if row.functional else row.their_fold
        rows.append(
            {
                "label": f"{row.protein}  ·  {row.measurement[:42]}",
                "axis": "functional axis" if row.functional else "folding axis",
                "ours": ours,
                "theirs": theirs,
                "esm2": row.esm2,
            }
        )
    frame = pd.DataFrame(rows).sort_values(["axis", "ours"], ascending=[False, True]).reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(9.6, 0.34 * len(frame) + 1.9), facecolor=SURFACE)
    _frame(ax)
    for y, row in frame.iterrows():
        ax.plot([row.theirs, row.ours], [y, y], color=GRID, linewidth=2, zorder=2)
        ax.scatter(row.theirs, y, s=54, facecolor=OTHER, edgecolor=SURFACE, linewidth=1.1, zorder=3)
        ax.scatter(row.ours, y, s=54, facecolor=MATCHING, edgecolor=SURFACE, linewidth=1.1, zorder=4)
        ax.scatter(row.esm2, y, s=40, marker="D", facecolor=THIRD, edgecolor=SURFACE, linewidth=1.1, zorder=3)
    ax.scatter([], [], s=54, facecolor=MATCHING, label="our energy")
    ax.scatter([], [], s=54, facecolor=OTHER, label="theirs")
    ax.scatter([], [], s=40, marker="D", facecolor=THIRD, label="ESM-2 log-odds")
    ax.legend(frameon=False, fontsize=9, labelcolor=MUTED, loc="lower right")
    ax.set_yticks(range(len(frame)))
    ax.set_yticklabels(frame.label, fontsize=8.5, color=INK)
    ax.axvline(0, color=GRID, linewidth=1, zorder=1)
    ax.set_xlabel("Spearman correlation with the measurement, signs aligned", fontsize=9, color=MUTED)
    ax.set_title(
        "Two published decompositions on the proteins both of them cover",
        fontsize=11,
        color=INK,
        loc="left",
        pad=10,
    )
    ax.grid(axis="x", color=GRID, linewidth=0.6, alpha=0.7, zorder=0)
    ax.set_axisbelow(True)
    fig.tight_layout()
    if path:
        fig.savefig(path, dpi=200, facecolor=SURFACE)
    return fig


if __name__ == "__main__":
    figures = Path("data/mavedb_paired/figures")
    figures.mkdir(parents=True, exist_ok=True)
    configuration_comparison(figures / "configurations.png")
    held_out_proteins("9", figures / "held_out.png")
    if (OUT / "galpern_comparison_9.parquet").exists():
        galpern("9", figures / "galpern.png")
    print(f"wrote the figures to {figures}")
