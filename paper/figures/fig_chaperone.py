"""Main figure: which variants an approved chaperone rescues, and why the mechanism matters.

a  Ranking α-galactosidase A's labelled substitutions by each score, with the bootstrap interval of each
   AUROC. The intervals overlap, which is why the comparison that matters is the paired one below them:
   both scores recomputed on the same resampled variants, so what is tested is the difference.
b  The two predicted energies of the variants the drug rescues against those it does not. The direction
   is the finding: rescued variants are mildly destabilised with their functional side comparatively
   intact, not severely destabilised with function preserved.

Run: uv run python -I paper/figures/fig_chaperone.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, "paper")

import style  # noqa: E402

FABRY = Path("data/fabry")
LABELS = {
    "our functional energy": ("Our functional energy", style.FUNCTIONAL),
    "our folding energy": ("Our folding energy", style.FOLDING),
    "ESM-2 log-odds": ("ESM-2 log-odds", style.LANGUAGE_MODEL),
    "burial x ESM-2 log-odds": ("Burial × ESM-2 log-odds", style.COMPETITOR),
    "solvent accessibility": ("Solvent accessibility", style.NEUTRAL),
}


def panel_ranking(ax) -> pd.DataFrame:
    ranked = pd.read_parquet(FABRY / "ranking.parquet")
    comparison = pd.read_parquet(FABRY / "comparison.parquet").set_index(["better", "worse"])
    ranked = ranked[ranked.score.isin(LABELS)].reset_index(drop=True)
    y = np.arange(len(ranked))[::-1]
    for yi, row in zip(y, ranked.itertuples(), strict=True):
        name, colour = LABELS[row.score]
        ax.plot([row.low, row.high], [yi, yi], color=colour, linewidth=1.6, solid_capstyle="round")
        ax.scatter(row.auroc, yi, s=30, color=colour, zorder=3)
        ax.text(row.high + 0.006, yi, f"{row.auroc:.3f}", fontsize=7, color=style.INK, va="center")
    ax.set_yticks(y)
    ax.set_yticklabels([LABELS[s][0] for s in ranked.score])
    ax.axvline(0.5, color=style.MUTED, linewidth=0.8)
    ax.set_xlim(0.48, 0.86)
    gap = comparison.loc[("ddg_func", "esm_delta")]
    ax.set_xlabel(
        "AUROC separating rescued from not rescued\n"
        "bars: 95% bootstrap intervals, which overlap\n"
        f"paired test: {gap.gap:+.3f}, one-sided p = {gap.p_one_sided:.3f}"
    )
    ax.set_title("Ranking the amenability list", loc="left")
    style.frame(ax)
    return ranked


def panel_energies(ax) -> None:
    table = pd.read_parquet(FABRY / "rescored.parquet")
    rng = np.random.default_rng(0)
    for responds, colour, label in [
        (False, style.NEUTRAL, "not rescued"),
        (True, style.FUNCTIONAL, "rescued"),
    ]:
        part = table[table.responds == responds]
        ax.scatter(
            part.ddg_fold,
            part.ddg_func + rng.normal(0, 0.02, len(part)),
            s=7,
            color=colour,
            alpha=0.45,
            edgecolor="none",
            label=f"{label} (n = {len(part):,})",
        )
    medians = table.groupby("responds")[["ddg_fold", "ddg_func"]].median()
    for responds, colour in [(False, style.NEUTRAL), (True, style.FUNCTIONAL)]:
        ax.scatter(
            medians.loc[responds, "ddg_fold"],
            medians.loc[responds, "ddg_func"],
            s=80,
            marker="X",
            color=colour,
            edgecolor="#ffffff",
            linewidth=1.2,
            zorder=4,
        )
    ax.set_xlabel("predicted folding energy (kcal/mol, positive = favourable)")
    ax.set_ylabel("predicted functional energy")
    ax.set_title("Rescued variants are the mildly destabilised ones", loc="left")
    ax.legend(frameon=False, loc="lower left", fontsize=7)
    style.frame(ax, grid_axis="both")


def main() -> None:
    style.use()
    fig = plt.figure(figsize=(style.DOUBLE_COLUMN, 2.9))
    grid = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.0], wspace=0.75)
    ax_a, ax_b = fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1])
    ranked = panel_ranking(ax_a)
    panel_energies(ax_b)
    style.panel_label(ax_a, "a", dx=-0.48)
    style.panel_label(ax_b, "b", dx=-0.28)
    path = style.save(fig, "fig_chaperone")
    print(ranked.round(3).to_string(index=False))
    print(
        pd.read_parquet(FABRY / "rescored.parquet")
        .groupby("responds")[["ddg_fold", "ddg_func"]]
        .median()
        .round(3)
    )
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
