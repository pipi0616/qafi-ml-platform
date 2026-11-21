"""Main figure: what each assay sees, and why paired measurements are what make the split identifiable.

a  The readout. One mutation changes two free energies; which of them an experiment can see is decided
   by the experiment, not by the model. An abundance assay reads the folded fraction, an activity assay
   reads folded and functional together, and a measurement already in kcal/mol reads the folding energy
   itself.
b  What happens when the readout learns from every protein instead of only the paired ones: the two
   energies stop being two. Measured on held-out KRAS, with the two standard remedies that do not work.

Run: uv run python -I paper/figures/fig_readout.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

sys.path.insert(0, "paper")

import style  # noqa: E402

OUT = Path("data/mavedb_paired")


def _box(ax, x, y, w, h, text, colour, text_colour=None, fontsize=7.5) -> None:
    ax.add_patch(
        FancyBboxPatch(
            (x, y),
            w,
            h,
            boxstyle="round,pad=0.012,rounding_size=0.02",
            linewidth=0,
            facecolor=colour,
        )
    )
    ax.text(
        x + w / 2,
        y + h / 2,
        text,
        ha="center",
        va="center",
        fontsize=fontsize,
        color=text_colour or style.INK,
    )


def _arrow(ax, start, end) -> None:
    ax.add_patch(
        FancyArrowPatch(
            start,
            end,
            arrowstyle="-|>",
            mutation_scale=7,
            linewidth=0.9,
            color=style.MUTED,
            shrinkA=2,
            shrinkB=2,
        )
    )


def panel_readout(ax) -> None:
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    _box(ax, 0.00, 0.44, 0.17, 0.14, "one\nsubstitution", "#eceae4")
    _box(ax, 0.26, 0.62, 0.21, 0.14, "ΔΔG$_{fold}$", style.FOLDING, "#ffffff", 9)
    _box(ax, 0.26, 0.26, 0.21, 0.14, "ΔΔG$_{func}$", style.FUNCTIONAL, "#ffffff", 9)
    _arrow(ax, (0.17, 0.53), (0.26, 0.69))
    _arrow(ax, (0.17, 0.49), (0.26, 0.33))

    readouts = [
        (0.80, "stability in kcal/mol", "reads ΔΔG$_{fold}$ directly", [True, False]),
        (0.50, "abundance assay", "reads the folded fraction $f$", [True, False]),
        (0.20, "activity or binding assay", "reads $f \\times g$, folded and working", [True, True]),
    ]
    for y, name, formula, (uses_fold, uses_func) in readouts:
        _box(ax, 0.60, y - 0.07, 0.40, 0.14, "", "#f4f2ec")
        ax.text(0.62, y + 0.025, name, fontsize=7.5, color=style.INK, va="center")
        ax.text(0.62, y - 0.035, formula, fontsize=7, color=style.MUTED, va="center")
        if uses_fold:
            _arrow(ax, (0.47, 0.69), (0.60, y + 0.01))
        if uses_func:
            _arrow(ax, (0.47, 0.33), (0.60, y - 0.01))

    ax.text(
        0.0,
        0.06,
        "Only an assay that sees folding alone can pin ΔΔG$_{fold}$;\n"
        "what an activity assay shows beyond that is ΔΔG$_{func}$.",
        fontsize=7,
        color=style.MUTED,
        va="center",
    )
    ax.set_title("What each kind of experiment can see", loc="left")


def panel_identifiability(ax) -> None:
    path = OUT / "identifiability.parquet"
    if not path.exists():
        ax.text(0.5, 0.5, "run identifiability.py", ha="center", va="center", color=style.MUTED)
        ax.axis("off")
        return
    table = pd.read_parquet(path)
    labels = {
        "all proteins": "every protein",
        "all proteins + L1 on the functional energy": "every protein\n+ L1 penalty",
        "all proteins, folding not pinned": "every protein,\nfolding not pinned",
        "paired proteins only": "proteins measured\nboth ways",
    }
    table = table.set_index("configuration").loc[list(labels)].reset_index()
    y = np.arange(len(table))[::-1]
    colours = [style.FOLDING if c == "paired proteins only" else style.NEUTRAL for c in table.configuration]
    ax.barh(y, table["the two energies' correlation"], color=colours, height=0.58)
    spreads = dict(zip(table.configuration, table["functional energy's spread"], strict=True))
    for yi, (configuration, value) in zip(
        y, zip(table.configuration, table["the two energies' correlation"], strict=True), strict=True
    ):
        ax.text(value + 0.02, yi, f"{value:.2f}", fontsize=7.5, color=style.INK, va="center")
        # The L1 row has the lowest correlation and is the worst configuration: it got there by
        # deleting one of the two energies. A reader scanning the bars has to be told that here.
        if spreads[configuration] < 0.05:
            ax.text(
                value + 0.14,
                yi,
                f"functional energy collapsed\n(s.d. {spreads[configuration]:.3f} kcal/mol)",
                fontsize=6.5,
                color=style.FUNCTIONAL,
                va="center",
            )
    ax.set_yticks(y)
    ax.set_yticklabels([labels[c] for c in table.configuration])
    ax.set_xlim(0, 1.15)
    ax.set_xlabel(
        "how correlated the two predicted energies are\nwith each other on held-out KRAS (lower is better)"
    )
    ax.set_title("Two energies, or one wearing two names", loc="left")
    style.frame(ax)


def main() -> None:
    style.use()
    fig = plt.figure(figsize=(style.DOUBLE_COLUMN, 2.9))
    grid = fig.add_gridspec(1, 2, width_ratios=[1.2, 1.0], wspace=0.95)
    ax_a = fig.add_subplot(grid[0, 0])
    ax_b = fig.add_subplot(grid[0, 1])
    panel_readout(ax_a)
    panel_identifiability(ax_b)
    style.panel_label(ax_a, "a", dx=-0.04)
    style.panel_label(ax_b, "b", dx=-0.42)
    path = style.save(fig, "fig_readout")
    if (OUT / "identifiability.parquet").exists():
        print(pd.read_parquet(OUT / "identifiability.parquet").round(3).to_string(index=False))
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
