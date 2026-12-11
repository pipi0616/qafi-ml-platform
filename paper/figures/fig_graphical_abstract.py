"""Graphical abstract: one mutation, two free energies, and what the split finds on unseen proteins.

Left to right, the argument of the paper in three steps. A mutation changes two free energies. Which of
them an experiment reads is decided by the experiment, which is what lets assays of different kinds
train one model. And on the human proteins that gave the model nothing, the positions each energy calls
costly fall on opposite sides of chance for annotated functional sites, further apart than the two
features the split could have been replaced by.

The right-hand panel is drawn from the same artefact as Table S13, so the picture cannot say something
the table does not.

Journals that take a graphical abstract ask for a landscape image at least 1328 pixels wide that still
reads at 13 cm; this is drawn on a canvas of exactly 13 cm and saved at 600 dpi, and the script stops
if any text runs off that canvas.

Run: uv run python -I paper/figures/fig_graphical_abstract.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.legend_handler import HandlerTuple
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch
from matplotlib.text import Text

sys.path.insert(0, "paper")

import style  # noqa: E402

ENRICHMENT = Path("data/proteome/enrichment.parquet")
WIDTH_CM, HEIGHT_CM = 13.0, 5.2
DPI = 600


def box(ax, x, y, w, h, text, colour, text_colour=style.INK, size=7.0) -> None:
    ax.add_patch(
        FancyBboxPatch(
            (x, y),
            w,
            h,
            boxstyle="round,pad=0.006,rounding_size=0.02",
            linewidth=0,
            facecolor=colour,
            clip_on=False,
        )
    )
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=size, color=text_colour)


def arrow(ax, start, end) -> None:
    ax.add_patch(
        FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=6, linewidth=0.8, color=style.MUTED)
    )


def energies(ax) -> None:
    """One mutation changes two free energies, and each kind of assay reads a different part of them."""
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.text(0, 0.985, "One mutation, two free energies", fontsize=8.0, weight="bold", va="top")

    box(ax, 0.01, 0.45, 0.17, 0.16, "mutation", style.GRID)
    box(ax, 0.245, 0.63, 0.285, 0.16, "cost to folding", style.FOLDING, "white")
    box(ax, 0.245, 0.27, 0.285, 0.16, "cost to function", style.FUNCTIONAL, "white")
    arrow(ax, (0.185, 0.56), (0.24, 0.69))
    arrow(ax, (0.185, 0.50), (0.24, 0.37))

    ax.plot([0.575, 0.575], [0.25, 0.81], color=style.GRID, linewidth=0.8)
    ax.text(0.60, 0.875, "what each assay reads", fontsize=6.5, color=style.MUTED, va="center")
    rows = [
        (0.71, "abundance", [style.FOLDING]),
        (0.53, "activity", [style.FOLDING, style.FUNCTIONAL]),
        (0.35, "stability, kcal/mol", [style.FOLDING]),
    ]
    for y, name, reads in rows:
        ax.text(0.60, y, name, fontsize=7.0, va="center")
        for k, colour in enumerate(reads):
            chip = FancyBboxPatch(
                (0.935 + 0.04 * k, y - 0.035),
                0.03,
                0.07,
                boxstyle="round,pad=0.002,rounding_size=0.01",
                linewidth=0,
                facecolor=colour,
                clip_on=False,
            )
            ax.add_patch(chip)
    note = (
        "Assays of different kinds train one model;\nproteins measured both ways make the split identifiable."
    )
    ax.text(0.0, 0.085, note, fontsize=6.5, color=style.MUTED, va="center", linespacing=1.35)


def enrichment(ax) -> int:
    """Annotated functional sites in the classes each method calls costly, on the held-out proteome."""
    table = pd.read_parquet(ENRICHMENT)
    ours = table[table.classes == "ours"].set_index("class")
    control = table[table.classes != "ours"].set_index("class")
    classes = [
        ("functional", "functionally\ncostly", style.FUNCTIONAL),
        ("structural", "structurally\ncostly", style.FOLDING),
    ]
    for k, (name, _, colour) in enumerate(classes):
        for offset, frame, fill in ((-0.23, ours, colour), (0.23, control, style.NEUTRAL)):
            ratio = float(frame.loc[name, "odds ratio"])
            above = ratio > 1
            ax.bar(k + offset, ratio - 1, bottom=1, width=0.36, color=fill, linewidth=0)
            ax.text(
                k + offset,
                ratio * (1.10 if above else 0.91),
                f"{ratio:.1f}\u00d7" if above else f"{ratio:.2f}\u00d7",
                ha="center",
                va="bottom" if above else "top",
                fontsize=6.5,
            )
    ax.axhline(1, color=style.MUTED, linewidth=0.7)
    ax.set_yscale("log")
    ax.set_ylim(0.14, 50)
    ax.set_yticks([0.25, 1, 4])
    ax.set_yticklabels(["0.25", "1", "4"])
    ax.minorticks_off()
    ax.set_xlim(-0.55, 1.55)
    ax.set_xticks(range(len(classes)))
    ax.set_xticklabels([label for _, label, _ in classes], fontsize=6.5)
    ax.set_ylabel("enrichment for annotated\nfunctional sites", fontsize=6.5)
    ax.tick_params(axis="both", length=2, labelsize=6.5)
    ours_handle = (Patch(facecolor=style.FUNCTIONAL), Patch(facecolor=style.FOLDING))
    ax.legend(
        handles=[ours_handle, Patch(facecolor=style.NEUTRAL)],
        labels=["two energies", "burial + conservation"],
        handler_map={tuple: HandlerTuple(ndivide=None, pad=0)},
        loc="upper left",
        bbox_to_anchor=(0.0, 1.02),
        fontsize=6.2,
        frameon=False,
        handlelength=1.3,
        borderpad=0.1,
        labelspacing=0.25,
    )
    return int(ours.proteins.max())


def inside(figure) -> None:
    """Stop if any text runs off the canvas, which a tight crop would hide by widening the picture."""
    renderer = figure.canvas.get_renderer()
    canvas = figure.bbox
    for artist in figure.findobj(Text):
        if not artist.get_text().strip() or not artist.get_visible():
            continue
        extent = artist.get_window_extent(renderer)
        if extent.x0 < canvas.x0 or extent.x1 > canvas.x1 or extent.y0 < canvas.y0 or extent.y1 > canvas.y1:
            raise SystemExit(f"text runs off the {WIDTH_CM} cm canvas: {artist.get_text()!r}")


def main() -> None:
    style.use()
    figure = plt.figure(figsize=(WIDTH_CM / 2.54, HEIGHT_CM / 2.54))
    left = figure.add_axes([0.015, 0.04, 0.55, 0.92])
    right = figure.add_axes([0.698, 0.215, 0.295, 0.535])
    energies(left)
    proteins = enrichment(right)
    figure.text(
        0.605,
        0.948,
        f"{proteins:,} human proteins\nnever used in fitting",
        fontsize=7.5,
        weight="bold",
        va="top",
        linespacing=1.25,
    )
    figure.canvas.draw()
    inside(figure)
    # the canvas is the size the journal asks for, so it is written as it is and not cropped to its ink
    with plt.rc_context({"savefig.bbox": "standard"}):
        for suffix in ("pdf", "png"):
            figure.savefig(style.FIGURES / f"fig_graphical_abstract.{suffix}", dpi=DPI)
    print(f"wrote {style.FIGURES}/fig_graphical_abstract.pdf")


if __name__ == "__main__":
    main()
