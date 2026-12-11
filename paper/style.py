"""One visual language for every figure in the manuscript.

Figures are built from a shared set of roles rather than ad-hoc colours, so that a reader can tell what
a colour means without a caption: the energy a measurement should track is always the same blue, the
other energy always the same orange, a published competitor always grey-brown, and a language-model
baseline always green. The palette is the validated default categorical set; its first three slots clear
the colour-vision and normal-vision separation checks for every pair, which matters here because several
figures put three marks on one row.

Everything is drawn on white, in English, at a size that survives a two-column reduction.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt

FIGURES = Path("paper/figures")

SURFACE = "#FFFFFF"
INK = "#0b0b0b"
MUTED = "#52514e"
GRID = "#dedcd6"

# Roles, not names. Two energies, a competitor, a language model, and a neutral for "everything else".
FOLDING = "#2a78d6"
FUNCTIONAL = "#eb6834"
MATCHING = FOLDING  # the energy a given measurement should track, where the figure is about matching
OTHER = FUNCTIONAL
COMPETITOR = "#8a7f6d"
LANGUAGE_MODEL = "#1baf7a"
NEUTRAL = "#9a978f"

# One point of Spearman is the unit of interest throughout, so axes are not stretched to fill space.
SINGLE_COLUMN = 3.4
DOUBLE_COLUMN = 7.1


def use() -> None:
    """Apply the manuscript's rcParams. Call once per figure script."""
    # The figures are written to files and never shown, and a file should not depend on the machine
    # that drew it: the windowing backend a laptop picks rounds a canvas to a different number of
    # pixels than the one a server has.
    plt.switch_backend("Agg")
    mpl.rcParams.update(
        {
            "figure.facecolor": SURFACE,
            "axes.facecolor": SURFACE,
            "savefig.facecolor": SURFACE,
            "font.size": 8,
            "axes.titlesize": 9,
            "axes.labelsize": 8,
            "xtick.labelsize": 7.5,
            "ytick.labelsize": 7.5,
            "legend.fontsize": 7.5,
            "axes.edgecolor": GRID,
            "axes.labelcolor": MUTED,
            "text.color": INK,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.major.size": 3,
            "ytick.major.size": 3,
            "grid.color": GRID,
            "grid.linewidth": 0.6,
            "lines.linewidth": 1.4,
            "figure.dpi": 150,
            "savefig.dpi": 400,
            "savefig.bbox": "tight",
            "pdf.fonttype": 42,  # editable text in the vector file, which journals ask for
            "ps.fonttype": 42,
        }
    )


def frame(ax, grid_axis: str = "x") -> None:
    """The recessive grid and axis treatment every panel shares."""
    ax.set_axisbelow(True)
    ax.grid(axis=grid_axis, alpha=0.7)
    ax.tick_params(length=3)


def panel_label(ax, letter: str, dx: float = -0.08, dy: float = 1.04) -> None:
    """The bold letter a journal wants in the corner of each panel."""
    ax.text(
        dx,
        dy,
        letter,
        transform=ax.transAxes,
        fontsize=10,
        fontweight="bold",
        color=INK,
        va="bottom",
        ha="left",
    )


def save(fig, name: str) -> Path:
    """Write both the vector file for the journal and a png for reading in a notebook."""
    FIGURES.mkdir(parents=True, exist_ok=True)
    pdf = FIGURES / f"{name}.pdf"
    fig.savefig(pdf)
    fig.savefig(FIGURES / f"{name}.png")
    plt.close(fig)
    return pdf
