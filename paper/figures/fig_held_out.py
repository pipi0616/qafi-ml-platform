"""Main figure: the decomposition on proteins the model never saw.

Three panels, which together are the paper's central claim:

a  KRAS, the only held-out protein whose two energies were themselves measured in kcal/mol. For each of
   the seven measured free energies, how well each of our two predicted energies tracks it. The matching
   energy should win every row, and the gap carries a bootstrap interval over whole positions.
b  Every held-out protein measured both ways. The folding axis asks whether abundance follows the folding
   energy; the functional axis asks whether what activity shows beyond abundance follows the functional
   energy.
c  Why one score cannot do this. For each predictor, how differently it answers the two questions. A
   single number has one value, so its two answers are nearly the same; two energies lean apart.

Run: uv run python -I paper/figures/fig_held_out.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, "src")
sys.path.insert(0, "paper")

import style  # noqa: E402

from qafi_core import validation  # noqa: E402

OUT = Path("data/mavedb_paired")
MODEL = "9"
MEASUREMENTS = [
    ("folding", "Folding ΔΔG"),
    ("binding_RAF1", "Binding: RAF1"),
    ("binding_SOS1", "Binding: SOS1"),
    ("binding_PIK3CG", "Binding: PIK3CG"),
    ("binding_RALGDS", "Binding: RALGDS"),
    ("binding_DARPinK55", "Binding: DARPin K55"),
    ("binding_DARPinK27", "Binding: DARPin K27"),
]


def kras_rows() -> pd.DataFrame:
    """Per measurement: both correlations, and the bootstrap interval of the gap over whole positions."""
    table = pd.read_parquet(OUT / f"kras_predictions_{MODEL}.parquet")
    rows = []
    for column, label in MEASUREMENTS:
        g = table.dropna(subset=[column])
        # The experiment reports positive = destabilising; we report positive = favourable.
        g = g.assign(measured=-g[column])
        right, wrong = (
            ("predicted_fold", "predicted_func")
            if column == "folding"
            else ("predicted_func", "predicted_fold")
        )
        boot = validation.bootstrap_gap(g, "measured", right, wrong, group="position")
        rows.append(
            {
                "label": label,
                "reads": "folding" if column == "folding" else "binding",
                "fold": stats.spearmanr(g.measured, g.predicted_fold).statistic,
                "func": stats.spearmanr(g.measured, g.predicted_func).statistic,
                "esm2": stats.spearmanr(g.measured, g.esm_delta).statistic,
                "gap": boot["gap"],
                "low": boot["low"],
                "high": boot["high"],
                "p": boot["p"],
            }
        )
    return pd.DataFrame(rows)


def panel_kras(ax, rows: pd.DataFrame) -> None:
    y = np.arange(len(rows))[::-1]
    ax.scatter(rows.fold, y, s=30, color=style.FOLDING, zorder=3, label="predicted folding energy")
    ax.scatter(rows.func, y, s=30, color=style.FUNCTIONAL, zorder=3, label="predicted functional energy")
    # The free baseline belongs here too. This was the one panel without it, and it is the panel a
    # reader finds most convincing -- on six of these seven rows ESM-2 is ahead of the energy that
    # should win, which the text says and the figure should not hide.
    ax.scatter(rows.esm2, y, s=24, marker="D", color=style.LANGUAGE_MODEL, zorder=4)
    for yi, row in zip(y, rows.itertuples(), strict=True):
        ax.plot([row.fold, row.func], [yi, yi], color=style.GRID, linewidth=1.6, zorder=2)
        # Two marks, because the text says the Bonferroni count is the one to hold on to and a single
        # star cannot say which rows it covers. ** survives the correction over the seven tests.
        star = "**" if row.p < 0.05 / len(rows) else ("*" if row.p < 0.05 else "")
        ax.text(0.475, yi, f"{row.gap:+.3f}{star}", fontsize=7, color=style.INK, va="center")
    ax.set_yticks(y)
    ax.set_yticklabels(rows.label)
    ax.set_xlim(0.1, 0.62)
    ax.set_xticks([0.15, 0.25, 0.35, 0.45])
    ax.set_xlabel(
        "Spearman with the measured free energy\n"
        "right: gap between the two; * p < 0.05, ** survives Bonferroni over the seven"
    )
    ax.set_title("KRAS, seven measured free energies", loc="left")
    style.frame(ax)


def panel_proteins(ax) -> None:
    table = pd.read_parquet(OUT / "paired_test_comparison.parquet")
    table = table[table.model == MODEL].copy()
    table["axis"] = np.where(table.test.str.startswith("abundance"), "folding", "functional")
    table = table.sort_values(["axis", "protein"], ascending=[True, True]).reset_index(drop=True)
    y = np.arange(len(table))[::-1]
    for yi, row in zip(y, table.itertuples(), strict=True):
        matching = style.FOLDING if row.axis == "folding" else style.FUNCTIONAL
        ax.plot([row.wrong_energy, row.right_energy], [yi, yi], color=style.GRID, linewidth=1.6, zorder=2)
        ax.scatter(row.wrong_energy, yi, s=28, color=style.NEUTRAL, zorder=3)
        ax.scatter(row.right_energy, yi, s=30, color=matching, zorder=4)
        # The panel's own test is energy against energy; a reader still wants to know where a free
        # single score lands, and on the functional axis it lands ahead of us on every protein.
        ax.scatter(row.esm2, yi, s=22, marker="D", color=style.LANGUAGE_MODEL, zorder=5)
        if row.p_one_sided >= 0.05:
            ax.text(row.right_energy + 0.03, yi, "n.s.", fontsize=7, color=style.MUTED, va="center")
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r.protein}  ({r.axis})" for r in table.itertuples()])
    ax.set_xlim(0.0, 0.78)
    ax.set_xlabel("Spearman with the measurement\nn.s.: the gap is not significant")
    ax.set_title("Every held-out protein measured both ways", loc="left")
    style.frame(ax)


def preference_rows(rows: pd.DataFrame) -> pd.DataFrame:
    """For each held-out protein, how far each predictor leans towards the folding question.

    A predictor's *preference* is how much better it tracks the folding measurement than the functional
    one. An earlier version of this panel reported it for KRAS alone, and read ESM-2's near-zero value
    there as a property of single scores. It is not: on the other three proteins ESM-2's preference runs
    from -0.22 to +0.27. The property of a single score is that it has exactly **one** preference per
    protein, wherever that happens to fall, while a decomposition has two that can differ -- so the
    panel now shows all four proteins, and the quantity to read is the distance between our two marks.
    """
    folding = rows[rows.reads == "folding"].iloc[0]
    binding = rows[rows.reads == "binding"]
    out = [
        {
            "protein": "KRAS",
            "fold": folding.fold - binding.fold.median(),
            "func": folding.func - binding.func.median(),
            "esm2": folding.esm2 - binding.esm2.median(),
        }
    ]
    paired = pd.read_parquet(OUT / "paired_test_comparison.parquet")
    paired = paired[paired.model == MODEL]
    for protein, group in paired.groupby("protein"):
        abundance = group[group.test.str.startswith("abundance")].iloc[0]
        activity = group[~group.test.str.startswith("abundance")].iloc[0]
        out.append(
            {
                "protein": protein,
                "fold": abundance.right_energy - activity.wrong_energy,
                "func": abundance.wrong_energy - activity.right_energy,
                "esm2": abundance.esm2 - activity.esm2,
            }
        )
    frame = pd.DataFrame(out)
    return frame.assign(spread=(frame.fold - frame.func).abs()).sort_values("spread")


def panel_one_score(ax, rows: pd.DataFrame) -> None:
    """How differently each predictor answers 'is the fold broken' and 'is the function broken'."""
    frame = preference_rows(rows)
    y = np.arange(len(frame))[::-1]
    for yi, row in zip(y, frame.itertuples(), strict=True):
        ax.plot([row.func, row.fold], [yi, yi], color=style.GRID, linewidth=2.2, zorder=2)
        ax.scatter(row.func, yi, s=32, color=style.FUNCTIONAL, zorder=4)
        ax.scatter(row.fold, yi, s=32, color=style.FOLDING, zorder=4)
        ax.scatter(row.esm2, yi, s=26, marker="D", color=style.LANGUAGE_MODEL, zorder=5)
    ax.axvline(0, color=style.MUTED, linewidth=0.8, zorder=1)
    ax.set_yticks(y)
    ax.set_yticklabels(frame.protein)
    ax.set_xlim(-0.33, 0.62)
    ax.set_xlabel(
        "Preference for the folding question over the functional one\n"
        "a single score has one mark per protein; a decomposition has two"
    )
    ax.set_title("One score cannot answer\nthe two questions differently", loc="left")
    style.frame(ax)


def _published_single_scores() -> list[tuple[str, float]]:
    """AlphaMissense on the same KRAS substitutions, if the extract is on disk.

    The scores come from AlphaMissense's own release rather than from our lake, so the comparison can be
    redone from public files; when the extract is absent the panel simply omits that row rather than
    quoting a number nothing here can reproduce.
    """
    path = Path("data/alphamissense/kras_scores.parquet")
    if not path.exists():
        return []
    scores = pd.read_parquet(path)
    table = pd.read_parquet(OUT / f"kras_predictions_{MODEL}.parquet").merge(
        scores, on=["position", "ref_aa", "alt_aa"], how="inner"
    )
    out = []
    for column, name in [("am_pathogenicity", "AlphaMissense")]:
        if column not in table:
            continue
        folding = table.dropna(subset=["folding", column])
        # AlphaMissense is positive = damaging, so it is negated to match "positive = favourable".
        rho_fold = stats.spearmanr(-folding.folding, -folding[column]).statistic
        binding = [
            stats.spearmanr(-g[c], -g[column]).statistic
            for c, _ in MEASUREMENTS[1:]
            for g in [table.dropna(subset=[c, column])]
        ]
        out.append((name, rho_fold - float(np.median(binding))))
    return out


def panel_calibration(ax) -> dict:
    """Predicted against measured, in kcal/mol, where both exist on a protein nothing was trained on.

    Every other panel reports a correlation. This one shows the values, because a model that reports
    kcal/mol invites the question of whether they are the right kcal/mol -- and the answer here is that
    the ordering transfers while the absolute scale does not.
    """
    table = pd.read_parquet(OUT / f"kras_predictions_{MODEL}.parquet").dropna(subset=["folding"])
    measured = -table.folding.to_numpy()  # the experiment reports positive = destabilising
    predicted = table.predicted_fold.to_numpy()
    fit = stats.linregress(measured, predicted)
    ax.hexbin(measured, predicted, gridsize=42, cmap="Blues", mincnt=1, linewidths=0)
    limits = (-3.2, 1.6)
    ax.plot(limits, limits, color=style.MUTED, linewidth=1, linestyle="--")
    ax.plot(
        np.array(limits),
        fit.intercept + fit.slope * np.array(limits),
        color=style.FOLDING,
        linewidth=1.4,
    )
    ax.set_xlim(*limits)
    ax.set_ylim(*limits)
    ax.set_xlabel("measured folding ΔΔG (kcal/mol, positive = favourable)")
    ax.set_ylabel("predicted folding energy")
    ax.set_title("Predicted against measured,\non a protein never trained on", loc="left")
    ax.text(
        0.04,
        0.95,
        f"slope {fit.slope:.2f}, intercept {fit.intercept:+.2f}\n"
        f"Pearson r = {fit.rvalue:.2f}, RMSE to the diagonal "
        f"{np.sqrt(((predicted - measured) ** 2).mean()):.2f}",
        transform=ax.transAxes,
        fontsize=7,
        color=style.INK,
        va="top",
    )
    style.frame(ax, grid_axis="both")
    return {
        "slope": float(fit.slope),
        "intercept": float(fit.intercept),
        "rmse": float(np.sqrt(((predicted - measured) ** 2).mean())),
    }


def main() -> None:
    style.use()
    rows = kras_rows()
    fig = plt.figure(figsize=(style.DOUBLE_COLUMN, 5.6))
    grid = fig.add_gridspec(2, 2, height_ratios=[1.3, 1.0], hspace=1.05, wspace=0.62)
    ax_a = fig.add_subplot(grid[0, 0])
    ax_b = fig.add_subplot(grid[0, 1])
    ax_c = fig.add_subplot(grid[1, 0])
    ax_d = fig.add_subplot(grid[1, 1])
    panel_kras(ax_a, rows)
    panel_proteins(ax_b)
    panel_one_score(ax_c, rows)
    calibration = panel_calibration(ax_d)
    print(calibration)
    for ax, letter, dx in [(ax_a, "a", -0.42), (ax_b, "b", -0.30), (ax_c, "c", -0.42), (ax_d, "d", -0.26)]:
        style.panel_label(ax, letter, dx=dx)
    # One legend for the whole figure: the two panels above use the same three roles.
    handles = [
        plt.Line2D([], [], marker="o", linestyle="", color=style.FOLDING, label="folding energy"),
        plt.Line2D([], [], marker="o", linestyle="", color=style.FUNCTIONAL, label="functional energy"),
        plt.Line2D(
            [],
            [],
            marker="o",
            linestyle="",
            color=style.NEUTRAL,
            label="whichever of the two should not win",
        ),
        plt.Line2D([], [], marker="D", linestyle="", color=style.LANGUAGE_MODEL, label="ESM-2 log-odds"),
    ]
    fig.legend(
        handles=handles, frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(0.5, 0.45), fontsize=7
    )
    path = style.save(fig, "fig_held_out")
    print(rows.round(3).to_string(index=False))
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
