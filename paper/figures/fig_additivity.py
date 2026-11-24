"""Supplementary figure: free energies add, measured fitness does not.

Two panels, one point:

a  The published double-mutant benchmark. Every predictor is scored on the same 22,081 double mutants
   of the 20 held-out domains, and our entry is simply the sum of the two single-substitution energies.
   The row usually quoted as the ceiling, the sum of the *measured* singles, is not a predictor and is
   not on the same rows: only 17,920 of the 22,081 doubles have both components measured. It is drawn as
   a dashed reference line, and our own score on those same 17,920 rows is marked open, so the ceiling is
   never read against a number computed on a different set of rows.
b  Why additivity is a statement about energies and not about readouts. On PSD95 PDZ3, where one library
   was measured both ways, each substitution's two energies are fixed from single mutants alone and the
   double mutants are predicted by adding them. Adding the measured single fitness instead gives a
   negative R2: the assay saturates, so two half-dead mutants cannot be twice as dead.

Run: uv run python -I paper/figures/fig_additivity.py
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

from qafi_core import energy, stability  # noqa: E402

DOUBLES = Path("data/stability/doubles_benchmark.parquet")
DMS = Path("data/dms/results")
OURS = "Ours, additive"
ASSAYS = (("abundance", "Abundance", style.FOLDING), ("binding", "Binding", style.FUNCTIONAL))
METHODS = (
    "energies summed",
    "fitness summed, monotone link",
    "fitness summed, rescaled",
    "fitness summed",
)
# The wild-type energies this inversion needs. They cannot be read off the library -- its scores are on a
# relative scale with no absolute anchor -- so they are assumed, and the result is not flat in them: the
# panel's R2 holds between about 0.4 and 1.2 kcal/mol and falls away above that. The model's own
# parameter initialises at 2.0, where the energy route scores below the fitness route, so the sweep is
# computed and reported rather than the flat window being asserted.
G_FOLD_WT, G_FUNC_WT = 0.8, 1.0
SWEEP = (0.4, 0.8, 1.2, 2.0, 3.0)
COLOUR = {"ours": style.FOLDING, "language model": style.LANGUAGE_MODEL, "published": style.COMPETITOR}


def leaderboard() -> tuple[pd.DataFrame, dict]:
    """Our additive entry from the benchmark table, the published entries, and the ceiling's support.

    Our Spearman is recomputed here from the stored per-double prediction rather than quoted, and the
    ceiling is recomputed on the subset it is actually defined on, together with our score on that same
    subset: the two cannot be compared on different rows.
    """
    table = pd.read_parquet(DOUBLES)
    matched = table.dropna(subset=["measured_additive"])
    support = {
        "rows": len(table),
        "domains": table.domain.nunique(),
        "matched_rows": len(matched),
        "ceiling": stats.spearmanr(matched.ddg, matched.measured_additive).statistic,
        "ours_matched": stats.spearmanr(matched.ddg, matched.ours_additive).statistic,
    }
    rows = [
        {
            "method": OURS,
            "spearman": stats.spearmanr(table.ddg, table.ours_additive).statistic,
            "role": "ours",
            "source": f"{DOUBLES}, ours_additive vs ddg",
        }
    ]
    rows += [
        {
            "method": name,
            "spearman": value,
            "role": "language model" if name.startswith("ESM2") else "published",
            "source": "stability.PUBLISHED_DOUBLE_SCORES (SPURS Supp. Table 4)",
        }
        for name, value in stability.PUBLISHED_DOUBLE_SCORES.items()
    ]
    frame = pd.DataFrame(rows).sort_values("spearman", ascending=False).reset_index(drop=True)
    frame.insert(0, "rank", np.arange(1, len(frame) + 1))
    return frame, support


def panel_leaderboard(ax, frame: pd.DataFrame, support: dict) -> None:
    y = np.arange(len(frame))[::-1]
    for yi, row in zip(y, frame.itertuples(), strict=True):
        colour = COLOUR[row.role]
        ax.plot([0, row.spearman], [yi, yi], color=colour, linewidth=2.4, solid_capstyle="round", zorder=2)
        ax.scatter(row.spearman, yi, s=34, color=colour, zorder=4)
        # The published entries are reported to two decimals; ours is not rounded up to look finer.
        digits = 3 if row.role == "ours" else 2
        ax.text(row.spearman + 0.016, yi, f"{row.spearman:.{digits}f}", fontsize=7, va="center")

    ours_y = int(y[frame.index[frame.role == "ours"][0]])
    ax.scatter(
        support["ours_matched"],
        ours_y,
        s=34,
        facecolor=style.SURFACE,
        edgecolor=style.FOLDING,
        linewidth=1.1,
        zorder=5,
    )
    ax.text(
        support["ours_matched"],
        ours_y - 0.42,
        f"{support['ours_matched']:.3f}",
        fontsize=6.3,
        color=style.FOLDING,
        ha="center",
        va="top",
    )
    # The ceiling is not a predictor and is not on the same rows, so it is a reference line, not a bar.
    ax.axvline(support["ceiling"], color=style.INK, linestyle=(0, (4, 2.5)), linewidth=1.0, zorder=1)
    ax.text(
        support["ceiling"] - 0.012,
        len(frame) - 0.45,
        f"ceiling {support['ceiling']:.3f}",
        fontsize=6.5,
        color=style.INK,
        ha="right",
        va="center",
    )

    ax.set_yticks(y)
    ax.set_yticklabels(frame.method)
    for label, role in zip(ax.get_yticklabels(), frame.role, strict=True):
        if role == "ours":
            label.set_fontweight("bold")
            label.set_color(style.INK)
    ax.set_xlim(0, 0.84)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8])
    ax.set_ylim(-0.7, len(frame) + 0.05)
    ax.set_xlabel(
        "Spearman with the measured double-mutant ΔΔG\n"
        f"every predictor scored on all {support['rows']:,} doubles\n"
        "dashed: the measured singles summed, on only the\n"
        f"{support['matched_rows']:,} with both measured; open mark: ours there"
    )
    ax.set_title(f"Double mutants of {support['domains']} held-out domains", loc="left")
    style.frame(ax)


def psd95() -> dict[str, dict]:
    """The one library measured both ways: single and double mutant fitness, and the dead level.

    Nonsense mutations give the readout of a protein that is gone, which sets the bottom of the assay;
    the last tenth of the sequence is left out of that estimate because a stop there still leaves a
    working protein. This is 14c's step 5 reading the same files it read.
    """
    out = {}
    for kind, _, _ in ASSAYS:
        folder = DMS / kind / "fitness" / f"psd95_pdz3_{kind}"
        singles = pd.read_csv(folder / "fitness_singles.txt", sep=r"\s+")
        doubles = pd.read_csv(folder / "fitness_doubles.txt", sep=r"\s+")
        length = len(pd.read_csv(folder / "fitness_wildtype.txt", sep=r"\s+").aa_seq.iloc[0])
        dead = float(singles[singles.STOP & (singles.Pos < 0.9 * length)].fitness.median())
        singles = (
            singles[~singles.STOP & ~singles.STOP_readthrough]
            .assign(change=lambda t: t.Pos.astype(str) + t.Mut)
            .set_index("change")
        )
        doubles = doubles[~doubles.STOP & ~doubles.STOP_readthrough].assign(
            first=lambda t: t.Pos1.astype(str) + t.Mut1,
            second=lambda t: t.Pos2.astype(str) + t.Mut2,
            fitness=lambda t: t.fitness_uncorr,
        )
        out[kind] = {"singles": singles, "doubles": doubles, "dead": dead}
    return out


def _out_of_fold_monotone(x, y, folds: int = 5, seed: int = 0):
    """Isotonic regression of ``y`` on ``x``, with every point scored by a fit that did not see it.

    Fitted in sample this would be free to bend wherever it helps; out of fold it is a genuine link.
    """
    from sklearn.isotonic import IsotonicRegression
    from sklearn.model_selection import KFold

    predicted = np.empty_like(np.asarray(y, dtype=float))
    for train, test in KFold(folds, shuffle=True, random_state=seed).split(np.asarray(x).reshape(-1, 1)):
        model = IsotonicRegression(out_of_bounds="clip").fit(np.asarray(x)[train], np.asarray(y)[train])
        predicted[test] = model.predict(np.asarray(x)[test])
    return predicted


def additivity_rows() -> pd.DataFrame:
    """Predict every double from its two singles, by adding energies and by adding fitness.

    No double mutant is used to fit anything: each single's two energies come from inverting the readout
    model on the single-mutant fitness, and the double's energies are the two sums.
    """
    rt = energy.RT
    data = psd95()
    shared = data["abundance"]["singles"].index.intersection(data["binding"]["singles"].index)
    observed = {k: data[k]["singles"].loc[shared, "fitness"].to_numpy() for k in data}
    wild_type = {
        "abundance": energy.fraction_folded(G_FOLD_WT, rt),
        "binding": energy.fraction_functional(G_FOLD_WT, G_FUNC_WT, rt),
    }
    # Wild type reads 0 and a protein that is gone reads `dead`, which fixes the readout's scale.
    scale = {k: -data[k]["dead"] / wild_type[k] for k in data}
    share = {k: np.clip((observed[k] - data[k]["dead"]) / scale[k], 1e-4, 1 - 1e-4) for k in data}
    g_fold = rt * np.log(share["abundance"] / (1 - share["abundance"]))
    odds = (1 - share["binding"]) / share["binding"]
    g_func = -rt * np.log(np.clip(odds / (1 + np.exp(-g_fold / rt)), 1e-9, None))
    single = pd.DataFrame({"fold": g_fold - G_FOLD_WT, "func": g_func - G_FUNC_WT}, index=shared)

    rows = []
    for kind in data:
        doubles = data[kind]["doubles"]
        use = doubles[doubles["first"].isin(single.index) & doubles["second"].isin(single.index)]
        first, second = single.loc[use["first"]].to_numpy(), single.loc[use["second"]].to_numpy()
        total_fold = G_FOLD_WT + first[:, 0] + second[:, 0]
        total_func = G_FUNC_WT + first[:, 1] + second[:, 1]
        folded = (
            energy.fraction_folded(total_fold, rt)
            if kind == "abundance"
            else energy.fraction_functional(total_fold, total_func, rt)
        )
        from_energies = data[kind]["dead"] + scale[kind] * folded
        measured = use.fitness.to_numpy()
        fit_first = data[kind]["singles"].loc[use["first"], "fitness"].to_numpy()
        fit_second = data[kind]["singles"].loc[use["second"], "fitness"].to_numpy()
        spread = ((measured - measured.mean()) ** 2).sum()
        # Summing two fitness values roughly doubles their magnitude, so an R2 below zero is partly a
        # unit mismatch rather than a statement about additivity: the energy column goes through a
        # readout anchored on this library's own wild-type and dead levels, and the fitness column
        # through nothing. The fair comparison gives the fitness sum the same courtesy -- one
        # least-squares scale and offset, fitted on these very doubles, which is a handicap in its
        # favour -- and asks whether the energies still win.
        raw_sum = fit_first + fit_second
        design = np.vstack([raw_sum, np.ones_like(raw_sum)]).T
        coefficients, *_ = np.linalg.lstsq(design, measured, rcond=None)
        rescaled = design @ coefficients
        # An affine rescale cannot undo a saturating link, so comparing the energy route against an
        # affinely rescaled fitness sum compares two link functions and calls it a scale. The fair
        # version gives the fitness sum a *monotone* link, fitted out of fold so that no double is
        # scored by a curve that saw it. It changes the answer, which is why it is here.
        monotone = _out_of_fold_monotone(raw_sum, measured)
        for how, guess in [
            ("energies summed", from_energies),
            ("fitness summed", raw_sum),
            ("fitness summed, rescaled", rescaled),
            ("fitness summed, monotone link", monotone),
        ]:
            rows.append(
                {
                    "assay": kind,
                    "how": how,
                    "n": len(use),
                    "pearson": stats.pearsonr(measured, guess).statistic,
                    "spearman": stats.spearmanr(measured, guess).statistic,
                    "r2": 1 - ((measured - guess) ** 2).sum() / spread,
                }
            )
    return pd.DataFrame(rows)


def panel_additivity(ax, rows: pd.DataFrame) -> None:
    x = np.arange(len(METHODS))
    width = 0.34
    for i, (assay, label, colour) in enumerate(ASSAYS):
        mine = rows[rows.assay == assay].set_index("how")
        values = [mine.loc[m, "r2"] for m in METHODS]
        position = x + (i - 0.5) * width
        ax.bar(
            position,
            values,
            width=width * 0.9,
            color=colour,
            zorder=2,
            label=f"{label}, n = {int(mine.n.iloc[0]):,}",
        )
        for xi, value in zip(position, values, strict=True):
            ax.text(
                xi,
                value + (0.018 if value >= 0 else -0.018),
                f"{value:.3f}".replace("-", "\N{MINUS SIGN}"),  # the same minus the tick labels use
                fontsize=6.5,
                ha="center",
                va="bottom" if value >= 0 else "top",
            )
    ax.axhline(0, color=style.MUTED, linewidth=0.8, zorder=3)
    ax.set_xticks(x)
    ax.set_xticklabels(
        [
            "energies\nsummed",
            "fitness,\nmonotone\nlink",
            "fitness,\nscale and\noffset",
            "fitness,\nnothing\nfitted",
        ]
    )
    ax.tick_params(axis="x", labelsize=6.8)
    ax.set_xlim(-0.6, len(METHODS) - 0.4)
    ax.set_ylim(-0.34, 1.12)
    ax.set_yticks([-0.25, 0.0, 0.25, 0.5, 0.75, 1.0])
    ax.set_ylabel("R² on the held-out double mutants")
    ax.set_xlabel(
        "no double mutant is used to fit the energies;\n"
        "each fitness column's link is fitted on these doubles",
        fontsize=7,
    )
    ax.set_title("PSD95 PDZ3: the readout is a good monotone link,\nand so is any monotone link", loc="left")
    style.frame(ax, grid_axis="y")
    ax.legend(frameon=False, loc="upper right", handlelength=1.1, borderaxespad=0.1)


def wild_type_sweep() -> pd.DataFrame:
    """The panel's R2 as a function of the assumed wild-type stability, which is not flat."""
    global G_FOLD_WT
    original = G_FOLD_WT
    rows = []
    for value in SWEEP:
        G_FOLD_WT = value
        table = additivity_rows().set_index(["assay", "how"])
        rows.append(
            {
                "assumed wild-type folding energy": value,
                "abundance, energies summed": float(table.loc[("abundance", "energies summed"), "r2"]),
                "binding, energies summed": float(table.loc[("binding", "energies summed"), "r2"]),
                "abundance, fitness + monotone link": float(
                    table.loc[("abundance", "fitness summed, monotone link"), "r2"]
                ),
                "binding, fitness + monotone link": float(
                    table.loc[("binding", "fitness summed, monotone link"), "r2"]
                ),
            }
        )
    G_FOLD_WT = original
    return pd.DataFrame(rows)


def main() -> None:
    style.use()
    sweep = wild_type_sweep()
    print("\n=== the panel against the wild-type stability it assumes ===")
    print(sweep.round(3).to_string(index=False))
    sweep.to_parquet(Path("data/mavedb_paired/additivity_sweep.parquet"), index=False)
    frame, support = leaderboard()
    rows = additivity_rows()

    fig = plt.figure(figsize=(style.DOUBLE_COLUMN, 4.0))
    grid = fig.add_gridspec(1, 2, width_ratios=[1.45, 1.0], wspace=0.38)
    ax_a = fig.add_subplot(grid[0, 0])
    ax_b = fig.add_subplot(grid[0, 1])
    panel_leaderboard(ax_a, frame, support)
    panel_additivity(ax_b, rows)
    style.panel_label(ax_a, "a", dx=-0.37)
    style.panel_label(ax_b, "b", dx=-0.21)
    path = style.save(fig, "fig_additivity")

    print("panel a: every value drawn, sorted as plotted")
    print(frame.to_string(index=False))
    print(
        f"\npanel a, the dashed reference line and the open mark, from {DOUBLES}:\n"
        f"  all doubles                      {support['rows']:,} rows, {support['domains']} domains\n"
        f"  measured singles summed          {support['ceiling']:.4f} on {support['matched_rows']:,} rows"
        " (both components measured)\n"
        f"  ours on those same rows          {support['ours_matched']:.4f} on {support['matched_rows']:,}"
        " rows\n"
        f"  ours on every row                {frame.loc[frame.role == 'ours', 'spearman'].iloc[0]:.4f}"
        f" on {support['rows']:,} rows\n"
        f"  our rank among the 9 predictors  {int(frame.loc[frame.role == 'ours', 'rank'].iloc[0])}"
        f" of {len(frame)}"
    )
    print(
        f"\npanel b: recomputed here from {DMS}/<assay>/fitness/psd95_pdz3_<assay>/fitness_*.txt,\n"
        f"with qafi_core.energy (RT = {energy.RT}, wild-type folding {G_FOLD_WT} and functional"
        f" {G_FUNC_WT} kcal/mol, as in 14c step 5)"
    )
    print(rows.to_string(index=False))
    # The manuscript's registry reads these rather than a literal typed into a notebook cell, which is
    # where the project's earlier wrong numbers came from.
    artefact = Path("data/mavedb_paired/additivity.parquet")
    rows.to_parquet(artefact, index=False)
    print(f"wrote {path} and {artefact}")


if __name__ == "__main__":
    main()
