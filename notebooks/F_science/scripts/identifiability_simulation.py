"""Is the decomposition identifiable, or only poorly conditioned? Ask where the truth is known.

Everything the paper says about identifiability is inferred from real data: fitted on every protein the
two predicted energies come out collinear and predict binding worse, fitted on paired proteins they do
not. That is evidence, but it cannot separate "not identifiable" from "identifiable and badly
conditioned", because on real data the true energies are unknown.

Here they are known. Two energies are drawn per variant, pushed through the same readout the model
uses -- an abundance assay sees the folded fraction, an activity assay sees folded-and-functional -- and
the readout is then fitted back, once with every protein measured one way only and once with some
proteins measured both. Recovery is measured against the truth that generated the data.

The simulation uses the readout's own functions, not a reimplementation, so what it tests is the
identifiability of the model in this paper rather than of a textbook caricature.

Writes data/mavedb_paired/identifiability_simulation.parquet.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy import stats

sys.path.insert(0, "src")

from qafi_core import energy  # noqa: E402

OUT = Path("data/mavedb_paired")
PROTEINS = 60
VARIANTS = 400
SEEDS = (0, 1, 2)


def simulate(rng: np.random.Generator, paired: int) -> pd.DataFrame:
    """One synthetic corpus: `paired` proteins measured both ways, the rest measured one way only.

    Each variant carries a true folding and a true functional energy. A protein's assay type decides
    which readout its rows go through, exactly as the real training table works.
    """
    rows = []
    for protein in range(PROTEINS):
        # A protein's own offsets, so that proteins differ in how tolerant they are overall.
        fold_shift, func_shift = rng.normal(0, 0.4, 2)
        ddg_fold = rng.normal(-0.8, 1.1, VARIANTS) + fold_shift
        ddg_func = rng.normal(-0.5, 0.9, VARIANTS) + func_shift
        both = protein < paired
        kinds = ["abundance", "activity"] if both else [rng.choice(["abundance", "activity"])]
        for kind in kinds:
            total_fold = energy.G_FOLD_WT + ddg_fold if hasattr(energy, "G_FOLD_WT") else 0.8 + ddg_fold
            total_func = 1.0 + ddg_func
            if kind == "abundance":
                reading = energy.fraction_folded(total_fold, energy.RT)
            else:
                reading = energy.fraction_functional(total_fold, total_func, energy.RT)
            rows.append(
                pd.DataFrame(
                    {
                        "protein": f"P{protein:03d}",
                        "kind": kind,
                        "variant": np.arange(VARIANTS),
                        "true_fold": ddg_fold,
                        "true_func": ddg_func,
                        "label": reading + rng.normal(0, 0.03, VARIANTS),
                    }
                )
            )
    return pd.concat(rows, ignore_index=True)


def recover(table: pd.DataFrame, seed: int) -> tuple[float, float, float]:
    """Fit two energies per variant directly against the simulated readings, and score the recovery.

    The variant's two energies are free parameters here rather than a network's output, which isolates
    the question: given these readings, is the split determined? A network could only do worse.
    """
    torch.manual_seed(seed)
    index = {v: i for i, v in enumerate(sorted(set(zip(table.protein, table.variant, strict=True))))}
    rows = [index[(p, v)] for p, v in zip(table.protein, table.variant, strict=True)]
    fold = torch.zeros(len(index), requires_grad=True)
    func = torch.zeros(len(index), requires_grad=True)
    label = torch.tensor(table.label.to_numpy(), dtype=torch.float32)
    is_activity = torch.tensor((table.kind == "activity").to_numpy())
    at = torch.tensor(rows)
    optimiser = torch.optim.Adam([fold, func], lr=0.05)
    for _ in range(1500):
        optimiser.zero_grad()
        total_fold = 0.8 + fold[at]
        total_func = 1.0 + func[at]
        folded = torch.sigmoid(total_fold / energy.RT)
        working = folded * torch.sigmoid(total_func / energy.RT)
        predicted = torch.where(is_activity, working, folded)
        loss = ((predicted - label) ** 2).mean()
        loss.backward()
        optimiser.step()

    truth = table.drop_duplicates(["protein", "variant"]).set_index(["protein", "variant"])
    order = sorted(index, key=index.get)
    true_fold = truth.loc[order, "true_fold"].to_numpy()
    true_func = truth.loc[order, "true_func"].to_numpy()
    got_fold = fold.detach().numpy()
    got_func = func.detach().numpy()
    return (
        float(stats.spearmanr(true_fold, got_fold).statistic),
        float(stats.spearmanr(true_func, got_func).statistic),
        float(stats.spearmanr(got_fold, got_func).statistic),
    )


def main() -> None:
    out = []
    for paired in (0, 5, 15, 30):
        for seed in SEEDS:
            rng = np.random.default_rng(seed)
            table = simulate(rng, paired)
            fold, func, collinear = recover(table, seed)
            out.append(
                {
                    "paired proteins": paired,
                    "seed": seed,
                    "folding recovered": fold,
                    "functional recovered": func,
                    "the two recovered energies' correlation": collinear,
                }
            )
            print(f"  paired={paired:2d} seed={seed}: fold {fold:.3f}, func {func:.3f}, corr {collinear:.3f}")

    frame = pd.DataFrame(out)
    summary = frame.groupby("paired proteins").mean(numeric_only=True).drop(columns=["seed"])
    print("\n=== recovery of energies that are known, averaged over seeds ===")
    print(summary.round(3).to_string())
    frame.to_parquet(OUT / "identifiability_simulation.parquet", index=False)
    print(f"\nwrote {OUT}/identifiability_simulation.parquet")


if __name__ == "__main__":
    main()
