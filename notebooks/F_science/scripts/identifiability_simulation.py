"""Does paired data help a model predict both energies for a protein it has never measured?

That is the claim the paper makes, and on real data it cannot be checked, because the true energies are
unknown. In a simulation they are known. An earlier version of this script fitted two free parameters
per variant with nothing shared between proteins, and reported a recovery curve that rose with the
number of paired proteins -- but that curve was arithmetic: a variant measured twice is exactly
identified and a variant measured once is not, so changing how many proteins are paired only changes
the mixture. Split by whether the variant itself was paired, the unpaired ones did not improve at all.

A shared predictor is what the paper actually relies on. Each variant has features; one network maps
features to two energies; the readout decides which energy each assay sees. Paired proteins can then
inform unpaired ones through the weights, which is the mechanism the method claims. So the question
becomes measurable: fit on training proteins of which some fraction are paired, and score the recovery
of both energies on *held-out* proteins that the fit never saw at all -- the real setting.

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
TRAIN_PROTEINS = 60
TEST_PROTEINS = 20
VARIANTS = 300
FEATURES = 12
SEEDS = (0, 1, 2)
G_FOLD_WT, G_FUNC_WT = 0.8, 1.0


def world(rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """One ground truth: features, and the two energies they determine.

    The two maps share some directions and differ in others, which is the situation the decomposition
    is for -- if they were unrelated the problem would be easy, and if identical there would be nothing
    to separate.
    """
    total = (TRAIN_PROTEINS + TEST_PROTEINS) * VARIANTS
    features = rng.normal(0, 1, (total, FEATURES)).astype(np.float32)
    fold_map = rng.normal(0, 1, FEATURES)
    func_map = 0.5 * fold_map + rng.normal(0, 1, FEATURES)
    ddg_fold = features @ fold_map
    ddg_func = features @ func_map
    scale = lambda x, s: (x - x.mean()) / x.std() * s  # noqa: E731
    return features, scale(ddg_fold, 1.1) - 0.8, scale(ddg_func, 0.9) - 0.5


def readings(ddg_fold, ddg_func, kind: str, rng) -> np.ndarray:
    """What an assay of this kind sees, through the model's own readout, plus measurement noise."""
    total_fold = G_FOLD_WT + ddg_fold
    if kind == "abundance":
        value = energy.fraction_folded(total_fold, energy.RT)
    else:
        value = energy.fraction_functional(total_fold, G_FUNC_WT + ddg_func, energy.RT)
    return value + rng.normal(0, 0.03, len(value))


class Twin(torch.nn.Module):
    """Features to two energies: the shape of the real model, with its two heads."""

    def __init__(self, width: int = 64):
        super().__init__()
        self.body = torch.nn.Sequential(
            torch.nn.Linear(FEATURES, width), torch.nn.GELU(), torch.nn.Linear(width, width), torch.nn.GELU()
        )
        self.fold = torch.nn.Linear(width, 1)
        self.func = torch.nn.Linear(width, 1)

    def forward(self, x):
        hidden = self.body(x)
        return self.fold(hidden).squeeze(-1), self.func(hidden).squeeze(-1)


def run(paired: int, seed: int) -> dict:
    """Fit on the training proteins, score on proteins the fit never saw."""
    rng = np.random.default_rng(seed)
    features, ddg_fold, ddg_func = world(rng)
    protein = np.repeat(np.arange(TRAIN_PROTEINS + TEST_PROTEINS), VARIANTS)
    held_out = protein >= TRAIN_PROTEINS

    rows = []
    for p in range(TRAIN_PROTEINS):
        at = protein == p
        kinds = ["abundance", "activity"] if p < paired else [rng.choice(["abundance", "activity"])]
        for kind in kinds:
            rows.append(
                {
                    "at": np.flatnonzero(at),
                    "kind": kind,
                    "label": readings(ddg_fold[at], ddg_func[at], kind, rng),
                }
            )
    at = np.concatenate([r["at"] for r in rows])
    label = torch.tensor(np.concatenate([r["label"] for r in rows]), dtype=torch.float32)
    is_activity = torch.tensor(np.concatenate([np.full(len(r["at"]), r["kind"] == "activity") for r in rows]))
    x = torch.tensor(features[at])

    torch.manual_seed(seed)
    model = Twin()
    optimiser = torch.optim.AdamW(model.parameters(), lr=3e-3, weight_decay=1e-4)
    for _ in range(600):
        optimiser.zero_grad()
        fold, func = model(x)
        folded = torch.sigmoid((G_FOLD_WT + fold) / energy.RT)
        working = folded * torch.sigmoid((G_FUNC_WT + func) / energy.RT)
        loss = ((torch.where(is_activity, working, folded) - label) ** 2).mean()
        loss.backward()
        optimiser.step()

    model.eval()
    with torch.no_grad():
        fold, func = model(torch.tensor(features[held_out]))
    fold, func = fold.numpy(), func.numpy()
    return {
        "paired proteins": paired,
        "seed": seed,
        "training loss": float(loss.item()),
        "folding recovered": float(stats.spearmanr(ddg_fold[held_out], fold).statistic),
        "functional recovered": float(stats.spearmanr(ddg_func[held_out], func).statistic),
        "the two recovered energies' correlation": float(stats.spearmanr(fold, func).statistic),
        "true correlation": float(stats.spearmanr(ddg_fold[held_out], ddg_func[held_out]).statistic),
    }


REGIMES = {
    # Plenty of data and a map the network can fit: the easy case, where a shared predictor should be
    # able to use one-way proteins alone.
    "well supplied": (60, 300),
    # A twelfth of the rows, which is nearer the real corpus: 9 paired proteins and a few hundred
    # thousand measurements against a 1,280-dimensional representation.
    "sparse": (12, 150),
}


def main() -> None:
    global TRAIN_PROTEINS, VARIANTS
    out = []
    for regime, (proteins, variants) in REGIMES.items():
        TRAIN_PROTEINS, VARIANTS = proteins, variants
        for paired in (0, min(proteins, 30)):
            for seed in SEEDS:
                result = run(paired, seed) | {"regime": regime, "training proteins": proteins}
                out.append(result)
                collinear = result["the two recovered energies' correlation"]
                print(
                    f"  {regime:14s} paired={paired:2d} seed={seed}: "
                    f"fold {result['folding recovered']:.3f}, "
                    f"func {result['functional recovered']:.3f}, corr {collinear:.3f}"
                )

    frame = pd.DataFrame(out)
    summary = frame.groupby(["regime", "paired proteins"]).mean(numeric_only=True)
    print("\n=== recovery on proteins the fit never saw, averaged over seeds ===")
    print(
        summary[["folding recovered", "functional recovered", "the two recovered energies' correlation"]]
        .round(3)
        .to_string()
    )
    frame.to_parquet(OUT / "identifiability_simulation.parquet", index=False)
    print(f"\nwrote {OUT}/identifiability_simulation.parquet")


if __name__ == "__main__":
    main()
