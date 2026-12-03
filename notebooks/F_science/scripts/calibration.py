"""How many measured variants it takes to put a new protein's energies on its own kcal/mol scale.

The paper's own account of its weakest point is that the ordering transfers to a new protein and the
absolute scale does not: on held-out KRAS the predicted folding energy sits 0.89 kcal/mol off the
diagonal where the best constant sits 0.55, so the units are the training set's units. The Discussion
names the fix and declines to do it -- "a per-protein calibration against a handful of measured variants
would make the absolute numbers usable". This script does it, and asks the question that decides whether
the physical scale is worth anything: a free language-model score can be calibrated against the same
handful, so does starting from kcal/mol need fewer measurements than starting from an arbitrary score?

The asymmetry is the whole point. A prediction already in kcal/mol admits a one-parameter correction --
an offset -- because its slope is already meant to be one. An arbitrary score admits no such thing: it
needs a slope and an offset before it is in kcal/mol at all, so it cannot be calibrated from a single
measurement, and from two it is fitted on two points. If the two converge at large k and separate at
small k, the physical scale buys measurements rather than accuracy, which is a claim an experimentalist
can act on.

Protocol. Draw k distinct *positions*, take one measured variant at each, fit on those k, and score the
RMSE on the variants of every position not drawn. Holding out the position and not merely the variant
matters because substitutions at one position share a structural environment, and a calibration fitted
at a position would otherwise be scored partly on itself. Repeated over draws, so the answer is a
distribution and not one lucky split.

Run:

    uv run python -I notebooks/F_science/scripts/calibration.py            # KRAS, seven energies
    uv run python -I notebooks/F_science/scripts/calibration.py --draws 50 # a quick look

Writes data/mavedb_paired/calibration.parquet, one row per (measurement, method, k).
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

PAIRED = Path("data/mavedb_paired")
MEASUREMENTS = (
    "folding",
    "binding_RAF1",
    "binding_SOS1",
    "binding_PIK3CG",
    "binding_RALGDS",
    "binding_DARPinK55",
    "binding_DARPinK27",
)
# The experiment reports positive = destabilising and we report positive = stabilising, so every
# measured column is negated to match the predictions, exactly as the held-out exam does.
SIZES = (1, 2, 3, 5, 10, 20, 50)


def rmse(predicted: np.ndarray, measured: np.ndarray) -> float:
    return float(np.sqrt(np.mean((predicted - measured) ** 2)))


def shift(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """The one-parameter calibration: keep the slope at one, move the offset.

    Available only to a prediction that is already in kcal/mol, and the only calibration a single
    measurement supports.
    """
    return float(np.mean(y - x)), 1.0


def affine(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """The two-parameter calibration: offset and slope, least squares.

    What an arbitrary score needs before it is in kcal/mol. Two points determine it exactly, which is
    why its small-sample behaviour is the interesting part rather than a technicality.
    """
    design = np.column_stack([np.ones_like(x), x])
    coefficients, *_ = np.linalg.lstsq(design, y, rcond=None)
    return float(coefficients[0]), float(coefficients[1])


# Each method is (name, the column it calibrates, the fit, the smallest k it can be fitted from).
# "no calibration" is the published number: the prediction read straight off as kcal/mol.
METHODS = (
    ("ours, read as kcal/mol", "predicted", None, 0),
    ("ours, offset from k", "predicted", shift, 1),
    ("ours, offset and slope from k", "predicted", affine, 2),
    ("ESM-2 log-odds, offset and slope from k", "esm_delta", affine, 2),
    ("burial x ESM-2 log-odds, offset and slope from k", "rsalor", affine, 2),
    ("best constant from k", None, None, 1),
)


def draw(rng, positions: np.ndarray, k: int) -> np.ndarray:
    return rng.choice(positions, size=k, replace=False)


def one_measurement(table: pd.DataFrame, column: str, predicted: str, draws: int, seed: int) -> list[dict]:
    """Every method at every k on one measured energy, over repeated position draws."""
    rows = table.dropna(subset=[column]).assign(measured=-table[column], predicted=table[predicted])
    positions = rows.position.unique()
    out = []

    # The ceiling: the best affine map this predictor could reach, fitted on every row at once. It is
    # not achievable from k measurements and is here to say how much of what is left is calibration and
    # how much is ordering.
    for name, column_name, fit, _ in METHODS:
        if column_name is None or fit is not affine:
            continue
        offset, slope = affine(rows[column_name].to_numpy(), rows.measured.to_numpy())
        out.append(
            {
                "measurement": column,
                "method": name.replace("offset and slope from k", "offset and slope from every row"),
                "k": -1,
                "draws": 1,
                "median": rmse(offset + slope * rows[column_name].to_numpy(), rows.measured.to_numpy()),
                "lower": np.nan,
                "upper": np.nan,
                "worst_tenth": np.nan,
                "beats_best_constant": np.nan,
                # What is wrong with the uncalibrated scale, which decides whether an offset can fix it.
                # A slope far from one says the predictions are spread wider or narrower than the
                # measurements, and no offset corrects a spread.
                "all_rows_slope": slope,
                "all_rows_offset": offset,
                "spread_ratio": float(rows[column_name].std() / rows.measured.std()),
            }
        )

    for k in SIZES:
        if k >= len(positions):
            continue
        rng = np.random.default_rng(seed + k)
        picked = [draw(rng, positions, k) for _ in range(draws)]
        # One variant per drawn position, so a position contributes a single measurement and not twenty.
        scores: dict[str, list[float]] = {name: [] for name, *_ in METHODS}
        for chosen in picked:
            held = rows[~rows.position.isin(chosen)]
            calibration = (
                rows[rows.position.isin(chosen)]
                .groupby("position", sort=False)
                .sample(n=1, random_state=int(rng.integers(1 << 31)))
            )
            y = calibration.measured.to_numpy()
            for name, column_name, fit, least in METHODS:
                if k < least:
                    continue
                if column_name is None:
                    scores[name].append(rmse(np.full(len(held), y.mean()), held.measured.to_numpy()))
                elif fit is None:
                    scores[name].append(rmse(held[column_name].to_numpy(), held.measured.to_numpy()))
                else:
                    offset, slope = fit(calibration[column_name].to_numpy(), y)
                    scores[name].append(
                        rmse(offset + slope * held[column_name].to_numpy(), held.measured.to_numpy())
                    )

        constant = np.asarray(scores["best constant from k"])
        for name, *_ in METHODS:
            got = np.asarray(scores[name])
            if not len(got):
                continue
            out.append(
                {
                    "measurement": column,
                    "method": name,
                    "k": k,
                    "draws": len(got),
                    "median": float(np.median(got)),
                    "lower": float(np.percentile(got, 25)),
                    "upper": float(np.percentile(got, 75)),
                    # A two-parameter fit on two points can land anywhere, and the tail is the honest
                    # way to say so rather than a median that hides it.
                    "worst_tenth": float(np.percentile(got, 90)),
                    "beats_best_constant": float(np.mean(got < constant)) if len(constant) else np.nan,
                }
            )
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--arm", default="9", help="which cached readout's predictions to calibrate")
    parser.add_argument("--draws", type=int, default=400)
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    table = pd.read_parquet(PAIRED / f"kras_predictions_{args.arm}.parquet")
    print(f"KRAS, {len(table):,} variants at {table.position.nunique()} positions, {args.draws} draws")

    rows = []
    for column in MEASUREMENTS:
        predicted = "predicted_fold" if column == "folding" else "predicted_func"
        rows += one_measurement(table, column, predicted, args.draws, args.seed)
    out = pd.DataFrame(rows)
    out.to_parquet(PAIRED / "calibration.parquet", index=False)

    wide = out[out.k > 0].pivot_table(index=["measurement", "method"], columns="k", values="median").round(3)
    print("\nRMSE in kcal/mol, median over draws, by how many measured variants the calibration saw\n")
    print(wide.to_string())
    ceiling = out[out.k == -1][["measurement", "method", "median", "all_rows_slope", "spread_ratio"]].round(3)
    print(f"\nthe ceiling, fitted on every row at once\n{ceiling.to_string(index=False)}")
    print(f"\n{len(out)} rows -> {PAIRED / 'calibration.parquet'}")


if __name__ == "__main__":
    main()
