"""The other two-energy method, on every held-out protein where both methods have an answer.

Galpern et al. publish precomputed energies for 80 cancer genes: a folding energy and a "dark" energy
meant to carry everything evolution pays for that folding does not. An earlier comparison ran on KRAS
alone, where their folding axis beat ours (0.416 against 0.368) and their dark energy did not track
binding at all. One protein is not a benchmark, so this runs every overlap there is.

Four more of their genes are locked test proteins of ours with measurements attached: EP300 and PBRM1
with abundance assays, which test the folding axis, and TP53 and SPOP with activity assays, which test
the functional one. Their sign convention is the opposite of ours, so their energies are negated to
"higher is more favourable"; the KRAS row, whose answer is known from the earlier comparison, is printed
first as a check that the alignment is right.

A caveat this script cannot remove: without an abundance assay on the same protein, an activity
measurement sees folding and function together, so TP53 and SPOP compare accuracy, not separation.

Reads the model saved by paired_train.py. Writes data/mavedb_paired/galpern_comparison.parquet.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).parents[3] / "src"))
# Isolated mode keeps the script's own folder off the path, and the KRAS table lives next door.
sys.path.insert(0, str(Path(__file__).parent))

from qafi_core import energy  # noqa: E402

OUT = Path("data/mavedb_paired")
MODELS = Path("data/models")
KRAS = Path("data/kras")
GALPERN = Path("data/galpern")
# Their genes that are locked test proteins of ours, and what their assays read.
OVERLAP = {
    "Q09472": ("EP300", "abundance"),
    "Q86U86": ("PBRM1", "abundance"),
    "P04637": ("TP53", "activity"),
    "O43791": ("SPOP", "activity"),
}


def rho(a, b) -> float:
    return float(stats.spearmanr(a, b).statistic)


def their_energies() -> pd.DataFrame:
    table = pd.read_csv(
        GALPERN / "predictions.csv.gz",
        usecols=["uniprot", "position", "wt_aa", "mut_aa", "de_fold", "de_dark"],
    )
    # Ours are positive = favourable; theirs are positive = costly.
    # Their second term is a residual of an evolutionary score after a physical folding term is taken
    # out, and is not meant to be read alone -- it correlates negatively with measured folding. Their
    # *combined* prediction is the fair thing to put beside our functional energy on an activity assay,
    # since an activity assay sees folding and function together, so it is carried too.
    return table.assign(
        their_fold=-table.de_fold,
        their_dark=-table.de_dark,
        their_total=-(table.de_fold + table.de_dark),
    ).drop(columns=["de_fold", "de_dark"])


def check_on_kras(theirs: pd.DataFrame, models) -> pd.DataFrame:
    """KRAS, whose measured energies are known, as a check that the sign alignment is right."""
    from paired_train import kras_table

    table = kras_table()
    vectors = np.load(KRAS / "kras_vectors.npy").astype(np.float32)
    fold, func = zip(
        *(energy.energies(m, s, table, vectors, energy.FEATURES) for m, s, _ in models), strict=True
    )
    table = table.assign(predicted_fold=np.mean(fold, axis=0), predicted_func=np.mean(func, axis=0))
    mine = table.merge(
        theirs[theirs.uniprot == "P01116"],
        left_on=["position", "ref_aa", "alt_aa"],
        right_on=["position", "wt_aa", "mut_aa"],
    )
    out = []
    for column in [c for c in table.columns if c == "folding" or c.startswith("binding_")]:
        g = mine.dropna(subset=[column])
        g = g.assign(measured=-g[column])
        out.append(
            {
                "protein": "KRAS",
                "reads": "folding" if column == "folding" else "binding",
                "measurement": column,
                "variants": len(g),
                "our_fold": rho(g.measured, g.predicted_fold),
                "our_func": rho(g.measured, g.predicted_func),
                "their_fold": rho(g.measured, g.their_fold),
                "their_dark": rho(g.measured, g.their_dark),
                "their_total": rho(g.measured, g.their_total),
                "esm2": rho(g.measured, g.esm_delta),
            }
        )
    return pd.DataFrame(out)


def main() -> None:
    which = sys.argv[1] if len(sys.argv) > 1 else "14"
    models = energy.load(OUT / f"energy_models_{which}.pt")
    if models is None:
        raise SystemExit(f"no cached models at {OUT}/energy_models_{which}.pt")
    print(f"scoring with model {which} ({len(models)} seeds)")

    theirs = their_energies()
    kras = check_on_kras(theirs, models)
    print("\nKRAS, the known case (their folding axis beat ours here):")
    print(kras.round(3).to_string(index=False))

    test = pd.read_parquet(MODELS / "test_variants.parquet")
    index = pd.read_parquet(MODELS / "test_embeddings.parquet")
    vectors = np.asarray(np.load(MODELS / "test_embeddings.npy", mmap_mode="r"))
    titles = pd.read_parquet(MODELS / "dataset_titles.parquet").set_index("dataset_id").title.to_dict()

    wanted = test[test.uniprot_id.isin(OVERLAP)].reset_index(drop=True)
    rows, matrix = energy.stack(
        pd.DataFrame(columns=["domain", "position", "wt_aa", "mut_aa", "ddg", "row", *energy.FEATURES]),
        vectors[:0],
        wanted,
        index,
        vectors,
        titles,
    )
    # The empty stability frame carries object dtypes, which survive the concatenation.
    rows["row"] = rows.row.astype(int)
    fold, func = zip(
        *(energy.energies(m, s, rows, matrix, energy.FEATURES) for m, s, _ in models), strict=True
    )
    wanted = wanted.assign(predicted_fold=np.mean(fold, axis=0), predicted_func=np.mean(func, axis=0))

    out = []
    for accession, (gene, reads) in OVERLAP.items():
        mine = wanted[wanted.uniprot_id == accession].merge(
            theirs[theirs.uniprot == accession],
            left_on=["uniprot_position", "ref_aa", "alt_aa"],
            right_on=["position", "wt_aa", "mut_aa"],
        )
        for dataset, g in mine.groupby("dataset_id"):
            if len(g) < 100:
                continue
            out.append(
                {
                    "protein": gene,
                    "reads": reads,
                    "measurement": titles.get(dataset) or f"{gene} domainome abundance",
                    "variants": len(g),
                    "our_fold": rho(g.label, g.predicted_fold),
                    "our_func": rho(g.label, g.predicted_func),
                    "their_fold": rho(g.label, g.their_fold),
                    "their_dark": rho(g.label, g.their_dark),
                    "their_total": rho(g.label, g.their_total),
                    "esm2": rho(g.label, g.esm_delta),
                }
            )
    table = pd.concat([kras, pd.DataFrame(out)], ignore_index=True)
    print("\nevery overlap, Spearman against the measurement (higher is better, signs aligned):")
    print(table.round(3).to_string(index=False))

    print("\nthe folding axis, on measurements that see folding alone:")
    # KRAS's measured folding free energy belongs here beside the two abundance assays: all three see
    # folding and nothing else, and leaving the one we lose out of the summary would be flattering.
    folding = table[table.reads.isin(["abundance", "folding"])]
    if len(folding):
        print(
            f"  ours {folding.our_fold.median():.3f} vs theirs {folding.their_fold.median():.3f} "
            f"(median over {len(folding)} measurements; "
            f"we win {int((folding.our_fold > folding.their_fold).sum())} of {len(folding)})"
        )
    print("the functional axis, on assays that read activity or binding:")
    activity = table[table.reads.isin(["activity", "binding"])]
    print(
        f"  our functional energy {activity.our_func.median():.3f} vs their dark energy "
        f"{activity.their_dark.median():.3f} (median over {len(activity)} assays; "
        f"we win {int((activity.our_func > activity.their_dark).sum())} of {len(activity)})"
    )
    print(
        f"  against their combined prediction instead: ours {activity.our_func.median():.3f} vs "
        f"{activity.their_total.median():.3f} (we win "
        f"{int((activity.our_func > activity.their_total).sum())} of {len(activity)})"
    )

    table.insert(0, "model", which)
    table.to_parquet(OUT / f"galpern_comparison_{which}.parquet", index=False)
    print(f"\nwrote {OUT}/galpern_comparison_{which}.parquet")


if __name__ == "__main__":
    main()
