"""The functional energy's other bottleneck: how few proteins carry an activity measurement at all.

Paired proteins decide whether the two energies can be told apart. They are not what decides how
accurately the functional energy predicts activity, and the chapter's own error analysis says so: what
limits that is how few proteins carry an activity assay. Fourteen do, after the survey. ProteinGym holds
seventeen activity and binding assays on fourteen more, none of them a test protein, none homologous to
one (re-checked by `pg_leak_check.py`).

These proteins have no abundance assay, so they cannot help the decomposition be identifiable -- their
wild-type folding stability is a free parameter fitted from activity alone, which is the limitation to
state. With the folding energy pinned, their activity rows are read by the functional energy, which is
exactly the half that needs them.

Model C is model B plus those assays. Same architecture, same settings, same three seeds, same
evaluation code, same held-out proteins.

Writes data/mavedb_paired/model_comparison_pg.parquet, and the KRAS and paired-test tables for C.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parents[3] / "src"))
sys.path.insert(0, str(Path(__file__).parent))

from paired_train import (  # noqa: E402
    OUT,
    SEEDS,
    evaluate_kras,
    evaluate_paired_test,
    rho,
    training_frame,
)

from qafi_core import energy  # noqa: E402

PG = Path("data/proteingym")


def with_proteingym(
    rows: pd.DataFrame, vectors: np.ndarray, titles: dict
) -> tuple[pd.DataFrame, np.ndarray, list[str]]:
    """Append ProteinGym's activity and binding assays as measurement rows the readout can use."""
    features = pd.read_parquet(PG / "functional_features.parquet")
    pg_vectors = np.load(PG / "functional_vectors.npy")
    selection = features.groupby("dataset_id").selection_type.first().to_dict()
    kinds = {d: energy.readout_kind("proteingym", None, s) for d, s in selection.items()}
    keep = [d for d, k in kinds.items() if k == energy.ACTIVITY]
    features = features[features.dataset_id.isin(keep)].reset_index(drop=True)
    print(
        f"ProteinGym: {len(features):,} rows, {features.dataset_id.nunique()} assays, "
        f"{features.uniprot_id.nunique()} proteins"
    )

    offset = len(vectors)
    added = pd.DataFrame(
        {
            "protein": features.uniprot_id.values,
            "dataset": features.dataset_id.values,
            "kind": energy.ACTIVITY,
            "label": features.label.values,
            "row": features.row.values + offset,
            "mut_aa": features.alt_aa.values,
            **{f: features[f].values for f in energy.FEATURES},
        }
    )
    combined = pd.concat([rows, added], ignore_index=True)
    return combined, np.concatenate([vectors, pg_vectors]), sorted(features.uniprot_id.unique())


def main() -> None:
    rows, vectors, titles, published, added = training_frame()
    rows, vectors, pg_proteins = with_proteingym(rows, vectors, titles)
    paired = published + added
    print(f"\npaired proteins: {len(paired)}; ProteinGym activity proteins: {len(pg_proteins)}")

    readout = rows[(rows.kind == energy.DDG) | rows.protein.isin(paired + pg_proteins)]
    print(
        f"=== model C: readout on {readout.protein.nunique()} proteins, {len(readout):,} rows "
        f"({', '.join(f'{k} {v:,}' for k, v in readout.kind.value_counts().items())})"
    )
    started = time.time()
    models = [energy.fit(readout, vectors, energy.FEATURES, seed=s) for s in SEEDS]
    print(f"  fitted {len(SEEDS)} seeds in {(time.time() - started) / 60:.1f} min")
    energy.save(OUT / "energy_models_C.pt", models)

    kras = evaluate_kras("C", models)
    print(kras.round(3).to_string(index=False))
    paired_test = evaluate_paired_test("C", models, titles)
    print(paired_test.round(3).to_string(index=False))

    table = pd.read_parquet(OUT / "kras_predictions_C.parquet")
    summary = pd.DataFrame(
        [
            {
                "model": "C",
                "proteins": readout.protein.nunique(),
                "energies_correlation_kras": rho(table.predicted_fold, table.predicted_func),
                "right_energy_wins_min": float(kras.right_energy_wins.min()),
                "significant_of_seven": int((kras.p_one_sided < 0.05).sum()),
                "folding_accuracy": float(kras.loc[kras.test == "folding", "fold_energy"].iloc[0]),
                "binding_accuracy": float(kras[kras.test != "folding"].func_energy.median()),
                "esm2_binding": float(kras[kras.test != "folding"].esm2.median()),
            }
        ]
    )
    print("\n=== model C ===")
    print(summary.round(3).to_string(index=False))
    kras.to_parquet(OUT / "kras_comparison_pg.parquet", index=False)
    paired_test.to_parquet(OUT / "paired_test_comparison_pg.parquet", index=False)
    summary.to_parquet(OUT / "model_comparison_pg.parquet", index=False)
    print(f"wrote model C's tables to {OUT}")


if __name__ == "__main__":
    main()
