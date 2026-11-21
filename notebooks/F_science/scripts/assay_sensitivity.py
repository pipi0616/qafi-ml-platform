"""Does the decomposition survive dropping the assays whose readout is arguable?

Two of the nine paired training proteins are supervised in part by antibody-binding selections -- CCR5
against Ab 2D7 and CXCR4 against Ab 12G5 -- and a conformation-dependent antibody reports whether the
receptor is folded and at the surface as much as whether it works. The survey excluded the insulin
receptor's equivalent assays for exactly that reason, so keeping these two is an inconsistency whether
or not it matters. Both proteins stay paired without them: CCR5 through HIV gp120-CD4 binding and CXCR4
through CXCL12 binding, which are ligand assays.

A second, milder case is SOD1, whose activity map is a restrictive-temperature growth selection and so
reports thermostability alongside catalysis.

This refits the readout without each group and re-runs the held-out exam, so the paper can say what the
choice is worth rather than defending it.

Writes data/mavedb_paired/assay_sensitivity.parquet.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, "src")
sys.path.insert(0, str(Path(__file__).parent))

from paired_train import OUT, SEEDS, evaluate_kras, evaluate_paired_test, rho, training_frame  # noqa: E402
from qafi_core import energy  # noqa: E402

ARGUABLE = {
    "antibody binding assays dropped": [
        "urn:mavedb:00000047-b-1",  # CCR5 Ab 2D7
        "urn:mavedb:00000048-c-1",  # CXCR4 Ab 12G5
    ],
    "antibody and temperature-selection assays dropped": [
        "urn:mavedb:00000047-b-1",
        "urn:mavedb:00000048-c-1",
        "urn:mavedb:00001217-a-4",  # SOD1 activity map, restrictive-temperature growth
    ],
}


def main() -> None:
    rows, vectors, titles, published, added = training_frame()
    out = []
    for name, dropped in {"as published": [], **ARGUABLE}.items():
        keep = rows[~rows.dataset.isin(dropped)]
        readout = keep[(keep.kind == energy.DDG) | keep.protein.isin(published)]
        print(
            f"\n=== {name}: {readout.protein.nunique()} proteins, {len(readout):,} rows "
            f"({', '.join(f'{k} {v:,}' for k, v in readout.kind.value_counts().items())})"
        )
        models = [energy.fit(readout, vectors, energy.FEATURES, seed=s) for s in SEEDS]
        energy.save(OUT / f"energy_models_sens_{len(dropped)}.pt", models)
        kras = evaluate_kras(f"sens_{len(dropped)}", models)
        paired = evaluate_paired_test(f"sens_{len(dropped)}", models, titles)
        binding = kras[kras.test != "folding"]
        functional = paired[paired.test.str.startswith("activity")]
        table = pd.read_parquet(OUT / f"kras_predictions_sens_{len(dropped)}.parquet")
        out.append(
            {
                "configuration": name,
                "datasets dropped": len(dropped),
                "folding accuracy": float(kras.loc[kras.test == "folding", "fold_energy"].iloc[0]),
                "binding accuracy": float(binding.func_energy.median()),
                "significant of seven": int((kras.p_one_sided < 0.05).sum()),
                "energies correlation": rho(table.predicted_fold, table.predicted_func),
                "functional axis holds": int((functional.p_one_sided < 0.05).sum()),
                "functional axis tested": len(functional),
            }
        )
        print(pd.DataFrame(out[-1:]).round(3).to_string(index=False))

    result = pd.DataFrame(out)
    print("\n=== what the arguable assays are worth ===")
    print(result.round(3).to_string(index=False))
    result.to_parquet(OUT / "assay_sensitivity.parquet", index=False)
    print(f"\nwrote {OUT}/assay_sensitivity.parquet")


if __name__ == "__main__":
    main()
