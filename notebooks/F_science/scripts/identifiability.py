"""Why the readout is fitted on paired proteins, measured rather than asserted.

The claim the method rests on is that the two energies are not identifiable from assays that see only
their product. It has been stated with one number -- the two predicted energies come out 0.82 correlated
-- that no artefact in the repository reproduced. This script reproduces it, and the two standard
remedies that do not work, under the same settings and seeds as everything else:

  all proteins          the readout learns from every protein, paired or not
  all + L1              an L1 penalty on the functional energy, the obvious way to make it sparse
  all, folding free     activity rows allowed to move the folding energy (MoCHI's two-step fit undone)
  paired proteins only  what the method does

Each is scored on KRAS, which no configuration ever sees: how correlated the two predicted energies are
with each other (lower is better separated), and whether each tracks the measurement it should.

Writes data/mavedb_paired/identifiability.parquet.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, "src")
sys.path.insert(0, str(Path(__file__).parent))

from paired_train import OUT, SEEDS, kras_table, training_frame  # noqa: E402

from qafi_core import energy  # noqa: E402


def rho(a, b) -> float:
    return float(stats.spearmanr(a, b).statistic)


def existing() -> pd.DataFrame:
    path = OUT / "identifiability.parquet"
    return pd.read_parquet(path) if path.exists() else pd.DataFrame()


def main() -> None:
    # One configuration per invocation when a name is given. Each fit is minutes long and the setup
    # dominates nothing, but a single process that runs them all has been killed twice mid-way; doing
    # them one at a time means a kill costs one configuration rather than the lot.
    wanted = sys.argv[1] if len(sys.argv) > 1 else None
    rows, vectors, titles, published, added = training_frame()
    # The paper reports the readout trained on the proteins the published model had, so that is the
    # configuration compared here; adding the survey's extra paired proteins is a separate question.
    paired = published
    everything = sorted(rows[rows.kind != energy.DDG].protein.unique())

    configurations = {
        "all proteins": (everything, {}),
        "all proteins + L1 on the functional energy": (everything, {"func_penalty": 0.02}),
        "all proteins, folding not pinned": (everything, {"pin_folding": False}),
        "paired proteins only": (paired, {}),
    }

    kras = kras_table()
    kras_vectors = np.load("data/kras/kras_vectors.npy").astype(np.float32)
    binding = [c for c in kras.columns if c.startswith("binding_")]

    done = existing()
    out = []
    for name, (proteins, settings) in configurations.items():
        if wanted and wanted not in name:
            continue
        if not done.empty and name in set(done.configuration):
            print(f"already done: {name}")
            continue
        readout = rows[(rows.kind == energy.DDG) | rows.protein.isin(proteins)]
        started = time.time()
        models = [energy.fit(readout, vectors, energy.FEATURES, settings=settings, seed=s) for s in SEEDS]
        fold, func = zip(
            *(energy.energies(m, s, kras, kras_vectors, energy.FEATURES) for m, s, _ in models),
            strict=True,
        )
        fold, func = np.mean(fold, axis=0), np.mean(func, axis=0)
        measured_folding = -kras.folding.values
        # Each binding set covers its own variants, so a row-wise mean over columns with gaps would be
        # NaN wherever any partner is missing; the correlation is taken over the rows that have one.
        measured_binding = -kras[binding].mean(axis=1, skipna=True).values
        out.append(
            {
                "configuration": name,
                "proteins in the readout": readout.protein.nunique(),
                "the two energies' correlation": rho(fold, func),
                "folding energy vs measured folding": rho(measured_folding, fold),
                "functional energy vs measured binding": rho(
                    measured_binding[np.isfinite(measured_binding)],
                    func[np.isfinite(measured_binding)],
                ),
                "functional energy's spread": float(np.std(func)),
                "minutes": (time.time() - started) / 60,
            }
        )
        print(pd.DataFrame(out[-1:]).round(3).to_string(index=False))

    table = pd.concat([done, pd.DataFrame(out)], ignore_index=True) if out else done
    print("\n=== identifiability, all scored on held-out KRAS ===")
    print(table.round(3).to_string(index=False))
    table.to_parquet(OUT / "identifiability.parquet", index=False)
    print(f"\nwrote {OUT}/identifiability.parquet")


if __name__ == "__main__":
    main()
