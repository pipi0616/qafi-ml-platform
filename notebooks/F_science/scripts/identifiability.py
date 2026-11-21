"""Why the readout is fitted on paired proteins, measured rather than asserted.

The claim the method rests on is that the two energies are not identifiable from assays that see only
their product. It has been stated with one number -- the two predicted energies come out 0.82 correlated
-- that no artefact in the repository reproduced. This script reproduces it, and the two standard
remedies that do not work, under the same settings and seeds as everything else:

  all proteins          the readout learns from every protein, paired or not
  all + L1              an L1 penalty on the functional energy, the obvious way to make it sparse
  all, folding free     activity rows allowed to move the folding energy (MoCHI's two-step fit undone)
  paired proteins only  what the method does

Each is scored on KRAS, which no configuration ever *trains* on -- but a reviewer was right that scoring
a design choice on a locked test protein is still using that protein to make the choice. The honest
response is to report the full exam for every arm rather than only for the one that was kept, so that a
reader can see exactly how much of the headline depends on the choice. So each arm now gets the whole
seven-measurement KRAS exam, with the same position-level bootstrap the paper reports, alongside the
collinearity and accuracy summaries. Two zero-shot baselines are scored on the same rows, because an
arm that beats the other arms but loses to a free score is worth knowing about.

Writes data/mavedb_paired/identifiability.parquet.
"""

from __future__ import annotations

import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, "src")
sys.path.insert(0, str(Path(__file__).parent))

from paired_train import OUT, SEEDS, evaluate_kras, kras_table, training_frame  # noqa: E402

from qafi_core import energy  # noqa: E402


def rho(a, b) -> float:
    return float(stats.spearmanr(a, b).statistic)


def existing() -> pd.DataFrame:
    """What is already on disk, unless it predates the exam columns and would mix two table shapes."""
    path = OUT / "identifiability.parquet"
    if not path.exists():
        return pd.DataFrame()
    table = pd.read_parquet(path)
    if "significant of seven" not in table.columns:
        print("the table on disk predates the KRAS exam columns; every arm will be rerun")
        return pd.DataFrame()
    return table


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

    # A readout over every protein is about a million rows, and materialising a residue vector for each
    # is several gigabytes: these arms index the shared matrix per batch instead, which is the same fit.
    configurations = {
        "all proteins": (everything, {"gather": True}),
        "all proteins + L1 on the functional energy": (everything, {"func_penalty": 0.02, "gather": True}),
        "all proteins, folding not pinned": (everything, {"pin_folding": False, "gather": True}),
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
        # A stable slug: Python's string hash is salted per process, so hashing the name would write
        # a different artefact on every run and leave the old ones behind.
        exam = evaluate_kras("arm_" + re.sub(r"[^a-z0-9]+", "_", name.lower()).strip("_"), models)
        out.append(
            {
                "configuration": name,
                "proteins in the readout": readout.protein.nunique(),
                "significant of seven": int((exam.p_one_sided < 0.05).sum()),
                "matching energy wins, of seven": int((exam.gap > 0).sum()),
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

    baselines = []
    measured_binding = -kras[binding].mean(axis=1, skipna=True).values
    measured_folding = -kras.folding.values
    have = np.isfinite(measured_binding)
    scores = {"ESM-2 log-odds (zero-shot)": -kras.esm_delta.values}
    extra = Path("data/alphamissense/kras_scores.parquet")
    if extra.exists():
        merged = kras.merge(pd.read_parquet(extra), on=["position", "ref_aa", "alt_aa"], how="left")
        scores["AlphaMissense (zero-shot)"] = merged.am_pathogenicity.values
    for label, score_values in scores.items():
        usable = np.isfinite(score_values)
        baselines.append(
            {
                "configuration": label,
                "proteins in the readout": 0,
                "folding energy vs measured folding": rho(
                    measured_folding[usable & np.isfinite(measured_folding)],
                    -score_values[usable & np.isfinite(measured_folding)],
                ),
                "functional energy vs measured binding": rho(
                    measured_binding[have & usable], -score_values[have & usable]
                ),
            }
        )
    print("\n=== the same two columns for a single zero-shot score, which has no decomposition ===")
    print(pd.DataFrame(baselines).round(3).to_string(index=False))

    table = pd.concat([done, pd.DataFrame(out)], ignore_index=True) if out else done
    table = table[~table.configuration.isin({b["configuration"] for b in baselines})]
    table = pd.concat([table, pd.DataFrame(baselines)], ignore_index=True)
    print("\n=== identifiability, all scored on held-out KRAS ===")
    print(table.round(3).to_string(index=False))
    table.to_parquet(OUT / "identifiability.parquet", index=False)
    print(f"\nwrote {OUT}/identifiability.parquet")


if __name__ == "__main__":
    main()
