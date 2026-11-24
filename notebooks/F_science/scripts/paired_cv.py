"""Choosing what the readout learns from, without touching the exam.

The first run of this experiment added every protein MaveDB measures both ways and the decomposition came
out slightly *worse*. This exam is scored on training proteins only, so the locked test set plays no part
in it -- but it is not what chose the shipped configuration, which was preferred on KRAS before this was
run, and the manuscript says so rather than claiming the cleaner history.

The ablation also forced a correction to what "paired" means. Identifiability comes from a *variant*
measured both ways -- an abundance assay pins its folding cost and an activity assay then shows what
function costs on top. A protein whose two assays cover different regions gives none of that, and SRC is
exactly such a protein: its abundance assay covers one small domain and its activity assays the
catalytic domain, with zero variants in common. So a protein counts as paired only when at least
``MIN_SHARED`` variants carry both readouts, which is a restatement of the argument rather than a
threshold tuned on an outcome.

Each configuration is scored by leave-one-protein-out over the paired training proteins: the readout is
fitted without that protein, and on its shared variants we ask whether the folding energy tracks
abundance better than the functional energy does, and whether the functional energy tracks what activity
shows beyond abundance better than the folding energy does. Three models are averaged per fold, as
everywhere else: with one, a difference of a few thousandths between arms is seed noise and the
p-values report the wrong variance.

Writes data/mavedb_paired/cv_configurations.parquet and cv_folds.parquet.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).parents[3] / "src"))
sys.path.insert(0, str(Path(__file__).parent))

from paired_train import OUT, training_frame  # noqa: E402
from paired_train_pg import with_proteingym  # noqa: E402

from qafi_core import energy, sites  # noqa: E402

MIN_SHARED = 500
# Three seeds per fold, averaged, as everything else in the paper uses. One seed was cheaper and was
# defensible while this only chose a configuration, but the differences between arms turned out to be
# of the same order as the run-to-run spread, so a single-seed p-value models the wrong variance.
SEEDS = (0, 1, 2)


def rho(a, b) -> float:
    return float(stats.spearmanr(a, b).statistic)


def shared_variants(rows: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """For each protein, the variants its abundance and activity assays both measured.

    Where several assays of one kind cover a variant, their readings are averaged after each assay is put
    on its own 2nd-to-98th-percentile scale, so that two assays of the same kind cannot disagree merely
    about units.
    """
    out = {}
    for protein, g in rows[rows.kind.isin([energy.ABUNDANCE, energy.ACTIVITY])].groupby("protein"):
        scaled = g.assign(
            unit=g.groupby("dataset").label.transform(
                lambda y: (y - y.quantile(0.02)) / max(y.quantile(0.98) - y.quantile(0.02), 1e-6)
            )
        )
        wide = scaled.pivot_table(index=["row", "mut_aa"], columns="kind", values="unit", aggfunc="mean")
        if energy.ABUNDANCE not in wide or energy.ACTIVITY not in wide:
            continue
        wide = wide.dropna().reset_index()
        if len(wide) >= MIN_SHARED:
            out[protein] = wide
    return out


def evaluate_fold(models, protein: str, pairs: pd.DataFrame, rows: pd.DataFrame, vectors) -> dict:
    """The two separation tests on one held-out protein, and how collinear the two energies are there.

    The separation gaps answer "does each energy track its own measurement better than the other does".
    They are not the whole question, and a reviewer was right that the paper had been settling the rest
    of it on KRAS, which is a locked test protein. Two energies that are nearly the same number can
    still produce a gap; what rules out calling them separate quantities is their correlation with each
    other, and that is measurable on a held-out *training* protein. So it is recorded per fold, and the
    argument for restricting the readout no longer has to be made on the exam.
    """
    query = rows[rows.protein == protein].drop_duplicates(subset=["row", "mut_aa"])
    features = query.set_index(["row", "mut_aa"])
    table = pairs.join(features[energy.FEATURES], on=["row", "mut_aa"]).dropna(subset=energy.FEATURES)
    fold, func = zip(
        *(energy.energies(m, s, table, vectors, energy.FEATURES) for m, s, _ in models), strict=True
    )
    table = table.assign(predicted_fold=np.mean(fold, axis=0), predicted_func=np.mean(func, axis=0))
    table["function"] = sites.beyond_abundance(table[energy.ABUNDANCE], table[energy.ACTIVITY])
    gap_fold = rho(table[energy.ABUNDANCE], table.predicted_fold) - rho(
        table[energy.ABUNDANCE], table.predicted_func
    )
    gap_func = rho(table.function, table.predicted_func) - rho(table.function, table.predicted_fold)
    return {
        "protein": protein,
        "variants": len(table),
        "gap_fold": gap_fold,
        "gap_func": gap_func,
        "separation": gap_fold + gap_func,
        "energies_correlation": rho(table.predicted_fold, table.predicted_func),
        "abundance_by_folding": rho(table[energy.ABUNDANCE], table.predicted_fold),
        "function_by_functional": rho(table.function, table.predicted_func),
    }


def main() -> None:
    rows, vectors, titles, published, added = training_frame()
    pairs = shared_variants(rows)
    print(f"\nproteins with at least {MIN_SHARED} variants measured both ways: {len(pairs)}")
    for protein, table in sorted(pairs.items(), key=lambda kv: -len(kv[1])):
        mark = "new" if protein in added else ""
        print(f"  {protein}: {len(table):6,} shared variants {mark}")
    dropped = [p for p in published + added if p not in pairs]
    print(f"proteins that have both readouts but too few shared variants: {dropped}")

    pg_rows, pg_vectors, pg_proteins = with_proteingym(rows, vectors, titles)
    truly_paired = sorted(pairs)

    # Labels carry their own counts, so a name can never disagree with the set it stands for.
    both_readouts = sorted(set(published) | set(added))
    # Two arms a reviewer asked for, and both are the right question to ask.
    #
    # The first is the configuration this paper argues against: let the readout learn from every protein
    # in the training table, including the great majority measured one way only. Figure 1 shows that this
    # fails on KRAS and leaves the two energies nearly collinear, but KRAS is a locked test protein, so
    # until now the argument rested on a number from the exam. Running the arm here moves it onto the
    # training side, where a design choice belongs.
    #
    # The second is narrower and the reviewer was right to separate it. An abundance assay reads the
    # folded fraction on its own, so an abundance-only protein is not unidentifiable the way an
    # activity-only protein is: it pins the folding energy and says nothing about the second. If those
    # proteins can be added without collapsing the decomposition, the readout need not throw away as
    # much of the corpus as it currently does.
    everything = sorted(set(rows.protein))
    abundance_only = sorted(
        set(rows[rows.kind == energy.ABUNDANCE].protein) - set(rows[rows.kind == energy.ACTIVITY].protein)
    )
    with_abundance_only = sorted(set(truly_paired) | set(abundance_only))
    print(f"\nproteins measured by an abundance assay and nothing else: {len(abundance_only)}")
    configurations = {
        f"published readout ({len(published)} proteins)": (published, rows, vectors, {}),
        # Named for what it is. Three of the seven proteins this adds -- SRC, RAF1 and KCNH2 -- do not
        # meet the >=500 shared-variant rule stated above, SRC sharing no variant at all, so this arm
        # is not "the paired proteins plus the rest"; the arm below is.
        f"two assays attached, shared variants or not ({len(both_readouts)})": (
            both_readouts,
            rows,
            vectors,
            {},
        ),
        f"paired on shared variants ({len(truly_paired)})": (truly_paired, rows, vectors, {}),
        f"shared variants ({len(truly_paired)}) + ProteinGym activity": (
            truly_paired + pg_proteins,
            pg_rows,
            pg_vectors,
            {},
        ),
        f"shared variants ({len(truly_paired)}), equal weight per protein": (
            truly_paired,
            rows,
            vectors,
            {"per_protein": True},
        ),
        f"every protein the model trains on ({len(everything)})": (
            everything,
            rows,
            vectors,
            {"gather": True},
        ),
        f"shared variants ({len(truly_paired)}) + abundance-only ({len(abundance_only)})": (
            with_abundance_only,
            rows,
            vectors,
            {},
        ),
    }

    # One configuration per invocation when a name is given, appending to what is already on disk. A
    # single process that ran all five was killed twice part-way; this way a kill costs one of them.
    wanted = sys.argv[1] if len(sys.argv) > 1 else None
    fold_path, summary_path = OUT / "cv_folds.parquet", OUT / "cv_configurations.parquet"
    done_folds = pd.read_parquet(fold_path) if fold_path.exists() else pd.DataFrame()
    done_summary = pd.read_parquet(summary_path) if summary_path.exists() else pd.DataFrame()
    finished = set(done_summary.configuration) if not done_summary.empty else set()
    # A fold frame written before this script reported collinearity cannot be appended to one written
    # after it: the two would mix definitions in one column. Dropping the old rows is the only safe
    # resumption, and it is cheap -- each arm takes minutes.
    if not done_folds.empty and "seeds" not in done_folds.columns:
        print("the fold frame on disk was fitted with one seed per fold; rerunning every arm")
        done_folds, done_summary, finished = pd.DataFrame(), pd.DataFrame(), set()
    if not done_folds.empty and "energies_correlation" not in done_folds.columns:
        print("the fold frame on disk predates the collinearity columns; rerunning every arm")
        done_folds, done_summary, finished = pd.DataFrame(), pd.DataFrame(), set()

    folds, summary = [], []
    for name, (proteins, frame, matrix, settings) in configurations.items():
        if wanted and wanted not in name:
            continue
        if name in finished:
            print(f"already done: {name}")
            continue
        started = time.time()
        for held_out in truly_paired:
            allowed = [p for p in proteins if p != held_out]
            readout = frame[(frame.kind == energy.DDG) | frame.protein.isin(allowed)]
            models = [energy.fit(readout, matrix, energy.FEATURES, settings=settings, seed=s) for s in SEEDS]
            result = evaluate_fold(models, held_out, pairs[held_out], frame, matrix)
            folds.append({"configuration": name, "seeds": len(SEEDS), **result})
        table = pd.DataFrame([f for f in folds if f["configuration"] == name])
        summary.append(
            {
                "configuration": name,
                "proteins_in_readout": len(proteins),
                "folds": len(table),
                "mean_gap_fold": table.gap_fold.mean(),
                "mean_gap_func": table.gap_func.mean(),
                "mean_separation": table.separation.mean(),
                "mean_energies_correlation": table.energies_correlation.mean(),
                "mean_abundance_by_folding": table.abundance_by_folding.mean(),
                "mean_function_by_functional": table.function_by_functional.mean(),
                "folds_both_right": int(((table.gap_fold > 0) & (table.gap_func > 0)).sum()),
                "minutes": (time.time() - started) / 60,
            }
        )
        print(f"\n--- {name}")
        print(table.round(3).to_string(index=False))

    all_folds = pd.concat([done_folds, pd.DataFrame(folds)], ignore_index=True) if folds else done_folds
    result = pd.concat([done_summary, pd.DataFrame(summary)], ignore_index=True) if summary else done_summary
    result = result.sort_values("mean_separation", ascending=False)
    print("\n=== leave-one-protein-out separation, training proteins only ===")
    print(result.round(3).to_string(index=False))
    all_folds.to_parquet(fold_path, index=False)
    result.to_parquet(summary_path, index=False)
    print(f"\nchosen by mean separation: {result.iloc[0].configuration}")


if __name__ == "__main__":
    main()
