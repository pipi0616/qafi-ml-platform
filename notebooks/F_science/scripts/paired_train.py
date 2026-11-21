"""Does relieving the identifiability bottleneck improve the decomposition?

The published model fits its readout on the nine training proteins MaveDB measures both ways, and the
chapter's own conclusion is that those nine are what limits the method. The survey found five more --
SRC, RAF1, PSD95's PDZ3 domain, KCNH2 and MLH1 -- and one more held-out protein, CRX, whose two assays
make it a test the published model never had.

So this trains the same network twice, changing one thing: which proteins the readout is allowed to
learn from. Everything else -- the architecture, the settings, the three seeds, the decontaminated
mega-scale set, the locked split -- is held fixed, and both models go through the same evaluation code.

Evaluated on proteins no model saw:
  KRAS    seven free energies measured in kcal/mol (Weng 2024): folding, and binding to six partners
  CYP2C9  abundance and activity, the activity residual standing in for function
  G6PD    the same
  CRX     the same, and new here

Writes data/mavedb_paired/model_comparison.parquet and kras_predictions_{9,14}.parquet.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).parents[3] / "src"))

from qafi_core import energy, sites, stability, validation  # noqa: E402

OUT = Path("data/mavedb_paired")
MODELS = Path("data/models")
WORK = Path("data/stability")
KRAS = Path("data/kras")
SEEDS = (0, 1, 2)
MEASUREMENTS = [
    "folding",
    "binding_RAF1",
    "binding_SOS1",
    "binding_PIK3CG",
    "binding_RALGDS",
    "binding_DARPinK55",
    "binding_DARPinK27",
]
# Assays whose phenotype is a gain of function, not a loss of it: a variant scores high by aggregating
# or by transforming the cell, so a model reading them as "function retained" learns the opposite. None
# of these proteins is paired, so they never reach the readout, but the audit that found them belongs
# with the data rather than in a footnote.
GAIN_OF_FUNCTION = {
    "urn:mavedb:00000058-a-1": "Abeta42 aggregation",
    "urn:mavedb:00000043-a-1": "MPL oncogenic transformation",
    "urn:mavedb:00000043-a-2": "MPL oncogenic transformation",
}


def rho(a, b) -> float:
    return float(stats.spearmanr(a, b).statistic)


def training_frame() -> tuple[pd.DataFrame, np.ndarray, dict, list[str], list[str]]:
    """The measurements and residue vectors, with the new paired rows appended to the published ones."""
    splits = stability.load_splits(WORK / "mega_splits.pkl")
    mega = stability.add_features(
        stability.megascale(WORK / "Tsuboyama2023_Dataset2_Dataset3_20230416.csv", splits),
        pd.read_parquet(WORK / "structure.parquet"),
        pd.read_parquet(WORK / "residue_index.parquet"),
        np.load(WORK / "logprobs.npy"),
    )
    related = set(
        pd.read_parquet(WORK / "related_to_locked.parquet").query("domain_split in ['train', 'val']").domain
    )
    mega = mega[mega.split.isin(["train", "val"]) & ~mega.domain.isin(related)]
    print(f"stability rows {len(mega):,} on {mega.domain.nunique()} domains")

    labels = pd.read_parquet(MODELS / "train_variants.parquet")
    titles = pd.read_parquet(MODELS / "dataset_titles.parquet").set_index("dataset_id").title.to_dict()
    index = pd.read_parquet(MODELS / "train_embeddings.parquet")
    vectors = np.asarray(np.load(MODELS / "train_embeddings.npy", mmap_mode="r"))

    # The published nine, by the same rule the chapter used.
    kinds = (
        labels.assign(
            reads=[
                energy.readout_kind(k, titles.get(d))
                for k, d in zip(labels.data_kind, labels.dataset_id, strict=True)
            ]
        )
        .groupby("uniprot_id")
        .reads.apply(set)
    )
    published = sorted(p for p, k in kinds.items() if {energy.ABUNDANCE, energy.ACTIVITY} <= k)

    # The new rows, and the vectors for the one protein no earlier chapter embedded.
    new = pd.read_parquet(OUT / "new_features.parquet")
    split = pd.read_csv("dbt/seeds/protein_split.csv").set_index("uniprot_id").split.to_dict()
    new["side"] = new.uniprot_id.map(split)
    new_train = new[new.side == "train"].copy()
    new_titles = pd.read_parquet(OUT / "set_stats.parquet").set_index("urn").title.to_dict()
    titles.update({d: new_titles[d] for d in new_train.dataset_id.unique()})

    new_index = pd.read_parquet(OUT / "new_embeddings.parquet")
    new_vectors = np.load(OUT / "new_embeddings.npy")
    have = set(zip(index.uniprot_id, index.position, strict=True))
    missing = new_index[~pd.MultiIndex.from_arrays([new_index.uniprot_id, new_index.position]).isin(have)]
    if len(missing):
        # The same residue must not appear twice in the index, so only unseen ones are appended.
        appended = missing.assign(row=np.arange(len(missing)) + len(vectors))
        vectors = np.concatenate([vectors, new_vectors[missing.row.values]])
        index = pd.concat([index, appended[["uniprot_id", "position", "row"]]], ignore_index=True)
        print(f"appended {len(missing):,} residue vectors for {missing.uniprot_id.nunique()} protein(s)")

    columns = [c for c in labels.columns if c in new_train.columns]
    labels = pd.concat([labels, new_train[columns]], ignore_index=True)

    added = sorted(new_train.uniprot_id.unique())
    rows, matrix = energy.stack(
        mega, np.load(WORK / "vectors.npy", mmap_mode="r"), labels, index, vectors, titles
    )
    print(
        f"all measurements {len(rows):,}: "
        + ", ".join(f"{k} {v:,}" for k, v in rows.kind.value_counts().items())
    )
    excluded = rows.dataset.isin(GAIN_OF_FUNCTION)
    print(
        f"gain-of-function rows present in the full set (not used by either readout): {int(excluded.sum()):,}"
    )
    return rows, matrix, titles, published, added


def kras_table() -> pd.DataFrame:
    """KRAS variants with Weng's measured energies and our features; the vectors come with it."""
    measured = pd.read_parquet(KRAS / "kras_energies.parquet")
    wide = measured.pivot_table(
        index=["position", "ref_aa", "alt_aa"], columns="measurement", values="score"
    ).reset_index()
    table = stability.add_features(
        wide.assign(domain="P01116", wt_aa=wide.ref_aa, mut_aa=wide.alt_aa, ddg=0.0),
        pd.read_parquet(KRAS / "kras_structure.parquet"),
        pd.read_parquet(KRAS / "kras_index.parquet"),
        np.load(KRAS / "kras_logprobs.npy"),
    )
    return table


def score(models, rows: pd.DataFrame, vectors) -> tuple[np.ndarray, np.ndarray]:
    fold, func = zip(
        *(energy.energies(m, s, rows, vectors, energy.FEATURES) for m, s, _ in models), strict=True
    )
    return np.mean(fold, axis=0), np.mean(func, axis=0)


def evaluate_kras(name: str, models) -> pd.DataFrame:
    """The seven measured energies: does each one's matching predicted energy track it best?"""
    table = kras_table()
    vectors = np.load(KRAS / "kras_vectors.npy").astype(np.float32)
    fold, func = score(models, table, vectors)
    table = table.assign(predicted_fold=fold, predicted_func=func)
    table.to_parquet(OUT / f"kras_predictions_{name}.parquet", index=False)

    out = []
    for column in MEASUREMENTS:
        # The experiment reports positive = destabilising; we report positive = stabilising.
        g = table.dropna(subset=[column])
        g = g.assign(measured=-g[column])
        right, wrong = (
            ("predicted_fold", "predicted_func")
            if column == "folding"
            else ("predicted_func", "predicted_fold")
        )
        by_position = validation.bootstrap_gap(g, "measured", right, wrong, group="position")
        out.append(
            {
                "model": name,
                "test": column,
                "mutations": len(g),
                "positions": g.position.nunique(),
                "fold_energy": rho(g.measured, g.predicted_fold),
                "func_energy": rho(g.measured, g.predicted_func),
                "esm2": rho(g.measured, g.esm_delta),
                "right_energy_wins": by_position["wins"],
                "p_one_sided": by_position["p"],
                "gap": by_position["gap"],
            }
        )
    return pd.DataFrame(out)


def evaluate_paired_test(name: str, models, titles: dict) -> pd.DataFrame:
    """Held-out proteins measured both ways: abundance against the folding energy, the activity residual
    against the functional one."""
    test = pd.read_parquet(MODELS / "test_variants.parquet")
    test_index = pd.read_parquet(MODELS / "test_embeddings.parquet")
    test_vectors = np.asarray(np.load(MODELS / "test_embeddings.npy", mmap_mode="r"))

    # CRX's activity assay is new, so its rows and vectors come from the survey's own tables.
    new = pd.read_parquet(OUT / "new_features.parquet")
    crx = new[new.uniprot_id == "O43186"].copy()
    new_index = pd.read_parquet(OUT / "new_embeddings.parquet")
    new_vectors = np.load(OUT / "new_embeddings.npy")
    shared = new_index[new_index.uniprot_id == "O43186"]
    mine = test_index[test_index.uniprot_id == "O43186"].sort_values("position")
    theirs = shared.sort_values("position")
    if len(mine) == len(theirs):
        difference = float(np.abs(test_vectors[mine.row.values] - new_vectors[theirs.row.values]).max())
        print(f"  CRX vectors from the two runs differ by at most {difference:.2e}")

    pairs = {
        "CYP2C9": (
            "CYP2C9 abundance scores as measured by VAMP-seq",
            "CYP2C9 activity scores as measured by Click-seq",
        ),
        # G6PD's activity arm is its turbidostat growth assay, not the set titled "Combined Functional
        # Scores": that set's own description says it combines "growth and abundance assays", so it
        # carries the very VAMP-seq measurement used here as the abundance arm. It is the same defect
        # that excluded NUDT15's and TSC2's combined columns from the survey.
        "G6PD": ("G6PD VAMP-seq Scores", "G6PD Yeast Growth Scores"),
    }
    out = []
    for gene, (abundance_title, activity_title) in pairs.items():
        wanted = test[test.dataset_id.map(titles).isin([abundance_title, activity_title])].reset_index(
            drop=True
        )
        rows, vectors = energy.stack(
            kras_table().iloc[:0].assign(domain="x"),
            test_vectors[:0],
            wanted,
            test_index,
            test_vectors,
            titles,
        )
        fold, func = score(models, rows, vectors)
        wanted = wanted.assign(title=wanted.dataset_id.map(titles), predicted_fold=fold, predicted_func=func)
        out += paired_rows(name, gene, wanted, abundance_title, activity_title)

    # CRX: abundance from the locked test table, activity from the new table, scored on one matrix.
    crx_titles = dict(titles)
    crx_titles.update(pd.read_parquet(OUT / "set_stats.parquet").set_index("urn").title.to_dict())
    abundance = test[(test.uniprot_id == "O43186")].copy()
    # The domainome sets carry no title in the model's table, so both titles come from the survey's.
    abundance_title = crx_titles[abundance.dataset_id.iloc[0]]
    activity_title = crx_titles[crx.dataset_id.iloc[0]]
    columns = [c for c in abundance.columns if c in crx.columns]
    both = pd.concat([abundance, crx[columns]], ignore_index=True)
    index = pd.concat([shared, shared.assign(row=shared.row)], ignore_index=True).drop_duplicates(
        subset=["uniprot_id", "position"]
    )
    rows, vectors = energy.stack(
        kras_table().iloc[:0].assign(domain="x"), new_vectors[:0], both, index, new_vectors, crx_titles
    )
    fold, func = score(models, rows, vectors)
    both = both.assign(title=both.dataset_id.map(crx_titles), predicted_fold=fold, predicted_func=func)
    out += paired_rows(name, "CRX", both, abundance_title, activity_title)
    return pd.DataFrame(out)


def paired_rows(
    name: str, gene: str, table: pd.DataFrame, abundance_title: str, activity_title: str
) -> list[dict]:
    """Two tests on one protein, over the variants its two assays share.

    Each row also carries what a single zero-shot ESM-2 log-odds score achieves on the same variants.
    The two energies beating each other says the decomposition is internally coherent; it says nothing
    about whether either is worth using, and a reviewer should not have to recompute the obvious
    baseline to find out.
    """
    keys = ["uniprot_position", "alt_aa"]
    both = table[table.title == abundance_title].merge(
        table[table.title == activity_title][keys + ["label"]], on=keys, suffixes=("_abundance", "_activity")
    )
    if both.empty:
        print(f"  {gene}: the two assays share no variant")
        return []
    both["function"] = sites.beyond_abundance(both.label_abundance, both.label_activity)
    esm = "esm_delta_abundance" if "esm_delta_abundance" in both else "esm_delta"
    out = []
    for what, measured, right, wrong in [
        ("abundance ~ folding energy", "label_abundance", "predicted_fold", "predicted_func"),
        ("activity beyond abundance ~ functional energy", "function", "predicted_func", "predicted_fold"),
    ]:
        result = validation.bootstrap_gap(both, measured, right, wrong, group="uniprot_position")
        out.append(
            {
                "model": name,
                "protein": gene,
                "test": what,
                "mutations": len(both),
                "positions": both.uniprot_position.nunique(),
                "right_energy": rho(both[measured], both[right]),
                "wrong_energy": rho(both[measured], both[wrong]),
                # ESM-2 is signed so that higher means more tolerated, like the measurements here.
                "esm2": rho(both[measured], both[esm]),
                # Being ahead of a free single score is the claim a reader will want tested, and a
                # margin of a few thousandths is not a win. Same unit as every other gap here.
                "esm2_p": validation.bootstrap_gap(both, measured, right, esm, group="uniprot_position")["p"],
                "right_energy_wins": result["wins"],
                "p_one_sided": result["p"],
            }
        )
    return out


def main() -> None:
    rows, vectors, titles, published, added = training_frame()
    print(f"\npublished paired proteins: {len(published)}")
    print(f"newly paired proteins:     {len(added)} -- {', '.join(added)}")

    # Named by how many proteins the readout may learn from, so a label can never outlive its meaning.
    everything = sorted(set(published) | set(added))
    runs = {str(len(published)): published, str(len(everything)): everything}
    kras_results, paired_results, separation = [], [], []
    for name, proteins in runs.items():
        readout = rows[(rows.kind == energy.DDG) | rows.protein.isin(proteins)]
        print(
            f"\n=== model {name}: readout on {readout.protein.nunique()} proteins, {len(readout):,} rows "
            f"({', '.join(f'{k} {v:,}' for k, v in readout.kind.value_counts().items())})"
        )
        started = time.time()
        models = [energy.fit(readout, vectors, energy.FEATURES, seed=s) for s in SEEDS]
        print(f"  fitted {len(SEEDS)} seeds in {(time.time() - started) / 60:.1f} min")
        energy.save(OUT / f"energy_models_{name}.pt", models)

        kras = evaluate_kras(name, models)
        print(kras.round(3).to_string(index=False))
        kras_results.append(kras)

        paired = evaluate_paired_test(name, models, titles)
        print(paired.round(3).to_string(index=False))
        paired_results.append(paired)

        table = pd.read_parquet(OUT / f"kras_predictions_{name}.parquet")
        separation.append(
            {
                "model": name,
                "proteins": len(proteins),
                "energies_correlation_kras": rho(table.predicted_fold, table.predicted_func),
                "right_energy_wins_min": float(kras.right_energy_wins.min()),
                "significant_of_seven": int((kras.p_one_sided < 0.05).sum()),
                "folding_accuracy": float(kras.loc[kras.test == "folding", "fold_energy"].iloc[0]),
                "binding_accuracy": float(kras[kras.test != "folding"].func_energy.median()),
            }
        )

    summary = pd.DataFrame(separation)
    print("\n=== separation and accuracy, one row per readout configuration ===")
    print(summary.round(3).to_string(index=False))
    pd.concat(kras_results).to_parquet(OUT / "kras_comparison.parquet", index=False)
    pd.concat(paired_results).to_parquet(OUT / "paired_test_comparison.parquet", index=False)
    summary.to_parquet(OUT / "model_comparison.parquet", index=False)
    print(f"\nwrote the three comparison tables to {OUT}")


if __name__ == "__main__":
    main()
