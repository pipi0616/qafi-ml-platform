"""Migalastat's amenability list, scored with the model this paper reports, and tested properly.

Chapter 14e established the result; two things it did not do are needed before the number can go in a
paper. It reported an AUROC for the functional energy and one for a zero-shot language model whose
confidence intervals overlap, without ever comparing them on the same resamples -- so the gap was never
actually tested. And its scores came from a model fitted in a different session, while every other
number in this manuscript comes from one local fit.

This rescoring fixes both. It scores α-galactosidase A with the released model, reproduces the ranking
table, and adds the paired bootstrap the comparison needs: the two scores are recomputed on the same
resampled variants, so what is reported is the distribution of the *difference*.

α-galactosidase A appears in no split and is unrelated to every training protein, which `14e` checked
and which is re-checked here.

Writes data/fabry/rescored.parquet and data/fabry/comparison.parquet.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

sys.path.insert(0, "src")
sys.path.insert(0, "databricks/src")
sys.path.insert(0, str(Path(__file__).parent))

from paired_features import residues_of, variant_features  # noqa: E402

from qafi_core import chaperone, energy, validation  # noqa: E402

GLA = "P06280"
FABRY = Path("data/fabry")
MODELS = Path("data/models")
PAIRED = Path("data/mavedb_paired")
DRAWS = 2000


def leakage_check() -> None:
    """α-galactosidase A must be absent from the split and unrelated to anything trained on."""
    split = pd.read_csv("dbt/seeds/protein_split.csv")
    sequences = pd.read_parquet(MODELS / "proteome_sequences.parquet").set_index("uniprot_id").sequence
    trained = set(pd.read_parquet(MODELS / "train_variants.parquet", columns=["uniprot_id"]).uniprot_id)
    related = [
        protein
        for protein in sorted(trained)
        if protein in sequences.index and validation.related(sequences[GLA], sequences[protein])
    ]
    print(f"GLA in the split table: {GLA in set(split.uniprot_id)}")
    print(f"training proteins homologous to GLA: {related or 'none'}")
    if related or GLA in set(split.uniprot_id):
        raise SystemExit("GLA is not held out; the chapter's premise fails")


def scored_variants(model_name: str) -> pd.DataFrame:
    """Every labelled GLA substitution with both energies and the baseline scores."""
    measured = chaperone.amenability((FABRY / "benjamin2017.txt").read_text())
    contradictory = measured.attrs["listed_twice"]
    measured = measured[~measured.variant.isin(contradictory)].copy()
    print(
        f"{len(measured)} labelled substitutions, {int(measured.responds.sum())} rescued; "
        f"{len(contradictory)} dropped for appearing in both tables"
    )

    residues = residues_of([GLA])
    rows = measured.rename(columns={"position": "uniprot_position", "wt": "ref_aa", "mut": "alt_aa"})
    rows = rows.assign(uniprot_id=GLA)
    known = residues.set_index(["uniprot_id", "position"]).aa
    keys = pd.MultiIndex.from_arrays([rows.uniprot_id, rows.uniprot_position])
    agrees = known.reindex(keys).values == rows.ref_aa.values
    print(f"dropped {int((~agrees).sum())} whose reference residue disagrees with the proteome table")
    rows = rows[agrees].reset_index(drop=True)

    features = variant_features(rows[["uniprot_id", "uniprot_position", "ref_aa", "alt_aa"]], residues)
    wanted = [*energy.FEATURES[:-3], "esm_delta", "esm_wt", "esm_entropy", "rsalor", "row"]
    table = rows.join(features[wanted])

    # The residue vectors: computed once by paired_features and cached beside the other proteins.
    embeddings = Path("data/esm2-650m/08e4846e537177426273712802403f7ba8261b6c-stage2/embeddings")
    cache = embeddings / f"{GLA}.parquet"
    if not cache.exists():
        from lakehouse import language_model

        from qafi_core.proteome import embed

        proteome = pd.read_parquet(MODELS / "proteome_sequences.parquet").set_index("uniprot_id")
        sequence = proteome.sequence[GLA]
        lm_model, tokenizer = language_model.load()
        matrix = embed([sequence], lm_model, tokenizer)[0].astype(np.float32)
        pd.DataFrame(
            {"uniprot_id": GLA, "position": np.arange(1, len(matrix) + 1), "embedding": list(matrix)}
        ).to_parquet(cache, index=False)
        language_model.free_memory()
    vectors = np.stack(pd.read_parquet(cache).sort_values("position").embedding.values).astype(np.float32)

    models = energy.load(PAIRED / f"energy_models_{model_name}.pt")
    if models is None:
        raise SystemExit(f"no cached model at energy_models_{model_name}.pt")
    scoring = table.rename(columns={"esm_wt": "esm_wt_keep"}).assign(mut_aa=table.alt_aa, esm_wt=table.esm_wt)
    fold, func = zip(
        *(energy.energies(m, s, scoring, vectors, energy.FEATURES) for m, s, _ in models), strict=True
    )
    return table.assign(ddg_fold=np.mean(fold, axis=0), ddg_func=np.mean(func, axis=0))


def ranking(table: pd.DataFrame) -> pd.DataFrame:
    """Each score's AUROC on the amenability list, with an interval resampled over whole positions.

    Resampling variants would treat the nineteen substitutions at one position as nineteen independent
    observations, and on this list they are not: most of the labelled positions carry the same
    amenability call at every substitution. That is the Methods' stated unit everywhere else in the
    paper, and an earlier version of this panel quietly used variants, which made the intervals
    narrower than the paper's own rule allows.
    """
    y = table.responds.to_numpy()
    scores = {
        "our functional energy": table.ddg_func,
        "our folding energy": table.ddg_fold,
        "ESM-2 log-odds": table.esm_delta,
        "burial x ESM-2 log-odds": table.rsalor,
        "solvent accessibility": table.rsa,
    }
    rng = np.random.default_rng(0)
    positions = table.uniprot_position.to_numpy()
    unique = np.unique(positions)
    rows_at = {p: np.flatnonzero(positions == p) for p in unique}
    draws = []
    for _ in range(DRAWS):
        drawn = rng.choice(unique, len(unique), replace=True)
        draw = np.concatenate([rows_at[p] for p in drawn])
        if len(set(y[draw])) == 2:
            draws.append(draw)
    out = []
    for name, values in scores.items():
        values = np.asarray(values)
        spread = [roc_auc_score(y[d], values[d]) for d in draws]
        out.append(
            {
                "score": name,
                "auroc": roc_auc_score(y, values),
                "auprc": average_precision_score(y, values),
                "low": float(np.percentile(spread, 2.5)),
                "high": float(np.percentile(spread, 97.5)),
            }
        )
    return pd.DataFrame(out).sort_values("auroc", ascending=False, ignore_index=True)


def paired_test(table: pd.DataFrame, better: str, worse: str, by_position: bool = True) -> dict:
    """The gap between two scores, resampled together rather than apart.

    Two intervals that overlap do not mean two scores are indistinguishable; the question is whether the
    difference crosses zero when both are computed on the same resampled data.

    Whole positions are resampled, not variants, for the reason the rest of the paper gives: the
    substitutions at one residue are not independent. Here they are barely independent at all -- 204 of
    this protein's 266 labelled positions carry the same amenability call at every substitution -- so
    resampling variants treats one measurement as nineteen and the difference it reports is not the one
    being claimed.
    """
    y = table.responds.to_numpy()
    a, b = np.asarray(table[better]), np.asarray(table[worse])
    observed = roc_auc_score(y, a) - roc_auc_score(y, b)
    rng = np.random.default_rng(0)
    groups = [g.index.to_numpy() for _, g in table.groupby("uniprot_position")] if by_position else None
    gaps = []
    for _ in range(DRAWS):
        if by_position:
            picked = rng.integers(0, len(groups), len(groups))
            draw = np.concatenate([groups[i] for i in picked])
        else:
            draw = rng.integers(0, len(y), len(y))
        if len(set(y[draw])) < 2:
            continue
        gaps.append(roc_auc_score(y[draw], a[draw]) - roc_auc_score(y[draw], b[draw]))
    gaps = np.asarray(gaps)
    return {
        "better": better,
        "worse": worse,
        "resampled": "positions" if by_position else "variants",
        "gap": observed,
        "wins": float((gaps > 0).mean()),
        "p_one_sided": float((gaps <= 0).mean()),
        "low": float(np.percentile(gaps, 2.5)),
        "high": float(np.percentile(gaps, 97.5)),
    }


def main() -> None:
    # A configuration can be named, so that the result can be checked under an arm other than the one
    # the paper ships. Every downstream result existing for one arm only is a fair thing to ask about.
    comparison = pd.read_parquet(PAIRED / "model_comparison.parquet")
    model_name = sys.argv[1] if len(sys.argv) > 1 else str(comparison.sort_values("proteins").iloc[0].model)
    other = model_name != str(comparison.sort_values("proteins").iloc[0].model)
    print(f"scoring with the readout trained on {model_name} paired proteins")
    leakage_check()
    table = scored_variants(model_name)
    if other:
        # A robustness run does not overwrite the artefacts the manuscript reads.
        table.to_parquet(FABRY / f"rescored_{model_name}.parquet", index=False)
        ranked = ranking(table)
        ranked.to_parquet(FABRY / f"ranking_{model_name}.parquet", index=False)
        print(ranked.round(3).to_string(index=False))
        return
    table.to_parquet(FABRY / "rescored.parquet", index=False)

    ranked = ranking(table)
    print("\nranking, nothing fitted:")
    print(ranked.round(3).to_string(index=False))

    comparisons = pd.DataFrame(
        [
            paired_test(table, "ddg_func", "esm_delta"),
            paired_test(table, "ddg_func", "rsalor"),
            paired_test(table, "ddg_func", "ddg_fold"),
        ]
    )
    print("\nthe same variants resampled for both scores at once:")
    print(comparisons.round(3).to_string(index=False))

    medians = table.groupby("responds")[["ddg_fold", "ddg_func"]].median()
    print("\nmedian predicted energies by whether the drug rescues the variant:")
    print(medians.round(3).to_string())

    ranked.to_parquet(FABRY / "ranking.parquet", index=False)
    comparisons.to_parquet(FABRY / "comparison.parquet", index=False)
    print(f"\nwrote {FABRY}/rescored.parquet, ranking.parquet and comparison.parquet")


if __name__ == "__main__":
    main()
