"""The manuscript's tables, written from the artefacts as markdown.

Same rule as the figures and the prose: a table is generated, never typed. Run after the pipeline:

    uv run python -I paper/tables.py

Writes paper/tables/*.md.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

PAIRED = Path("data/mavedb_paired")
TABLES = Path("paper/tables")


def write(name: str, title: str, frame: pd.DataFrame, note: str = "") -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    text = [f"### {title}", "", frame.to_markdown(index=False), ""]
    if note:
        text += [note, ""]
    (TABLES / f"{name}.md").write_text("\n".join(text))
    print(f"{name}: {len(frame)} rows")


def excluded_sets() -> None:
    """Every score set the survey refused, and why. An exclusion nobody can see is not a criterion."""
    orientation = pd.read_parquet(PAIRED / "orientation.parquet")
    excluded = orientation[orientation.excluded_because.notna()]
    unoriented = orientation[orientation.excluded_because.isna() & orientation.final_sign.isna()]
    frame = pd.concat(
        [
            excluded.assign(reason=excluded.excluded_because),
            unoriented.assign(reason="no anchors and no anchored assay of the same protein"),
        ]
    )[["urn", "uniprot_id", "title", "reason"]]
    write(
        "s1_excluded_score_sets",
        "Table S1 · Score sets the survey excluded, with the reason",
        frame.sort_values(["reason", "urn"]).reset_index(drop=True),
        "Decided from the assay and its publication before any model was fitted.",
    )


def configurations() -> None:
    frame = pd.read_parquet(PAIRED / "cv_configurations.parquet").rename(
        columns={
            "configuration": "What the readout may learn from",
            "proteins_in_readout": "Proteins",
            "folds": "Held-out proteins",
            "mean_gap_fold": "Folding gap",
            "mean_gap_func": "Functional gap",
            "mean_separation": "Separation",
            "folds_both_right": "Both axes right",
        }
    )
    write(
        "s2_configurations",
        "Table S2 · Leave-one-protein-out comparison of readout configurations",
        frame.drop(columns=["minutes"]).round(3),
        "Chosen on training proteins only; the locked test set is never used to select a configuration.",
    )


def held_out() -> None:
    comparison = pd.read_parquet(PAIRED / "model_comparison.parquet")
    model = str(comparison.sort_values("proteins").iloc[0].model)

    kras = pd.read_parquet(PAIRED / "kras_comparison.parquet")
    kras = kras[kras.model == model].drop(columns=["model", "gap"])
    write(
        "s3_kras",
        "Table S3 · KRAS, seven measured free energies",
        kras.rename(
            columns={
                "test": "Measurement",
                "mutations": "Substitutions",
                "positions": "Positions",
                "fold_energy": "Folding energy",
                "func_energy": "Functional energy",
                "esm2": "ESM-2 log-odds",
                "right_energy_wins": "Resamples won",
                "p_one_sided": "p",
            }
        ).round(3),
        "Whole positions are resampled, 2,000 times; p is one-sided.",
    )

    paired = pd.read_parquet(PAIRED / "paired_test_comparison.parquet")
    paired = paired[paired.model == model].drop(columns=["model"])
    write(
        "s4_paired_proteins",
        "Table S4 · Held-out proteins measured both ways",
        paired.rename(
            columns={
                "protein": "Protein",
                "test": "Test",
                "mutations": "Variants",
                "positions": "Positions",
                "right_energy": "Matching energy",
                "wrong_energy": "The other energy",
                "right_energy_wins": "Resamples won",
                "p_one_sided": "p",
            }
        ).round(3),
    )


def competitor() -> None:
    comparison = pd.read_parquet(PAIRED / "model_comparison.parquet")
    model = str(comparison.sort_values("proteins").iloc[0].model)
    path = PAIRED / f"galpern_comparison_{model}.parquet"
    if not path.exists():
        print("competitor comparison not on disk; skipped")
        return
    frame = pd.read_parquet(path).drop(columns=["model"])
    write(
        "s5_competitor",
        "Table S5 · Both decompositions on every protein they share",
        frame.rename(
            columns={
                "protein": "Protein",
                "reads": "What it reads",
                "measurement": "Measurement",
                "variants": "Variants",
                "our_fold": "Our folding",
                "our_func": "Our functional",
                "their_fold": "Their folding",
                "their_dark": "Their second term",
                "esm2": "ESM-2",
            }
        ).round(3),
        "Spearman with the measurement, signs aligned so that higher is better for every column.",
    )


def main() -> None:
    excluded_sets()
    configurations()
    held_out()
    competitor()
    print(f"wrote the tables to {TABLES}")


if __name__ == "__main__":
    main()
