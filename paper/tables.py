"""The manuscript's tables, written from the artefacts as markdown.

Same rule as the figures and the prose: a table is generated, never typed. Run after the pipeline:

    uv run python -I paper/tables.py

Writes paper/tables/*.md.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

PAIRED = Path("data/mavedb_paired")
TABLES = Path("paper/tables")


FLOOR = 1 / 2001  # a 2,000-resample bootstrap cannot report a p below this


def _p_floor(frame: pd.DataFrame) -> pd.DataFrame:
    """Print a bootstrap p of zero as the floor it actually is.

    Two thousand resamples put a hard lower bound on the p a bootstrap can report, and rounding the
    smallest attainable value to three decimals prints "0", which claims more than the test can.
    """
    frame = frame.copy()
    for column in frame.columns:
        if str(column).strip().lower() in {"p", "p one-sided"}:
            frame[column] = [
                f"< {FLOOR:.4f}" if isinstance(v, float) and v < FLOOR else f"{v:.3f}" for v in frame[column]
            ]
    return frame


def write(name: str, title: str, frame: pd.DataFrame, note: str = "") -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    text = [f"### {title}", "", _p_floor(frame).to_markdown(index=False), ""]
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
            "mean_energies_correlation": "The two energies' correlation",
            "mean_abundance_by_folding": "Abundance by folding energy",
            "mean_function_by_functional": "Function by functional energy",
            "folds_both_right": "Both axes right",
        }
    )
    write(
        "s2_configurations",
        "Table S2 · Leave-one-protein-out comparison of readout configurations",
        frame.drop(columns=["minutes"]).round(3),
        "Scored on training proteins only, so this exam is an assessment the locked test set plays no "
        "part in. It is not how the configuration was chosen, which was done with KRAS in view and is "
        "stated as such in Supplementary Note 1. "
        "Each number is a mean over the held-out proteins. The gap columns ask whether each energy tracks "
        "its own measurement better than the other energy does; the correlation column asks whether the "
        "two energies are distinct quantities at all, which is what separates the configurations and what "
        "the separation columns do not.",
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
                "esm2_p": "p, matching energy vs ESM-2",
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
                "esm2": "ESM-2 log-odds",
                "esm2_p": "p, matching energy vs ESM-2",
                "right_energy_wins": "Resamples won",
                "p_one_sided": "p",
            }
        ).round(3),
        "The last column tests the matching energy against the other energy, which is a question about "
        "coherence. The ESM-2 columns answer the separate question of accuracy: on the folding axis our "
        "energy is ahead on all three but significantly on two, and on the functional axis ESM-2 is "
        "ahead on all three. Both p-values resample whole positions.",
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
                "their_total": "Their combined prediction",
                "esm2": "ESM-2",
            }
        ).round(3),
        "Spearman with the measurement, signs aligned so that higher is better for every column.",
    )


def kras_fitness() -> None:
    """The KRAS exam against the library's raw fitness, which uses no inferred quantity at all."""
    path = PAIRED / "kras_fitness.parquet"
    if not path.exists():
        print("kras fitness table not on disk; skipped")
        return
    frame = pd.read_parquet(path)
    write(
        "s7_kras_fitness",
        "Table S7 · KRAS against its own raw fitness, with no inferred energies in the comparison",
        frame.rename(
            columns={
                "partner": "Partner",
                "test": "Test",
                "variants": "Variants",
                "positions": "Positions",
                "right_energy": "Matching energy",
                "wrong_energy": "The other energy",
                "esm2": "ESM-2 log-odds",
                "esm2_p": "p, matching energy vs ESM-2",
                "p_one_sided": "p",
            }
        ).round(3),
        "The abundancePCA and bindingPCA fitness of the same library, three sequence blocks each, "
        "scaled per block and averaged. Whole positions are resampled, as elsewhere.",
    )


def pocket_spatial_null() -> None:
    """Each pre-listed pocket against compact patches of its own size in its own protein."""
    path = Path("data/sites/pocket_spatial_null.parquet")
    if not path.exists():
        print("spatial null not on disk; skipped")
        return
    frame = pd.read_parquet(path)
    frame = frame[frame["listed in advance"]].drop(columns=["listed in advance"])
    write(
        "s8_pocket_spatial_null",
        "Table S8 · Drug pockets against a spatially matched null",
        frame.rename(
            columns={
                "pocket": "Pocket",
                "kind": "Kind",
                "residues": "Residues",
                "observed percentile": "Pocket percentile",
                "random patch median": "Median patch percentile",
                "patches": "Patches compared",
                "p spatial": "p, against patches",
                "p as published": "p, residue-level test",
            }
        ).round(3),
        "Zero is the functionally costliest end of a protein's own ranking. Every residue of the "
        "protein seeds one patch, so the null is enumerated rather than sampled and the smallest p it "
        "can return is one patch in the protein's length.",
    )


def identifiability_simulation() -> None:
    """Recovery of energies that are known, which is what the real data cannot measure."""
    path = Path("data/mavedb_paired/identifiability_simulation.parquet")
    if not path.exists():
        print("simulation not on disk; skipped")
        return
    # Grouped by regime as well as by paired count: the two regimes run at different sizes, so merging
    # their zero-paired arms would average two runs into a row corresponding to neither.
    frame = (
        pd.read_parquet(path)
        .groupby(["regime", "paired proteins"])
        .mean(numeric_only=True)
        .drop(columns=["seed"])
        .reset_index()
    )
    write(
        "s9_identifiability_simulation",
        "Table S9 · Recovering two energies that are known, on proteins the fit never saw",
        frame.rename(
            columns={
                "regime": "Regime",
                "paired proteins": "Proteins measured both ways",
                "training proteins": "Training proteins",
                "folding recovered": "Folding energy recovered",
                "functional recovered": "Functional energy recovered",
                "the two recovered energies' correlation": "Correlation between the two",
                "true correlation": "Correlation in the truth",
                "training loss": "Training loss",
            }
        ).round(3),
        "One network with two heads maps features to both energies; each protein's assay type decides "
        "which readout its rows pass through; recovery is Spearman against the energies that generated "
        "the data, on twenty proteins the fit never saw. Three seeds averaged. The well-supplied regime "
        "is 60 training proteins of 300 variants, the sparse one 12 of 150. The truth's own collinearity "
        "differs between the regimes, so the two are not comparable with one another -- each is read "
        "against its own zero-paired row.",
    )


def additivity_sweep() -> None:
    """The additivity panel against the wild-type stability it has to assume."""
    path = Path("data/mavedb_paired/additivity_sweep.parquet")
    if not path.exists():
        print("additivity sweep not on disk; skipped")
        return
    write(
        "s10_additivity_sweep",
        "Table S10 · The additivity panel against the wild-type stability it assumes",
        pd.read_parquet(path).round(3),
        "Inverting the readout on measured single-mutant fitness needs the wild type's two energies, "
        "which the library's relative scores cannot supply. The energy route depends on the choice and "
        "the fitness route does not, because a monotone link is fitted either way.",
    )


def soft_numbers() -> None:
    """The numbers the test suite does not re-derive, so a reader can see exactly which they are.

    The Methods claims the paper is rendered from one registry; it also admits that a minority of the
    registry's entries are parsed out of a notebook's recorded output rather than recomputed. A claim
    like that is only worth making if the minority is listed, so this table lists it, built from the
    registry itself rather than from a hand-kept note.
    """
    claims = json.loads(Path("paper/results.json").read_text())
    rows = []
    for key, entry in claims.items():
        if entry["route"] != "notebook":
            continue
        notebook, what, printed = (entry["source"].split(" · ", 2) + ["", ""])[:3]
        rows.append(
            {
                "Number": key,
                "What it is": what,
                "Notebook": notebook,
                "Value": entry["value"],
                "Line of output it is read from": printed.removeprefix("printed as: "),
            }
        )
    write(
        "s6_soft_numbers",
        "Table S6 · The numbers parsed from a notebook's output rather than re-derived by the tests",
        pd.DataFrame(rows),
        "Every other number in the paper is recomputed from a stored artefact whenever the registry is "
        "rebuilt, or quoted from a named published table. These are reproducible by re-running the "
        "notebook named, which takes hours, and are the softest numbers in the paper. The notebooks "
        "print in Chinese, and each line is quoted exactly as recorded so that it can be found there.",
    )


def main() -> None:
    excluded_sets()
    configurations()
    held_out()
    competitor()
    kras_fitness()
    pocket_spatial_null()
    identifiability_simulation()
    additivity_sweep()
    soft_numbers()
    print(f"wrote the tables to {TABLES}")


if __name__ == "__main__":
    main()
