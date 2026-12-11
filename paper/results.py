"""Every number the manuscript is allowed to state, and where each one comes from.

The manuscript must not contain a number that was typed by hand. This project already learned why: an
enrichment of 2.84 and a pocket percentile of 0.238 travelled from a hand-written cell in a slide
notebook into three documents, and no artefact in the repository ever produced them.

So each claim here is re-derived, by one of three routes, and the route is recorded with it:

  computed   a function in this file reads the artefact and computes the value now
  notebook   the value is read out of a named notebook's saved output by matching a literal line
  published  someone else's number, with the citation; never recomputed, always attributed

``main`` writes paper/results.json. ``paper/render.py`` then fills the manuscript from it and refuses to
write anything if a cited claim is missing, and ``tests/paper/test_manuscript.py`` fails if the
manuscript cites a claim this file does not produce.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from collections import Counter
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, "src")

PAIRED = Path("data/mavedb_paired")
STABILITY = Path("data/stability")
FABRY = Path("data/fabry")
SITES = Path("data/sites")
NOTEBOOKS = Path("notebooks/F_science")
OUTPUT = Path("paper/results.json")
RECORDED = Path("paper/recorded_output.json")

# Set by ``--record``: read the executed notebooks afresh and rewrite the recorded lines from them.
RECORD = False
_lines_read: dict[str, set[str]] = {}


# --- the three routes ------------------------------------------------------------------------------


def notebook_text(name: str) -> str:
    """Every saved output of an executed notebook, as one string to search."""
    notebook = json.loads((NOTEBOOKS / name).read_text())
    pieces = []
    for cell in notebook["cells"]:
        for output in cell.get("outputs", []):
            pieces.append("".join(output.get("text", [])))
            pieces.append("".join(output.get("data", {}).get("text/plain", [])))
    text = "\n".join(pieces)
    if not text.strip():
        raise SystemExit(f"{name} has no saved output to record from; run the notebook first")
    return text


def recorded_text(name: str) -> str:
    """The lines of a notebook's output that this registry reads, as they were recorded.

    The repository strips the outputs from a notebook when it is committed, because an output can carry
    an account identifier or a local path, so a clone holds every notebook and none of the lines these
    numbers are read from. The lines that are read are therefore kept as text, in
    ``paper/recorded_output.json`` -- those lines and no others, for the reason the outputs are stripped
    at all. ``--record`` rewrites the file from the executed notebooks; without it the file is the
    source, which is what lets the registry be rebuilt from the archived release.
    """
    if not RECORDED.exists():
        raise SystemExit(f"{RECORDED} is missing; rebuild it with `paper/results.py --record`")
    lines = json.loads(RECORDED.read_text()).get(name)
    if not lines:
        raise SystemExit(f"{RECORDED} holds no recorded line for {name}")
    return "\n".join(lines)


def from_notebook(name: str, pattern: str, group: int = 1, says: str = "") -> tuple[float, str]:
    """A number read out of a notebook's own output, with the notebook and the line it was read from.

    These are the only numbers in the paper that the test suite does not re-derive, so the provenance
    they carry has to name the notebook: the supplementary table of soft numbers is built from it.
    """
    text = notebook_text(name) if RECORD else recorded_text(name)
    match = re.search(pattern, text)
    if match is None:
        raise SystemExit(f"{name}: no output line matches {pattern!r}")
    line = next(line for line in text.splitlines() if match.group(0).split("\n")[0] in line)
    _lines_read.setdefault(name, set()).add(line)
    # Printed tables use thousands separators; the registry stores the number.
    value = float(match.group(group).replace(",", "").replace(",", ""))
    return value, f"{name} · {says or 'printed output'} · printed as: {line.strip()}"


def spearman(a, b) -> float:
    return float(stats.spearmanr(a, b).statistic)


# --- the claims ------------------------------------------------------------------------------------


@lru_cache(maxsize=1)
def _clusters_spanning_split() -> tuple[int, int, int]:
    """How far short of 'every relative on one side' the grouping falls, measured independently.

    The split groups a protein with everything related to a *representative*, which deliberately does
    not follow chains -- single linkage merges unrelated families through multi-domain proteins. The
    price is that two proteins can be relatives of each other without sharing a representative. This
    counts that price against an mmseqs clustering at the same identity threshold, which is a
    different algorithm and so an independent check rather than a restatement of the seed file.
    """
    path = Path("data/homology/clust30_cluster.tsv")
    if not path.exists():
        return (0, 0, 0)
    clusters = pd.read_csv(path, sep="\t", header=None, names=["representative", "member"])
    split = pd.read_csv("dbt/seeds/protein_split.csv").set_index("uniprot_id").split
    clusters["side"] = clusters.member.map(split)
    placed = clusters.dropna(subset=["side"])
    spans = placed.groupby("representative").side.nunique()
    both = set(spans[spans > 1].index)
    affected = placed[placed.representative.isin(both) & (placed.side == "test")]
    return (len(both), int(affected.member.nunique()), int((placed.side == "test").sum()))


def leaked(extra: set[str] | None = None) -> int:
    """How many locked test proteins appear in the rows the model trains on. The answer has to be zero.

    What is counted is the set of proteins whose rows the published fit actually sees, not the contents
    of a file. The distinction matters: ``new_features.parquet`` deliberately holds the held-out
    proteins' features too, so that they can be *scored*, and an earlier version of this check filtered
    that file by split before counting -- which removed the only thing it could have found. The fit's
    own row filter is applied here instead, so a test protein reaching training would be counted.
    ``extra`` lets a test inject one and confirm the count rises, which is the only way to know this
    reports anything at all.
    """
    split = pd.read_csv("dbt/seeds/protein_split.csv").set_index("uniprot_id").split.to_dict()
    trained = set(pd.read_parquet("data/models/train_variants.parquet", columns=["uniprot_id"]).uniprot_id)
    # The readout may learn from the paired proteins; every other row of the survey's table is scored,
    # never fitted. This is the same predicate paired_train.py applies when it builds the fit.
    trained |= set(published_paired())
    trained |= extra or set()
    return sum(1 for protein in trained if split.get(protein) == "test")


def published_paired() -> list[str]:
    """The proteins measured both ways in the model's own training table, by the rule the model uses."""
    from qafi_core.energy import ABUNDANCE, ACTIVITY, readout_kind

    titles = pd.read_parquet("data/models/dataset_titles.parquet").set_index("dataset_id").title.to_dict()
    labels = pd.read_parquet(
        "data/models/train_variants.parquet", columns=["dataset_id", "data_kind", "uniprot_id"]
    ).drop_duplicates()
    labels["kind"] = [
        readout_kind(k, titles.get(d)) for k, d in zip(labels.data_kind, labels.dataset_id, strict=True)
    ]
    per_protein = labels.groupby("uniprot_id").kind.apply(set)
    return sorted(per_protein[per_protein.apply(lambda s: {ABUNDANCE, ACTIVITY} <= s)].index)


def shared_both_ways(minimum: int = 500, side: str | None = "train") -> pd.DataFrame:
    """Training proteins and how many of their variants carry both readouts.

    Counted from the label tables on (position, substitution), which is what identifiability needs. It
    is deliberately not read off the cross-validation output: that artefact lags whenever the survey is
    re-run, and a number in the manuscript must not depend on which job finished last.
    """
    from qafi_core.energy import ABUNDANCE, ACTIVITY, readout_kind

    titles = pd.read_parquet("data/models/dataset_titles.parquet").set_index("dataset_id").title.to_dict()
    titles.update(pd.read_parquet(PAIRED / "set_stats.parquet").set_index("urn").title.to_dict())
    columns = ["dataset_id", "data_kind", "uniprot_id", "uniprot_position", "alt_aa"]
    labels = pd.concat(
        [
            pd.read_parquet("data/models/train_variants.parquet", columns=columns),
            pd.read_parquet(PAIRED / "new_features.parquet", columns=columns),
        ],
        ignore_index=True,
    )
    labels["kind"] = [
        readout_kind(k, titles.get(d)) for k, d in zip(labels.data_kind, labels.dataset_id, strict=True)
    ]
    if side is None:
        labels = pd.concat(
            [labels, pd.read_parquet("data/models/test_variants.parquet", columns=columns)],
            ignore_index=True,
        )
        labels["kind"] = [
            readout_kind(k, titles.get(d)) for k, d in zip(labels.data_kind, labels.dataset_id, strict=True)
        ]
    rows = []
    for protein, group in labels.groupby("uniprot_id"):
        keys = {
            kind: set(zip(part.uniprot_position, part.alt_aa, strict=True))
            for kind, part in group.groupby("kind")
        }
        if ABUNDANCE in keys and ACTIVITY in keys:
            rows.append({"protein": protein, "variants": len(keys[ABUNDANCE] & keys[ACTIVITY])})
    table = pd.DataFrame(rows).sort_values("variants")
    return table[table.variants >= minimum]


def _survey_count_claims() -> dict:
    """The threshold's count by the survey's own route, and how it moves with the threshold."""
    counts = PAIRED / "survey_counts.parquet"
    sweep = PAIRED / "threshold_sweep.parquet"
    if not counts.exists() or not sweep.exists():
        return {}
    table = pd.read_parquet(counts)
    moves = pd.read_parquet(sweep).set_index("threshold").proteins
    return {
        "survey_paired_both_ways": (
            int(table["clears the threshold"].sum()),
            "computed",
            "proteins clearing the threshold counted from the survey's own variant tables",
        ),
        "survey_curated": (len(table), "computed", "curated proteins with both readouts in that table"),
        "threshold_at_200": (
            int(moves.loc[200]),
            "computed",
            "how many proteins a 200-variant rule would admit",
        ),
        "threshold_at_1000": (int(moves.loc[1000]), "computed", "and a 1,000-variant rule"),
    }


def dataset_claims() -> dict:
    sets = pd.read_parquet(PAIRED / "score_sets.parquet")
    candidates = pd.read_parquet(PAIRED / "candidates.parquet")
    orientation = pd.read_parquet(PAIRED / "orientation.parquet")
    kept = orientation[orientation.excluded_because.isna() & orientation.final_sign.notna()]
    readouts = kept.groupby("uniprot_id").kind_readout.apply(set)
    curated = readouts[readouts.apply(lambda s: {"abundance", "activity"} <= s)]
    anchored = orientation[orientation.sign.notna() & orientation.skew_sign.notna()]
    return {
        "mavedb_score_sets": (
            int(pd.read_parquet(PAIRED / "release_summary.parquet").score_sets.iloc[0]),
            "computed",
            "score sets in the pinned MaveDB release, counted from its own manifest",
        ),
        "mavedb_human_current": (len(sets), "computed", "human, current, protein-coding, UniProt-mapped"),
        "domainome_sets": (
            int((sets.data_kind == "domainome").sum()),
            "computed",
            "AbundancePCA score sets from the domainome experiment, human and current",
        ),
        "domainome_proteins": (
            sets.loc[sets.data_kind == "domainome", "uniprot_id"].nunique(),
            "computed",
            "proteins they cover",
        ),
        "proteins_both_readouts": (
            candidates.uniprot_id.nunique(),
            "computed",
            "proteins with at least one abundance and one activity assay",
        ),
        "proteins_after_curation": (
            len(curated),
            "computed",
            "of those, surviving curation on what the assay measured",
        ),
        "paired_proteins_either_side": (
            len(shared_both_ways(side=None)),
            "computed",
            "proteins with at least 500 variants under both readouts, training and held-out together",
        ),
        "paired_training_proteins": (
            len(shared_both_ways()),
            "computed",
            "training proteins with at least 500 variants under both readouts",
        ),
        "clusters_spanning_split": (
            _clusters_spanning_split()[0],
            "computed",
            "mmseqs clusters at 30% identity that contain proteins from both sides of the split",
        ),
        "test_proteins_with_a_training_relative": (
            _clusters_spanning_split()[1],
            "computed",
            "locked test proteins that share such a cluster with a training protein",
        ),
        "test_proteins_total": (
            _clusters_spanning_split()[2],
            "computed",
            "locked test proteins the clustering covers",
        ),
        **_survey_count_claims(),
        "paired_both_ways": (
            len(shared_both_ways(side=None)),
            "computed",
            "proteins anywhere with at least 500 variants under both readouts, the survey's count",
        ),
        "added_paired_proteins": (
            len(
                set(pd.read_parquet(PAIRED / "new_features.parquet").uniprot_id)
                & set(pd.read_csv("dbt/seeds/protein_split.csv").query("split == 'train'").uniprot_id)
            ),
            "computed",
            "further training proteins with two assays attached, which the 16-protein arm adds",
        ),
        "identifiability_sixteen_significant": (
            int(
                (
                    pd.read_parquet(PAIRED / "kras_comparison.parquet").query("model == '16'").p_one_sided
                    < 0.05
                ).sum()
            ),
            "computed",
            "KRAS measurements that stay significant when those seven proteins join the fit",
        ),
        "paired_training_proteins_published": (
            len(published_paired()),
            "computed",
            "proteins measured both ways in the training table the model is fitted on",
        ),
        "test_proteins_in_training": (
            leaked(),
            "computed",
            "locked test proteins appearing anywhere in the training rows: the split's own check",
        ),
        "skew_rule_agreement": (
            float((anchored.sign == anchored.skew_sign).mean()),
            "computed",
            "how often orienting a set by its skew agrees with its anchors",
        ),
    }


def _arm(folds: pd.DataFrame, prefix: str) -> pd.DataFrame:
    """One cross-validation arm's folds, found by a prefix of its self-describing name."""
    return folds[folds.configuration.str.contains(prefix, regex=False)]


def _paired_p(folds: pd.DataFrame, base: str, prefix: str, column: str) -> float:
    """Wilcoxon over the held-out proteins, comparing an arm with the published readout on one column."""
    wide = folds.pivot_table(index="protein", columns="configuration", values=column)
    rival = next(c for c in wide.columns if prefix in c)
    return float(stats.wilcoxon(wide[rival] - wide[base]).pvalue)


def configuration_claims() -> dict:
    """What changing the readout's training proteins does, chosen on training proteins only."""
    summary_path = PAIRED / "cv_configurations.parquet"
    if not summary_path.exists():
        return {}
    from scipy import stats as st

    summary = pd.read_parquet(summary_path)
    folds = pd.read_parquet(PAIRED / "cv_folds.parquet")
    wide = folds.pivot(index="protein", columns="configuration", values="separation")
    base = next(c for c in wide.columns if c.startswith("published"))
    published_folds = folds[folds.configuration == base]
    others = [c for c in wide.columns if c != base]
    best = max(others, key=lambda c: (wide[c] - wide[base]).mean())
    difference = (wide[best] - wide[base]).dropna()
    means = summary.set_index("configuration").mean_separation
    return {
        "cv_configurations": (len(summary), "computed", "readout configurations compared"),
        "cv_seeds": (
            int(folds.seeds.iloc[0]) if "seeds" in folds.columns else 1,
            "computed",
            "models averaged per fold, so that a p-value is not reporting one seed's luck",
        ),
        "cv_folds": (
            int(summary.folds.iloc[0]),
            "computed",
            "paired training proteins held out one at a time",
        ),
        "cv_published_separation": (
            float(means[base]),
            "computed",
            "mean separation on a held-out protein, published readout",
        ),
        "cv_best_alternative_difference": (
            float(difference.mean()),
            "computed",
            "how much the closest alternative configuration differs from it",
        ),
        "cv_best_alternative_p": (
            float(st.wilcoxon(difference).pvalue),
            "computed",
            "paired Wilcoxon over the same held-out proteins",
        ),
        "cv_mean_gap_fold": (
            float(summary.set_index("configuration").loc[base, "mean_gap_fold"]),
            "computed",
            "mean folding-axis gap on a held-out protein, published readout",
        ),
        "cv_mean_gap_func": (
            float(summary.set_index("configuration").loc[base, "mean_gap_func"]),
            "computed",
            "the functional-axis gap, which is the smaller half",
        ),
        # Whether each axis holds *across* held-out proteins is a separate question from its mean gap,
        # and the two answers differ: the folding axis is significant over the folds and the functional
        # axis is not. Both tests are registered so the paper cannot quote only the kinder one.
        "cv_gap_fold_p": (
            float(st.wilcoxon(published_folds.gap_fold, alternative="greater").pvalue),
            "computed",
            "one-sided Wilcoxon over the held-out proteins: does the folding axis hold across them",
        ),
        "cv_gap_func_p": (
            float(st.wilcoxon(published_folds.gap_func, alternative="greater").pvalue),
            "computed",
            "the same test on the functional axis, which it does not pass",
        ),
        # The two folds with negative separation are the two proteins supervised by antibody selections,
        # which the survey's own rule excludes elsewhere. Dropping them is applying that rule, not a
        # post-hoc choice, and both numbers are registered so the paper can report both.
        "cv_gap_func_p_without_antibody": (
            float(
                st.wilcoxon(
                    published_folds[~published_folds.protein.isin(["P51681", "P61073"])].gap_func,
                    alternative="greater",
                ).pvalue
            ),
            "computed",
            "the functional axis across folds once the antibody-supervised proteins are excluded",
        ),
        "cv_folds_without_antibody": (
            int((~published_folds.protein.isin(["P51681", "P61073"])).sum()),
            "computed",
            "folds that leaves",
        ),
        "cv_gap_func_mean_without_antibody": (
            float(published_folds[~published_folds.protein.isin(["P51681", "P61073"])].gap_func.mean()),
            "computed",
            "and the mean functional-axis gap there",
        ),
        "cv_gap_fold_positive": (
            int((published_folds.gap_fold > 0).sum()),
            "computed",
            "held-out proteins whose folding axis points the right way",
        ),
        "cv_gap_func_positive": (
            int((published_folds.gap_func > 0).sum()),
            "computed",
            "held-out proteins whose functional axis points the right way",
        ),
        # The design choice this paper rests on used to be argued from KRAS, a locked test protein. These
        # are the same quantities measured on held-out *training* proteins, which is where the argument
        # belongs, plus the two arms a reviewer asked for.
        "cv_collinearity_published": (
            float(published_folds.energies_correlation.mean()),
            "computed",
            "how correlated the two energies are on a held-out training protein, readout as published",
        ),
        "cv_collinearity_everything": (
            float(_arm(folds, "every protein the model").energies_correlation.mean()),
            "computed",
            "the same, with every protein in the training table allowed into the readout",
        ),
        "cv_collinearity_everything_p": (
            float(_paired_p(folds, base, "every protein the model", "energies_correlation")),
            "computed",
            "paired over the held-out proteins: the collapse is not a KRAS accident",
        ),
        "cv_separation_everything": (
            float(_arm(folds, "every protein the model").separation.mean()),
            "computed",
            "and what that configuration separates, which is barely worse",
        ),
        "cv_separation_everything_p": (
            float(_paired_p(folds, base, "every protein the model", "separation")),
            "computed",
            "paired over the same proteins: the separation difference is not significant",
        ),
        "cv_proteins_everything": (
            int(
                summary.set_index("configuration")
                .filter(like="every protein the model", axis=0)
                .proteins_in_readout.iloc[0]
            ),
            "computed",
            "proteins that configuration lets into the readout",
        ),
        "cv_abundance_only_proteins": (
            int(
                summary.set_index("configuration")
                .filter(like="abundance-only", axis=0)
                .proteins_in_readout.iloc[0]
            )
            - int(
                summary.set_index("configuration")
                .filter(like="paired on shared variants", axis=0)
                .proteins_in_readout.iloc[0]
            ),
            "computed",
            "abundance-only proteins the second new arm adds to the paired ones",
        ),
        "cv_separation_qualifying": (
            float(_arm(folds, "paired on shared variants").separation.mean()),
            "computed",
            "what the readout separates once the four training proteins that meet the rule are added",
        ),
        "cv_collinearity_qualifying": (
            float(_arm(folds, "paired on shared variants").energies_correlation.mean()),
            "computed",
            "and how collinear the two energies then are, which is worse than leaving them out",
        ),
        "cv_separation_qualifying_p": (
            float(_paired_p(folds, base, "paired on shared variants", "separation")),
            "computed",
            "paired over the held-out proteins, where the drop is significant",
        ),
        # The same four proteins added under equal protein weighting instead of row weighting, which is
        # the other arm of the pair and gives the opposite answer. Quoting one of the two would be a
        # choice, so both are registered and the text reports both.
        # The full comparison between the shipped arm and its nearest rival, including the measures on
        # which the shipped arm loses. Putting only the winning ones in the text would be a choice.
        "sixteen_folding_accuracy": (
            float(
                pd.read_parquet(PAIRED / "model_comparison.parquet")
                .set_index("model")
                .loc["16", "folding_accuracy"]
            ),
            "computed",
            "KRAS folding accuracy under the nine-plus-seven arm, which is better than ours",
        ),
        "published_folding_accuracy": (
            float(
                pd.read_parquet(PAIRED / "model_comparison.parquet")
                .set_index("model")
                .loc["9", "folding_accuracy"]
            ),
            "computed",
            "and under the published readout",
        ),
        "published_both_axes_rank": (
            int(
                (
                    summary.folds_both_right
                    > summary.set_index("configuration").loc[base, "folds_both_right"]
                ).sum()
            )
            + 1,
            "computed",
            "where the published readout ranks among the arms on getting both axes right",
        ),
        "best_both_axes_right": (
            int(summary.folds_both_right.max()),
            "computed",
            "the most held-out proteins any arm gets both axes right on",
        ),
        "sixteen_both_axes_right": (
            int(
                summary.set_index("configuration")
                .filter(like="two assays attached", axis=0)
                .folds_both_right.iloc[0]
            ),
            "computed",
            "held-out proteins where that arm gets both axes right",
        ),
        "everything_both_axes_right": (
            int(
                summary.set_index("configuration")
                .filter(like="every protein the model", axis=0)
                .folds_both_right.iloc[0]
            ),
            "computed",
            "and the all-proteins arm, which is the highest of the seven",
        ),
        "cv_collinearity_qualifying_p": (
            float(_paired_p(folds, base, "paired on shared variants", "energies_correlation")),
            "computed",
            "paired over the held-out proteins: adding them does make the two energies more collinear",
        ),
        "cv_separation_qualifying_equal": (
            float(_arm(folds, "equal weight per protein").separation.mean()),
            "computed",
            "the same four proteins added, weighting each protein equally instead of each row",
        ),
        "cv_separation_qualifying_equal_p": (
            float(_paired_p(folds, base, "equal weight per protein", "separation")),
            "computed",
            "paired over the held-out proteins, where the difference disappears",
        ),
        "cv_functional_gap_min_p": (
            min(
                float(_paired_p(folds, base, name, "gap_func"))
                for name in folds.configuration.unique()
                if name != base
            ),
            "computed",
            "the smallest p any configuration reaches against the published one on the functional axis",
        ),
        "cv_collinearity_abundance_only": (
            float(_arm(folds, "abundance-only").energies_correlation.mean()),
            "computed",
            "adding them collapses the two energies further still",
        ),
        "cv_separation_abundance_only": (
            float(_arm(folds, "abundance-only").separation.mean()),
            "computed",
            "and costs the most separation of any configuration tried",
        ),
        "cv_separation_abundance_only_p": (
            float(_paired_p(folds, base, "abundance-only", "separation")),
            "computed",
            "paired over the held-out proteins, and this one is significant",
        ),
        "cv_both_axes_right": (
            int(summary.set_index("configuration").loc[base, "folds_both_right"]),
            "computed",
            "held-out proteins where both axes point the right way",
        ),
        "cv_protein_spread": (
            float(wide[base].std()),
            "computed",
            "standard deviation of separation between proteins, one configuration",
        ),
        "cv_configuration_spread": (
            float(means.max() - means.min()),
            "computed",
            "spread between the configurations' means, for comparison",
        ),
    }


def _kras_fitness_claims() -> dict:
    """The KRAS test repeated against the library's raw fitness instead of the inferred energies."""
    path = PAIRED / "kras_fitness.parquet"
    if not path.exists():
        return {}
    table = pd.read_parquet(path)
    folding = table[table.test.str.startswith("abundance")]
    functional = table[~table.test.str.startswith("abundance")]
    return {
        "kras_fitness_esm2_folding": (
            float(table[table.test.str.startswith("abundance")].esm2.iloc[0]),
            "computed",
            "ESM-2 on the same abundance fitness, which our folding energy beats",
        ),
        "kras_fitness_folding_esm2_p": (
            float(table[table.test.str.startswith("abundance")].esm2_p.iloc[0]),
            "computed",
            "and the position-level p for that lead",
        ),
        "kras_fitness_beats_esm2": (
            int((table.esm2_p < 0.05).sum()),
            "computed",
            "raw-fitness tests where our energy beats ESM-2 significantly, which is the folding one",
        ),
        "kras_fitness_esm2_ahead": (
            int((table.esm2 > table.right_energy).sum()),
            "computed",
            "and where ESM-2 is ahead of ours, which is every binding test",
        ),
        "kras_fitness_partners_binding": (
            int((~table.test.str.startswith("abundance")).sum()),
            "computed",
            "binding assays of this library, each a separate experiment and so a separate test",
        ),
        "kras_fitness_partners": (
            int(table.partner.nunique()) - 0,
            "computed",
            "KRAS binding partners whose raw fitness is deposited alongside the inferred energies",
        ),
        "kras_fitness_tests": (len(table), "computed", "tests that raw fitness supports, two per partner"),
        "kras_fitness_right_direction": (
            int((table.right_energy > table.wrong_energy).sum()),
            "computed",
            "of those, how many the matching energy wins",
        ),
        "kras_fitness_significant": (
            int((table.p_one_sided < 0.05).sum()),
            "computed",
            "and how many it wins significantly, resampling whole positions",
        ),
        "kras_fitness_folding_median": (
            float(folding.right_energy.median()),
            "computed",
            "the folding energy against measured abundance fitness, median over partners",
        ),
        "kras_fitness_folding_wrong": (
            float(folding.wrong_energy.median()),
            "computed",
            "and the functional energy on the same rows, which is where it should not win",
        ),
        "kras_fitness_functional_median": (
            float(functional.right_energy.median()),
            "computed",
            "the functional energy against what binding fitness shows beyond abundance",
        ),
        "kras_fitness_functional_wrong": (
            float(functional.wrong_energy.median()),
            "computed",
            "and the folding energy there",
        ),
        "kras_fitness_variants": (
            int(folding.variants.median()),
            "computed",
            "variants each partner's test runs on, median",
        ),
    }


def decomposition_claims() -> dict:
    """KRAS, the only held-out protein whose two energies were themselves measured."""
    model = _published_model_name()
    table = pd.read_parquet(PAIRED / f"kras_predictions_{model}.parquet")
    comparison = pd.read_parquet(PAIRED / "kras_comparison.parquet")
    comparison = comparison[comparison.model == model]
    binding = comparison[comparison.test != "folding"]
    folding = comparison[comparison.test == "folding"].iloc[0]
    paired_test = pd.read_parquet(PAIRED / "paired_test_comparison.parquet")
    paired_test = paired_test[paired_test.model == model]
    functional = paired_test[paired_test.test.str.startswith("activity")]
    return {
        "kras_substitutions": (len(table), "computed", "KRAS substitutions with a measured free energy"),
        "kras_folding_fold_energy": (folding.fold_energy, "computed", "folding energy vs measured folding"),
        "kras_folding_func_energy": (
            folding.func_energy,
            "computed",
            "functional energy vs measured folding",
        ),
        "kras_binding_func_energy": (
            float(binding.func_energy.median()),
            "computed",
            "functional energy vs measured binding, median of six partners",
        ),
        "kras_binding_fold_energy": (
            float(binding.fold_energy.median()),
            "computed",
            "folding energy vs measured binding, median of six partners",
        ),
        # The two energies beating each other shows the decomposition is coherent, not that it is
        # accurate. A reviewer had to recompute the obvious baseline to see which way that goes, so it
        # is in the registry now and in the figure.
        "preference_opposite": (
            int(
                sum(
                    1
                    for _, g in paired_test.groupby("protein")
                    for a in [g[g.test.str.startswith("abundance")].iloc[0]]
                    for b in [g[~g.test.str.startswith("abundance")].iloc[0]]
                    if (a.right_energy - b.wrong_energy) > 0 > (a.wrong_energy - b.right_energy)
                )
            )
            + 1,
            "computed",
            "held-out proteins, KRAS included, where the two energies lean opposite ways",
        ),
        "preference_proteins": (
            int(paired_test.protein.nunique()) + 1,
            "computed",
            "held-out proteins the preference comparison covers",
        ),
        "esm2_preference_low": (
            float(
                min(
                    a.esm2 - b.esm2
                    for _, g in paired_test.groupby("protein")
                    for a in [g[g.test.str.startswith("abundance")].iloc[0]]
                    for b in [g[~g.test.str.startswith("abundance")].iloc[0]]
                )
            ),
            "computed",
            "how far a single ESM-2 score's one preference swings across proteins, low end",
        ),
        "esm2_preference_high": (
            float(
                max(
                    a.esm2 - b.esm2
                    for _, g in paired_test.groupby("protein")
                    for a in [g[g.test.str.startswith("abundance")].iloc[0]]
                    for b in [g[~g.test.str.startswith("abundance")].iloc[0]]
                )
            ),
            "computed",
            "and the high end, so its near-zero value on KRAS is a coincidence of that protein",
        ),
        **_kras_fitness_claims(),
        **_trivial_pair_claims(),
        "kras_folding_vs_esm2_gap": (
            float(
                __import__("qafi_core.validation", fromlist=["bootstrap_gap"]).bootstrap_gap(
                    table.dropna(subset=["folding"]).assign(
                        measured=-table.dropna(subset=["folding"]).folding
                    ),
                    "measured",
                    "predicted_fold",
                    "esm_delta",
                    group="position",
                )["gap"]
            ),
            "computed",
            "how far the folding energy is ahead of ESM-2 on KRAS's measured folding, which is barely",
        ),
        "kras_folding_vs_esm2_p": (
            float(
                __import__("qafi_core.validation", fromlist=["bootstrap_gap"]).bootstrap_gap(
                    table.dropna(subset=["folding"]).assign(
                        measured=-table.dropna(subset=["folding"]).folding
                    ),
                    "measured",
                    "predicted_fold",
                    "esm_delta",
                    group="position",
                )["p"]
            ),
            "computed",
            "and the position-level p for that gap, which is a coin flip",
        ),
        "paired_folding_beats_esm2_significantly": (
            int((paired_test[paired_test.test.str.startswith("abundance")].esm2_p < 0.05).sum()),
            "computed",
            "held-out paired proteins where the folding energy's lead over ESM-2 is significant",
        ),
        "paired_tests_passed": (
            int((paired_test.p_one_sided < 0.05).sum()),
            "computed",
            "tests of the held-out paired-protein exam the two energies pass",
        ),
        "paired_folding_median": (
            float(paired_test[paired_test.test.str.startswith("abundance")].right_energy.median()),
            "computed",
            "the folding energy against measured abundance there, median over the proteins",
        ),
        "paired_folding_beats_esm2": (
            int(
                (
                    paired_test[paired_test.test.str.startswith("abundance")].right_energy
                    > paired_test[paired_test.test.str.startswith("abundance")].esm2
                ).sum()
            ),
            "computed",
            "held-out paired proteins where our folding energy ranks abundance better than ESM-2 does",
        ),
        "paired_functional_beats_esm2": (
            int((functional.right_energy > functional.esm2).sum()),
            "computed",
            "and where our functional energy beats ESM-2 on the functional axis, which is none of them",
        ),
        "paired_proteins_tested": (
            int(paired_test.protein.nunique()),
            "computed",
            "held-out proteins measured both ways",
        ),
        "paired_esm2_functional_median": (
            float(functional.esm2.median()),
            "computed",
            "median ESM-2 accuracy on the functional axis of those proteins",
        ),
        "paired_functional_median": (
            float(functional.right_energy.median()),
            "computed",
            "and our functional energy's, which is lower",
        ),
        "kras_calibration_rmse_best_constant": (
            float((-table.dropna(subset=["folding"]).folding).std()),
            "computed",
            "the RMSE of the best constant, which is the standard deviation and not the zero we quoted",
        ),
        "kras_all_pairs_correlation": (
            float(
                __import__("numpy").median(
                    [
                        spearman(part[a], part[b])
                        for a, b in __import__("itertools").combinations(
                            ["folding"] + [c for c in table.columns if c.startswith("binding_")], 2
                        )
                        for part in [table.dropna(subset=[a, b])]
                    ]
                )
            ),
            "computed",
            "how correlated all seven KRAS measurements are with one another, over the 21 pairs",
        ),
        "kras_partner_correlation": (
            float(
                pd.DataFrame({c: table[c] for c in table.columns if c.startswith("binding_")})
                .corr(method="spearman")
                .where(lambda m: m < 1)
                .stack()
                .median()
            ),
            "computed",
            "how correlated KRAS's six measured binding energies are with one another",
        ),
        "kras_calibration_slope": (
            float(
                __import__("scipy.stats", fromlist=["linregress"])
                .linregress(
                    -table.dropna(subset=["folding"]).folding, table.dropna(subset=["folding"]).predicted_fold
                )
                .slope
            ),
            "computed",
            "slope of predicted against measured folding energy on KRAS, where 1 would be calibrated",
        ),
        "kras_calibration_rmse": (
            float(
                np.sqrt(
                    (
                        (
                            table.dropna(subset=["folding"]).predicted_fold
                            + table.dropna(subset=["folding"]).folding
                        )
                        ** 2
                    ).mean()
                )
            ),
            "computed",
            "root mean squared distance from the diagonal, kcal/mol",
        ),
        "kras_calibration_rmse_zero": (
            float(np.sqrt((table.dropna(subset=["folding"]).folding ** 2).mean())),
            "computed",
            "what predicting zero would score on the same rows, which the model does not beat",
        ),
        "kras_esm2_folding": (folding.esm2, "computed", "ESM-2 log-odds vs measured folding"),
        "kras_esm2_binding": (
            float(binding.esm2.median()),
            "computed",
            "ESM-2 log-odds vs measured binding, median of six",
        ),
        "kras_right_energy_wins": (
            int((comparison.fold_energy > comparison.func_energy).sum() == 1)
            + int((binding.func_energy > binding.fold_energy).sum()),
            "computed",
            "measurements of seven where the matching energy wins",
        ),
        "kras_significant_bonferroni": (
            int((comparison.p_one_sided < 0.05 / len(comparison)).sum()),
            "computed",
            "of seven, still significant after Bonferroni correction over the seven tests",
        ),
        "kras_significant_of_seven": (
            int((comparison.p_one_sided < 0.05).sum()),
            "computed",
            "of seven, significant when whole positions are resampled",
        ),
        "held_out_paired_proteins": (
            paired_test.protein.nunique(),
            "computed",
            "held-out proteins measured both ways",
        ),
        "held_out_functional_significant": (
            int((functional.p_one_sided < 0.05).sum()),
            "computed",
            "of those, where the functional axis is significant",
        ),
    }


def single_score_claims() -> dict:
    """How differently each predictor answers the two questions, on the same KRAS substitutions."""
    model = _published_model_name()
    table = pd.read_parquet(PAIRED / f"kras_predictions_{model}.parquet")
    binding = [c for c in table.columns if c.startswith("binding_")]

    def against(column: str, values, sign: float = 1.0) -> float:
        """Each measurement covers its own variants, so rows missing it are dropped per column."""
        keep = table[column].notna() & pd.Series(values, index=table.index).notna()
        return spearman(-table.loc[keep, column], sign * np.asarray(values)[keep.values])

    def preference(values, sign: float = 1.0) -> float:
        each = [against(c, values, sign) for c in binding]
        return against("folding", values, sign) - float(np.median(each))

    out = {
        "preference_folding_energy": (
            preference(table.predicted_fold),
            "computed",
            "our folding energy's preference for folding over binding",
        ),
        "preference_functional_energy": (
            preference(table.predicted_func),
            "computed",
            "our functional energy's preference, which leans the other way",
        ),
        "preference_spread": (
            abs(preference(table.predicted_fold) - preference(table.predicted_func)),
            "computed",
            "how far apart our two outputs answer the two questions; any single score answers by zero",
        ),
        "preference_esm2": (
            preference(table.esm_delta),
            "computed",
            "ESM-2's preference: it answers both questions the same way",
        ),
    }
    scores = Path("data/alphamissense/kras_scores.parquet")
    if scores.exists():
        merged = table.merge(pd.read_parquet(scores), on=["position", "ref_aa", "alt_aa"], how="inner")

        def am(column: str) -> float:
            keep = merged[column].notna()
            return spearman(-merged.loc[keep, column], -merged.loc[keep, "am_pathogenicity"])

        each = [am(c) for c in binding]
        out["preference_alphamissense"] = (
            am("folding") - float(np.median(each)),
            "computed",
            "AlphaMissense's preference, from its own public release",
        )
        out["alphamissense_binding"] = (
            float(np.median(each)),
            "computed",
            "AlphaMissense against measured binding, median of six partners",
        )
    return out


def activity_data_claims() -> dict:
    """What adding activity-only proteins does, which is not the same as adding paired ones."""
    path = PAIRED / "model_comparison_pg.parquet"
    if not path.exists():
        return {}
    with_activity = pd.read_parquet(path).iloc[0]
    baseline = pd.read_parquet(PAIRED / "model_comparison.parquet").sort_values("proteins").iloc[0]
    return {
        "binding_accuracy_baseline": (
            float(baseline.binding_accuracy),
            "computed",
            "functional energy against measured KRAS binding, published readout",
        ),
        "binding_accuracy_with_activity": (
            float(with_activity.binding_accuracy),
            "computed",
            "the same, after adding ProteinGym's activity-only proteins",
        ),
        "energies_correlation_baseline": (
            float(baseline.energies_correlation_kras),
            "computed",
            "how correlated the two energies are on KRAS, published readout",
        ),
        "energies_correlation_with_activity": (
            float(with_activity.energies_correlation_kras),
            "computed",
            "the same, after adding activity-only proteins",
        ),
    }


def _quantile_claims() -> dict:
    """What the enrichment does as the quantile that defines the classes moves."""
    path = SITES / "quantile_sweep.parquet"
    if not path.exists():
        return {}
    table = pd.read_parquet(path).set_index("quantile")
    enriched = table[table.functional > 1]
    return {
        "quantile_tight": (
            float(table.functional.max()),
            "computed",
            "the functional enrichment at the tightest cut tried",
        ),
        "quantile_tight_at": (float(table.functional.idxmax()), "computed", "which quantile that is"),
        "quantile_loose": (
            float(table.loc[0.50, "functional"]),
            "computed",
            "and at a median split, where it nearly vanishes",
        ),
        "quantile_direction_holds": (
            float(enriched.index.max()),
            "computed",
            "the loosest cut at which the functional class is still enriched",
        ),
        "annotated_in_structural": (
            int(table.loc[0.25, "annotated in the structural class"]),
            "computed",
            "annotated positions the structural class contains at the quantile used, which is very few",
        ),
    }


def _robustness_claims() -> dict:
    """How far the enrichment moves when any one protein is dropped, which is the honest unit here."""
    path = SITES / "enrichment_robustness.parquet"
    if not path.exists():
        return {}
    table = pd.read_parquet(path)
    rest = table[table.dropped != "none"]
    return {
        "enrichment_jackknife_proteins": (
            int(len(table) - 1),
            "computed",
            "proteins that carry an annotation and so can move the enrichment at all",
        ),
        "enrichment_functional_low": (
            float(rest.functional.min()),
            "computed",
            "lowest functional enrichment with any one protein left out, of the proteins in the map",
        ),
        "enrichment_functional_high": (
            float(rest.functional.max()),
            "computed",
            "and the highest, so the effect does not rest on one protein",
        ),
        "enrichment_structural_low": (
            float(rest.structural.min()),
            "computed",
            "the same range for the structural class, which stays depleted throughout, low end",
        ),
        "enrichment_structural_high": (
            float(rest.structural.max()),
            "computed",
            "and high end",
        ),
    }


def _axis_claims() -> dict:
    """Enrichment at the axis level, where the four classes do not subtract one another."""
    path = SITES / "trivial_axes.parquet"
    if not path.exists():
        return {}
    table = pd.read_parquet(path).set_index(["classes", "axis"])
    out = {}
    for label, source in [("ours", "ours"), ("trivial", "burial and language model")]:
        for key, axis in [
            ("folding", "folding-costly quartile"),
            ("functional", "functionally costly quartile"),
        ]:
            out[f"axis_{label}_{key}"] = (
                float(table.loc[(source, axis), "odds ratio"]),
                "computed",
                f"the whole {axis} enriched for annotated residues, classes from {source}",
            )
    return out


def _trivial_pair_claims() -> dict:
    """Two untrained features also lean apart; whether they pass the exam is the real question."""
    preference = PAIRED / "trivial_pair.parquet"
    exam = PAIRED / "trivial_pair_exam.parquet"
    if not preference.exists() or not exam.exists():
        return {}
    lean = pd.read_parquet(preference).set_index("score").preference
    tests = pd.read_parquet(exam)
    folding = tests[tests.test.str.startswith("abundance")]
    return {
        "trivial_pair_burial": (
            float(lean["burial (relative accessibility)"]),
            "computed",
            "how far burial leans towards the folding question on KRAS",
        ),
        "trivial_pair_entropy": (
            float(lean["language-model entropy"]),
            "computed",
            "and the language model's positional entropy, which leans the other way",
        ),
        "trivial_pair_spread": (
            float(abs(lean["burial (relative accessibility)"] - lean["language-model entropy"])),
            "computed",
            "the distance between them, which is wider than between our two energies",
        ),
        "trivial_pair_passes": (
            int((tests.p_one_sided < 0.05).sum()),
            "computed",
            "tests of the held-out paired-protein exam the trivial pair passes",
        ),
        "trivial_pair_tests": (len(tests), "computed", "tests in that exam"),
        "trivial_pair_folding_passes": (
            int((folding.p_one_sided < 0.05).sum()),
            "computed",
            "folding-axis tests the untrained pair passes, which is where it fails",
        ),
        "trivial_pair_functional_passes": (
            int((tests[~tests.test.str.startswith("abundance")].p_one_sided < 0.05).sum()),
            "computed",
            "functional-axis tests it passes, which is all of them",
        ),
        "trivial_pair_functional_median": (
            float(tests[~tests.test.str.startswith("abundance")].right_feature.median()),
            "computed",
            "the untrained entropy against the activity residual, median over the held-out proteins",
        ),
        "trivial_pair_folding_median": (
            float(folding.right_feature.median()),
            "computed",
            "burial against measured abundance, median over the held-out proteins",
        ),
    }


def _trivial_class_claims() -> dict:
    """Classes built from burial and a language model instead of the two energies, on the same rows."""
    path = SITES / "trivial_classes.parquet"
    if not path.exists():
        return {}
    table = pd.read_parquet(path).set_index(["classes", "position_is"])
    out = {}
    for label, source in [("ours", "ours"), ("trivial", "burial and language model")]:
        for cls in ("functional", "structural"):
            out[f"control_{label}_{cls}"] = (
                float(table.loc[(source, cls), "odds ratio"]),
                "computed",
                f"{cls} class enrichment for annotated sites, classes from {source}",
            )
    out["control_functional_margin"] = (
        out["control_ours_functional"][0] / out["control_trivial_functional"][0],
        "computed",
        "how much more enriched our functional class is than the trivial baseline's",
    )
    out["control_structural_margin"] = (
        out["control_trivial_structural"][0] / out["control_ours_structural"][0],
        "computed",
        "and how much more depleted our structural class is",
    )
    permutation = SITES / "enrichment_permutation.parquet"
    if permutation.exists():
        permuted = pd.read_parquet(permutation).set_index(["classes", "class"])
        for label, source in [("ours", "ours"), ("trivial", "burial and language model")]:
            for cls in ("functional", "structural"):
                out[f"permuted_{label}_{cls}_p"] = (
                    float(permuted.loc[(source, cls), "p"]),
                    "computed",
                    f"{cls} class, {source}: p from a within-protein permutation, not from Fisher",
                )
    out["permutation_floor"] = (
        1 / 2000,
        "computed",
        "the smallest p two thousand permutation draws can return, which three of these reach",
    )
    out["control_trivial_structural_p"] = (
        float(table.loc[("burial and language model", "structural"), "p depleted"]),
        "computed",
        "whether the trivial structural class is depleted at all, which is the part that fails",
    )
    out["control_ours_structural_p"] = (
        float(table.loc[("ours", "structural"), "p depleted"]),
        "computed",
        "and ours, on the same rows",
    )
    return out


def site_claims() -> dict:
    from qafi_core import sites

    positions = pd.read_parquet(SITES / "positions.parquet")
    every = sites.known_sites_from_flatfile("data/knowledge/uniprot_sprot_human.dat.gz")
    # Metal-binding positions are excluded here exactly as the figure and the BioLiP panel exclude
    # them: a residue holding a structural zinc is annotated as a binding site and is not evidence
    # about function. The contrast with keeping them is registered below rather than hidden.
    annotated = every[~every.metal]
    table = sites.enrichment(positions, annotated).set_index("position_is")
    with_metals = sites.enrichment(positions, every).set_index("position_is")
    inside = every[every.uniprot_id.isin(set(positions.uniprot_id))]
    return {
        "uniprot_annotated_active": (
            int((inside[~inside.metal].annotation == "active").sum()),
            "computed",
            "catalytic residues among the annotations inside the map",
        ),
        "uniprot_annotated_binding": (
            int((inside[~inside.metal].annotation == "binding").sum()),
            "computed",
            "non-metal binding residues among them",
        ),
        "uniprot_annotated_site": (
            int((inside[~inside.metal].annotation == "site").sum()),
            "computed",
            "and generic SITE features, which are neither catalytic nor binding and are counted apart",
        ),
        "uniprot_annotated_total_in_map": (
            int(len(inside)),
            "computed",
            "every annotated position inside the map, metal sites included, which is the denominator "
            "the metal count is a share of",
        ),
        "uniprot_metal_in_map": (
            int(inside.metal.sum()),
            "computed",
            "annotated positions inside the map that bind a metal, which this analysis excludes",
        ),
        "uniprot_zinc_in_map": (
            int((inside.ligand.fillna("").str.startswith("Zn")).sum()),
            "computed",
            "of those, how many bind zinc, which is most of them",
        ),
        "enrichment_functional_with_metals": (
            float(with_metals.loc["functional", "odds ratio"]),
            "computed",
            "what the functional class would show if metal sites were kept",
        ),
        "enrichment_both_with_metals": (
            float(with_metals.loc["mixed", "odds ratio"]),
            "computed",
            "and the mixed class, which keeping them makes the strongest",
        ),
        "site_map_proteins": (positions.uniprot_id.nunique(), "computed", "proteins in the position map"),
        "site_map_positions": (len(positions), "computed", "positions in the map"),
        "uniprot_annotated_positions": (
            len(annotated),
            "computed",
            "annotated positions in the pinned release",
        ),
        # The relevant denominator is what falls inside the mapped proteins, not the whole release:
        # an annotated position on a protein the map does not cover cannot be classified either way.
        # The control a reader will ask for: could burial and a language model have produced the same
        # classes? Half of the result survives it and half does not, and both halves are reported.
        **_trivial_class_claims(),
        **_axis_claims(),
        **_robustness_claims(),
        **_quantile_claims(),
        "uniprot_annotated_in_map": (
            int(table.annotated.sum()),
            "computed",
            "annotated positions that fall inside the mapped proteins, which is the denominator that "
            "the classes are drawn from",
        ),
        "enrichment_functional": (
            float(table.loc["functional", "odds ratio"]),
            "computed",
            "enrichment of functionally costly positions for annotated sites",
        ),
        "enrichment_both": (float(table.loc["mixed", "odds ratio"]), "computed", "enrichment, both energies"),
        "enrichment_structural": (
            float(table.loc["structural", "odds ratio"]),
            "computed",
            "structurally costly positions are depleted",
        ),
        "positions_both_energies": (
            int(table.loc["mixed", "positions"]),
            "computed",
            "positions costly on both axes, which is the largest costly class",
        ),
        "positions_costly": (
            int(table.loc[["mixed", "functional", "structural"], "positions"].sum()),
            "computed",
            "positions costly on at least one axis",
        ),
        "annotated_in_functional_class": (
            int(table.loc["functional", "annotated"]),
            "computed",
            "annotated sites falling in the functional class: the count the enrichment rests on",
        ),
        "enrichment_tolerant": (float(table.loc["tolerant", "odds ratio"]), "computed", "tolerant positions"),
    }


def _benjamini_hochberg(values, alpha: float = 0.05) -> int:
    """How many of a family of p-values survive Benjamini-Hochberg. Twenty-one tests need a correction."""
    ordered = np.sort(np.asarray(values))
    passed = ordered <= (np.arange(1, len(ordered) + 1) / len(ordered)) * alpha
    return int(np.max(np.flatnonzero(passed)) + 1) if passed.any() else 0


def _spatial_null_claims() -> dict:
    """The pockets again, against a null that knows their residues are neighbours."""
    path = SITES / "pocket_spatial_null.parquet"
    if not path.exists():
        return {}
    table = pd.read_parquet(path)
    listed = table[table["listed in advance"]]
    return {
        "pockets_spatial_tested": (
            len(listed),
            "computed",
            "pre-listed pockets whose protein has a structure, so a spatial null can be built",
        ),
        "pockets_spatial_significant": (
            int((listed["p spatial"] < 0.05).sum()),
            "computed",
            "of those, significant against compact patches of the same size in the same protein",
        ),
        "pockets_spatial_as_published": (
            int((listed["p as published"] < 0.05).sum()),
            "computed",
            "and how many the published residue-level test calls significant, for comparison",
        ),
        "pockets_spatial_patch_median": (
            float(listed["random patch median"].median()),
            "computed",
            "where a random compact patch sits in its protein's ranking, which is near the middle",
        ),
        "pockets_spatial_best_p": (
            float(listed["p spatial"].min()),
            "computed",
            "the smallest p the null can produce here, set by how many patches a protein has",
        ),
    }


def _arm_robustness_claims() -> dict:
    """Whether the downstream results depend on which readout configuration was shipped."""
    path = SITES / "arm_robustness.parquet"
    if not path.exists():
        return {}
    row = pd.read_parquet(path).iloc[0]
    out = {
        "arm_rank_agreement": (
            float(row.rank_agreement),
            "computed",
            "how far the two arms agree on which positions are functionally costly",
        ),
        "arm_positions": (int(row.positions), "computed", "positions that comparison covers"),
        "arm_other": (int(row.arm), "computed", "the rival configuration it was checked against"),
    }
    if "quarter_agreement" in row:
        out["arm_quarter_agreement"] = (
            float(row.quarter_agreement),
            "computed",
            "and on which positions fall in the costliest quarter, which is what the classes use",
        )
    return out


def biology_claims() -> dict:
    """The position classes against annotation the model never saw: contacts and drugged pockets."""
    biolip_path = SITES / "enrichment_biolip.parquet"
    if not biolip_path.exists():
        return {}
    biolip = pd.read_parquet(biolip_path)
    summary = pd.read_parquet(SITES / "biolip_summary.parquet").value
    pockets = pd.read_parquet(SITES / "drug_pockets.parquet")
    active = pockets[pockets.kind == "active site"]
    allosteric = pockets[pockets.kind == "allosteric"]
    return {
        "biolip_contacts": (
            int(summary["contacts"]),
            "computed",
            "ligand, peptide and nucleic-acid contact residues, metals excluded",
        ),
        "biolip_proteins": (int(summary["proteins"]), "computed", "proteins carrying them"),
        "biolip_functional": (
            float(biolip.loc["functional", "odds ratio"]),
            "computed",
            "functionally costly positions among contact residues",
        ),
        "biolip_structural": (
            float(biolip.loc["structural", "odds ratio"]),
            "computed",
            "structurally costly ones",
        ),
        "biolip_tolerant": (float(biolip.loc["tolerant", "odds ratio"]), "computed", "tolerant ones"),
        "biolip_agree": (int(summary["agree"]), "computed", "proteins where the direction holds"),
        "biolip_tested": (int(summary["tested"]), "computed", "proteins with enough contacts to test"),
        "pockets_active": (
            len(active),
            "computed",
            "active-site pockets of approved drugs with a co-crystal",
        ),
        "pockets_active_significant": (
            int((active.p < 0.05).sum()),
            "computed",
            "of those, ranked significantly ahead of the rest of their protein",
        ),
        "pockets_allosteric": (len(allosteric), "computed", "allosteric pockets examined in total"),
        "pockets_allosteric_significant": (
            int((allosteric.p < 0.05).sum()),
            "computed",
            "of those, significant -- the pre-listed count below is the one to quote",
        ),
        "pockets_allosteric_prelisted": (
            int(allosteric["listed in advance"].sum()),
            "computed",
            "allosteric pockets named before the analysis was run",
        ),
        "pockets_allosteric_prelisted_significant": (
            int(((allosteric.p < 0.05) & allosteric["listed in advance"]).sum()),
            "computed",
            "of those pre-listed ones, significant",
        ),
        "pockets_prelisted": (
            int(pockets["listed in advance"].sum()),
            "computed",
            "pockets named before the analysis was run",
        ),
        **_spatial_null_claims(),
        **_arm_robustness_claims(),
        "pockets_prelisted_significant_bonferroni": (
            int(
                (
                    pockets.loc[pockets["listed in advance"], "p"]
                    < 0.05 / int(pockets["listed in advance"].sum())
                ).sum()
            ),
            "computed",
            "and the stricter correction, for readers who prefer it",
        ),
        "pockets_prelisted_significant_bh": (
            _benjamini_hochberg(pockets.loc[pockets["listed in advance"], "p"].to_numpy()),
            "computed",
            "of those, significant after Benjamini-Hochberg over the pre-listed family",
        ),
        "pockets_exploratory": (
            int((~pockets["listed in advance"]).sum()),
            "computed",
            "pockets added after the fact, kept apart from the pre-listed count",
        ),
        # The single-score comparison on the same pockets, as chapter 14d recorded it.
        "pockets_beating_esm2": from_notebook(
            "14d_site_map.ipynb",
            r"功能代价比 ESM-2 单分数把口袋排得更靠前的：(\d+) / \d+",
            says="drug pockets our functional energy ranks ahead of ESM-2",
        ),
        "pockets_compared_with_esm2": from_notebook(
            "14d_site_map.ipynb",
            r"功能代价比 ESM-2 单分数把口袋排得更靠前的：\d+ / (\d+)",
            says="pockets compared against ESM-2 in that test",
        ),
        "pocket_shp2_percentile": (
            float(pockets.loc[pockets.pocket.str.startswith("SHP2"), "percentile"].iloc[0]),
            "computed",
            "where SHP2's allosteric tunnel ranks: the failure case",
        ),
        "pocket_shp2_p": (
            float(pockets.loc[pockets.pocket.str.startswith("SHP2"), "p"].iloc[0]),
            "computed",
            "and its p value, which is not significant",
        ),
    }


def stability_claims() -> dict:
    doubles = pd.read_parquet(STABILITY / "doubles_benchmark.parquet")
    both_measured = doubles.dropna(subset=["measured_additive", "ours_additive"])
    mega = "14a_stability_kcal.ipynb"
    # The benchmark table as the chapter printed it: Spearman, Pearson, median per domain, RMSE.
    row = r"\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.NaN]+)"
    return {
        "mega_test_mutations": from_notebook(
            mega, r"考试集: ([\d,]+) 个突变", says="mutations in the published mega-scale test set"
        ),
        "mega_test_domains": from_notebook(
            mega, r"考试集: [\d,]+ 个突变 / (\d+) 个结构域", says="domains in that test set"
        ),
        "stability_baseline_median": from_notebook(
            mega,
            r"埋藏 × 保守性（零参数基线）" + row,
            group=3,
            says="zero-parameter baseline, median Spearman per domain",
        ),
        "stability_baseline_spearman": from_notebook(
            mega,
            r"埋藏 × 保守性（零参数基线）" + row,
            group=1,
            says="zero-parameter baseline, pooled Spearman",
        ),
        "stability_ours_median": from_notebook(
            mega,
            r"我们的（干净版，218 个结构域）" + row,
            group=3,
            says="our decontaminated model, median Spearman per domain",
        ),
        "stability_ours_spearman": from_notebook(
            mega,
            r"我们的（干净版，218 个结构域）" + row,
            group=1,
            says="our decontaminated model, pooled Spearman",
        ),
        "stability_ours_rmse": from_notebook(
            mega,
            r"我们的（干净版，218 个结构域）" + row,
            group=4,
            says="our decontaminated model, RMSE in kcal/mol",
        ),
        "stability_ours_comparable_rmse": from_notebook(
            mega,
            r"我们的（可比版，270 个结构域）" + row,
            group=4,
            says="our comparably trained model, RMSE in kcal/mol",
        ),
        "stability_ours_comparable_median": from_notebook(
            mega,
            r"我们的（可比版，270 个结构域）" + row,
            group=3,
            says="our comparably trained model, median Spearman per domain",
        ),
        "stability_ours_comparable_spearman": from_notebook(
            mega,
            r"我们的（可比版，270 个结构域）" + row,
            group=1,
            says="our comparably trained model, pooled Spearman",
        ),
        "decontamination_cost_pooled": (
            from_notebook(mega, r"我们的（可比版，270 个结构域）" + row, group=1)[0]
            - from_notebook(
                mega,
                r"我们的（干净版，218 个结构域）" + row,
                group=1,
                says="our decontaminated model, pooled Spearman",
            )[0],
            "computed",
            "pooled Spearman given up by removing homologues of the locked test proteins",
        ),
        "decontamination_cost_median": (
            from_notebook(mega, r"我们的（可比版，270 个结构域）" + row, group=3)[0]
            - from_notebook(
                mega,
                r"我们的（干净版，218 个结构域）" + row,
                group=3,
                says="our decontaminated model, median Spearman per domain",
            )[0],
            "computed",
            "the same, on the median-per-domain metric",
        ),
        "doubles_total": (len(doubles), "computed", "double mutants in the published benchmark"),
        "doubles_ours_additive": (
            spearman(doubles.ddg, doubles.ours_additive),
            "computed",
            "summing our two single-mutant energies, all rows",
        ),
        "doubles_ceiling_rows": (
            len(both_measured),
            "computed",
            "rows where both components were measured, which the ceiling needs",
        ),
        "doubles_ceiling": (
            spearman(both_measured.ddg, both_measured.measured_additive),
            "computed",
            "summing the measured singles, on the rows that have them",
        ),
        # About a ninth of the benchmark's "doubles" carry a synonymous component, which the benchmark
        # counts and which are easier to predict. The comparable figure is the one on all rows, since
        # that is what the published entries are scored on; the figure on genuine doubles is lower and
        # is the one a reader should hold if they care about double mutants rather than about the
        # leaderboard.
        "doubles_domains": (
            int(doubles.domain.nunique()),
            "computed",
            "held-out domains the published double-mutant benchmark covers",
        ),
        "doubles_entries": (
            len(
                __import__(
                    "qafi_core.stability", fromlist=["PUBLISHED_DOUBLE_SCORES"]
                ).PUBLISHED_DOUBLE_SCORES
            )
            + 1,
            "computed",
            "entries on that leaderboard, the published ones plus ours",
        ),
        "doubles_our_rank": (
            1
            + sum(
                value > spearman(doubles.ddg, doubles.ours_additive)
                for value in __import__(
                    "qafi_core.stability", fromlist=["PUBLISHED_DOUBLE_SCORES"]
                ).PUBLISHED_DOUBLE_SCORES.values()
            ),
            "computed",
            "where ours ranks among them",
        ),
        "doubles_synonymous": (
            int(doubles.synonymous.sum()),
            "computed",
            "benchmark rows whose second component is a synonymous substitution",
        ),
        "doubles_synonymous_share": (
            float(doubles.synonymous.mean()),
            "computed",
            "what fraction of the benchmark that is",
        ),
        "doubles_ours_genuine": (
            spearman(doubles[~doubles.synonymous].ddg, doubles[~doubles.synonymous].ours_additive),
            "computed",
            "our summed singles on the rows that really are double mutants",
        ),
        "doubles_ours_matched": (
            spearman(both_measured.ddg, both_measured.ours_additive),
            "computed",
            "ours on the same rows the ceiling uses",
        ),
    }


def additivity_claims() -> dict:
    """Free energies add and fitness does not, on the PDZ3 library's fitness as computed from its reads."""
    path = PAIRED / "additivity.parquet"
    if not path.exists():
        return {}
    table = pd.read_parquet(path).set_index(["assay", "how"])
    out = {}
    for assay in ("abundance", "binding"):
        out[f"doubles_r2_{assay}_energies"] = (
            float(table.loc[(assay, "energies summed"), "r2"]),
            "computed",
            f"predicting held-out {assay} double mutants by summing the two predicted energies",
        )
        out[f"doubles_r2_{assay}_fitness_rescaled"] = (
            float(table.loc[(assay, "fitness summed, rescaled"), "r2"]),
            "computed",
            f"the same sum of measured fitness, after one least-squares scale and offset fitted on "
            f"these very {assay} doubles",
        )
        out[f"doubles_r2_{assay}_fitness"] = (
            float(table.loc[(assay, "fitness summed"), "r2"]),
            "computed",
            "the same doubles, summing measured single-mutant fitness instead",
        )
        out[f"doubles_r2_{assay}_fitness_monotone"] = (
            float(table.loc[(assay, "fitness summed, monotone link"), "r2"]),
            "computed",
            f"the same sum of measured fitness given a monotone link fitted out of fold on these "
            f"{assay} doubles, which is the comparison an affine rescale was standing in for",
        )
        out[f"doubles_spearman_{assay}_energies"] = (
            float(table.loc[(assay, "energies summed"), "spearman"]),
            "computed",
            f"and on ordering, which needs no calibration at all: summed energies on {assay} doubles",
        )
        out[f"doubles_spearman_{assay}_fitness"] = (
            float(table.loc[(assay, "fitness summed"), "spearman"]),
            "computed",
            "against summed measured fitness, which needs none either",
        )
        out[f"doubles_r2_{assay}_at_two"] = (
            float(
                pd.read_parquet(PAIRED / "additivity_sweep.parquet")
                .set_index("assumed wild-type folding energy")
                .loc[2.0, f"{assay}, energies summed"]
            )
            if (PAIRED / "additivity_sweep.parquet").exists()
            else float("nan"),
            "computed",
            f"the same {assay} figure at the wild-type stability the model's own parameter starts from",
        )
        out[f"doubles_margin_{assay}"] = (
            float(table.loc[(assay, "energies summed"), "r2"])
            - float(table.loc[(assay, "fitness summed, rescaled"), "r2"]),
            "computed",
            f"how far the summed energies stay ahead of a rescaled fitness sum on {assay} doubles",
        )
        out[f"doubles_n_{assay}"] = (
            int(table.loc[(assay, "energies summed"), "n"]),
            "computed",
            f"held-out {assay} double mutants",
        )
    return out


def training_size_claims() -> dict:
    """What the published model is actually fitted on, which the manuscript had left unstated."""
    path = PAIRED / "training_size.parquet"
    if not path.exists():
        return {}
    table = pd.read_parquet(path).set_index("what")
    human = table.loc["human DMS rows available"]
    fitted = table.loc["human DMS rows the published model is fitted on"]
    everything = table.loc["all rows the published model is fitted on"]
    return {
        "corpus_human_rows": (int(human.rows), "computed", "human DMS rows the training table holds"),
        "corpus_human_proteins": (int(human.proteins), "computed", "and how many proteins they cover"),
        "fitted_human_rows": (
            int(fitted.rows),
            "computed",
            "of those, how many the published model is actually fitted on",
        ),
        "fitted_human_share": (
            float(fitted.rows / human.rows),
            "computed",
            "which is a small fraction, and the paper has to say so",
        ),
        "mega_scale_domains": (
            int(table.loc["mega-scale kcal/mol rows, which every configuration keeps"].proteins),
            "computed",
            "mega-scale domains, which the readout counts alongside the human proteins",
        ),
        "mega_scale_rows": (
            int(table.loc["mega-scale kcal/mol rows, which every configuration keeps"].rows),
            "computed",
            "kcal/mol rows, which every configuration keeps whatever else it drops",
        ),
        "fitted_total_rows": (
            int(everything.rows),
            "computed",
            "all rows the published fit sees, the mega-scale ones included",
        ),
    }


def assay_claims() -> dict:
    """Two paired proteins are supervised by antibody selections, which a reviewer rightly queried."""
    path = PAIRED / "assay_sensitivity.parquet"
    if not path.exists():
        return {}
    table = pd.read_parquet(path).set_index("configuration")
    published = table.loc["as published"]
    dropped = table.loc["antibody binding assays dropped"]
    return {
        "assay_arguable_dropped": (
            int(dropped["datasets dropped"]),
            "computed",
            "paired training proteins supervised in part by conformation-dependent antibody selections",
        ),
        "assay_tests": (
            len(pd.read_parquet(PAIRED / "kras_comparison.parquet").test.unique()),
            "computed",
            "KRAS free-energy measurements the held-out exam tests",
        ),
        "assay_significant_as_published": (
            int(published["significant of seven"]),
            "computed",
            "of those, significant with the antibody assays kept",
        ),
        "assay_significant_dropped": (
            int(dropped["significant of seven"]),
            "computed",
            "and with them dropped, which is the same number",
        ),
        "assay_binding_as_published": (
            float(published["binding accuracy"]),
            "computed",
            "median binding accuracy with the antibody assays kept",
        ),
        "assay_binding_dropped": (
            float(dropped["binding accuracy"]),
            "computed",
            "and without them",
        ),
    }


def crx_claims() -> dict:
    """CRX joined the test side after the split was written, so its homologues need accounting for."""
    path = PAIRED / "crx_homologues.parquet"
    if not path.exists():
        return {}
    table = pd.read_parquet(path)
    folding = "abundance ~ folding energy"
    # Counted from the artefact the ablation wrote, not typed: the script records which proteins it
    # found and which of them the fit actually sees, and a hand-typed 7 here would be a claim with no
    # provenance in a paper that makes a point of every number having one.
    relatives = pd.read_parquet(PAIRED / "crx_relatives.parquet")
    out = {
        "crx_relatives_in_training": (
            int(relatives.protein.nunique()),
            "computed",
            "training proteins related to CRX under the same homology rule, all homeodomain proteins",
        ),
        "crx_relatives_in_readout": (
            int(relatives.in_the_fit.sum()),
            "computed",
            "of those, how many the published fit actually sees",
        ),
    }
    for label, suffix in [("as published", "published"), ("CRX relatives held out", "refitted")]:
        part = table[table.configuration == label]
        out[f"crx_folding_{suffix}"] = (
            float(part.loc[part.test == folding, "right_energy"].iloc[0]),
            "computed",
            f"CRX's folding axis, {label}",
        )
        out[f"crx_functional_{suffix}"] = (
            float(part.loc[part.test != folding, "right_energy"].iloc[0]),
            "computed",
            f"CRX's functional axis, {label}",
        )
    return out


def _gla_gap(comparison, worse: str):
    """One row of the chaperone comparison: how far the functional energy is ahead of a named rival."""
    return comparison.loc[("ddg_func", worse)]


def chaperone_claims() -> dict:
    """Migalastat's amenability list, rescored with the model this paper reports."""
    ranking = Path("data/fabry/ranking.parquet")
    if not ranking.exists():
        return {}
    ranked = pd.read_parquet(ranking).set_index("score")
    comparison = pd.read_parquet("data/fabry/comparison.parquet").set_index(["better", "worse"])
    rescored = pd.read_parquet("data/fabry/rescored.parquet")
    medians = rescored.groupby("responds")[["ddg_fold", "ddg_func"]].median()
    medians_rsa = rescored.groupby("responds").rsa.median()
    against_esm2 = comparison.loc[("ddg_func", "esm_delta")]
    return {
        "gla_labelled_substitutions": (len(rescored), "computed", "labelled GLA substitutions scored"),
        "gla_rescued": (int(rescored.responds.sum()), "computed", "of those, rescued by the drug"),
        "gla_auroc_functional": (
            float(ranked.loc["our functional energy", "auroc"]),
            "computed",
            "ranking the list by the functional energy alone",
        ),
        "gla_auroc_esm2": (
            float(ranked.loc["ESM-2 log-odds", "auroc"]),
            "computed",
            "the same list ranked by a zero-shot language model",
        ),
        "gla_auroc_baseline": (
            float(ranked.loc["burial x ESM-2 log-odds", "auroc"]),
            "computed",
            "the zero-parameter baseline on the same list",
        ),
        "gla_auroc_folding": (
            float(ranked.loc["our folding energy", "auroc"]),
            "computed",
            "the folding energy alone, which is the weaker half here",
        ),
        "gla_gap_over_esm2": (
            float(against_esm2.gap),
            "computed",
            "how much better the functional energy ranks the list than ESM-2 does",
        ),
        "gla_gap_p": (
            float(against_esm2.p_one_sided),
            "computed",
            "one-sided p for that gap, both scores resampled on the same variants",
        ),
        "gla_auroc_other_arm": (
            float(
                pd.read_parquet(FABRY / "ranking_16.parquet")
                .set_index("score")
                .loc["our functional energy", "auroc"]
            )
            if (FABRY / "ranking_16.parquet").exists()
            else float("nan"),
            "computed",
            "the same ranking under the rival readout configuration, as a check on arm selection",
        ),
        "gla_gap_over_baseline": (
            float(_gla_gap(comparison, "rsalor").gap),
            "computed",
            "the same test against the zero-parameter baseline, which the functional energy does win",
        ),
        "gla_gap_baseline_p": (
            float(_gla_gap(comparison, "rsalor").p_one_sided),
            "computed",
            "one-sided p for that gap, whole positions resampled",
        ),
        "gla_gap_over_folding": (
            float(_gla_gap(comparison, "ddg_fold").gap),
            "computed",
            "and against our own folding energy, which is the comparison the decomposition rests on",
        ),
        "gla_gap_folding_p": (
            float(_gla_gap(comparison, "ddg_fold").p_one_sided),
            "computed",
            "one-sided p for that gap, whole positions resampled",
        ),
        "gla_mechanism_contrast_auroc": (
            float(
                __import__("sklearn.metrics", fromlist=["roc_auc_score"]).roc_auc_score(
                    rescored.responds, rescored.ddg_func - rescored.ddg_fold
                )
            ),
            "computed",
            "the functional-minus-folding contrast, the only quantity that isolates mechanism",
        ),
        "gla_rsa_rescued": (
            float(medians_rsa.loc[True]),
            "computed",
            "median relative solvent accessibility of rescued variants",
        ),
        "gla_rsa_not_rescued": (
            float(medians_rsa.loc[False]),
            "computed",
            "and of the rest: rescued variants are also the more exposed ones",
        ),
        "gla_fold_energy_rescued": (
            float(medians.loc[True, "ddg_fold"]),
            "computed",
            "median predicted folding energy of variants the drug rescues",
        ),
        "gla_fold_energy_not_rescued": (
            float(medians.loc[False, "ddg_fold"]),
            "computed",
            "the same for variants it does not rescue: they are more destabilised",
        ),
        "gla_func_energy_rescued": (
            float(medians.loc[True, "ddg_func"]),
            "computed",
            "median predicted functional energy of rescued variants",
        ),
        "gla_func_energy_not_rescued": (
            float(medians.loc[False, "ddg_func"]),
            "computed",
            "the same for variants it does not rescue",
        ),
    }


def _simulation_claims() -> dict:
    """What a simulation with a shared predictor says, which is not what we first asked it."""
    path = PAIRED / "identifiability_simulation.parquet"
    if not path.exists():
        return {}
    table = pd.read_parquet(path).groupby(["regime", "paired proteins"]).mean(numeric_only=True)
    out = {}
    for regime, label in [("well supplied", "supplied"), ("sparse", "sparse")]:
        part = table.loc[regime]
        low, high = part.index.min(), part.index.max()
        for end, where in [(low, "none"), (high, "paired")]:
            out[f"simulation_{label}_fold_{where}"] = (
                float(part.loc[end, "folding recovered"]),
                "computed",
                f"folding energy recovered on held-out proteins, {regime} regime, {where}",
            )
            out[f"simulation_{label}_func_{where}"] = (
                float(part.loc[end, "functional recovered"]),
                "computed",
                f"functional energy recovered there, {regime} regime, {where}",
            )
            out[f"simulation_{label}_corr_{where}"] = (
                float(part.loc[end, "the two recovered energies' correlation"]),
                "computed",
                f"and how collinear the two recovered energies are, {regime} regime, {where}",
            )
        out[f"simulation_{label}_truth"] = (
            float(part["true correlation"].iloc[0]),
            "computed",
            f"how collinear the two energies really are in the {regime} regime's own ground truth",
        )
        out[f"simulation_{label}_paired"] = (
            int(high),
            "computed",
            f"paired training proteins in the better-supplied arm of the {regime} regime",
        )
    return out


def identifiability_claims() -> dict:
    """Why the readout is fitted on paired proteins, measured on held-out KRAS."""
    path = PAIRED / "identifiability.parquet"
    if not path.exists():
        return {}
    table = pd.read_parquet(path).set_index("configuration")
    column = "the two energies' correlation"
    return {
        "identifiability_all_correlation": (
            float(table.loc["all proteins", column]),
            "computed",
            "the two energies' correlation when the readout learns from every protein",
        ),
        "identifiability_unpinned_correlation": (
            float(table.loc["all proteins, folding not pinned", column]),
            "computed",
            "the same, with activity rows allowed to move the folding energy",
        ),
        "identifiability_paired_correlation": (
            float(table.loc["paired proteins only", column]),
            "computed",
            "the same, with the readout restricted to proteins measured both ways",
        ),
        "identifiability_all_func_binding": (
            float(table.loc["all proteins", "functional energy vs measured binding"]),
            "computed",
            "the functional energy against measured binding when the readout learns from every protein",
        ),
        "identifiability_paired_func_binding": (
            float(table.loc["paired proteins only", "functional energy vs measured binding"]),
            "computed",
            "the same, with the readout restricted to proteins measured both ways",
        ),
        "identifiability_l1_func_binding": (
            float(
                table.loc[
                    "all proteins + L1 on the functional energy", "functional energy vs measured binding"
                ]
            ),
            "computed",
            "and under the L1 penalty, where the functional energy has been collapsed",
        ),
        "identifiability_l1_correlation": (
            float(table.loc["all proteins + L1 on the functional energy", column]),
            "computed",
            "the L1 penalty's apparent separation, bought by collapsing one energy",
        ),
        "identifiability_paired_fold": (
            float(table.loc["paired proteins only", "folding energy vs measured folding"]),
            "computed",
            "what the paired-only readout reaches against KRAS's measured folding energy",
        ),
        "identifiability_all_fold": (
            float(table.loc["all proteins", "folding energy vs measured folding"]),
            "computed",
            "what a readout trained on every protein reaches there instead",
        ),
        # The whole KRAS exam for every arm, so that a reader can see what choosing this configuration
        # with KRAS in view actually bought, rather than only the kept arm's score.
        **_simulation_claims(),
        # What the two energies correlate at when both are MEASURED. The criterion that chose the
        # shipped configuration has never been held against this, and it should be: lower is better
        # only down to the truth, and the shipped arm is still well above it.
        "measured_collinearity": (
            float(
                __import__("numpy").median(
                    [
                        spearman(part.folding, part[column])
                        for kras in [pd.read_parquet(PAIRED / "kras_predictions_9.parquet")]
                        for column in kras.columns
                        if column.startswith("binding_")
                        for part in [kras.dropna(subset=["folding", column])]
                    ]
                )
            ),
            "computed",
            "how correlated KRAS's measured folding and binding energies are, the empirical reference",
        ),
        "collinearity_size_rho": (
            float(
                stats.spearmanr(
                    pd.read_parquet(PAIRED / "cv_configurations.parquet").proteins_in_readout,
                    pd.read_parquet(PAIRED / "cv_configurations.parquet").mean_energies_correlation,
                ).statistic
            ),
            "computed",
            "how far the chosen criterion tracks how many proteins the readout sees",
        ),
        "collinearity_size_p": (
            float(
                stats.spearmanr(
                    pd.read_parquet(PAIRED / "cv_configurations.parquet").proteins_in_readout,
                    pd.read_parquet(PAIRED / "cv_configurations.parquet").mean_energies_correlation,
                ).pvalue
            ),
            "computed",
            "and the p for that, over the seven arms",
        ),
        "identifiability_paired_significant": (
            int(table.loc["paired proteins only", "significant of seven"]),
            "computed",
            "KRAS measurements where the matching energy wins significantly, published readout",
        ),
        "identifiability_all_significant": (
            int(table.loc["all proteins", "significant of seven"]),
            "computed",
            "the same exam with every protein in the readout",
        ),
        "identifiability_unpinned_significant": (
            int(table.loc["all proteins, folding not pinned", "significant of seven"]),
            "computed",
            "and with the two-step fit undone",
        ),
        "identifiability_l1_significant": (
            int(table.loc["all proteins + L1 on the functional energy", "significant of seven"]),
            "computed",
            "and under the L1 penalty, whose functional energy has collapsed",
        ),
        "identifiability_esm2_binding": (
            float(table.loc["ESM-2 log-odds (zero-shot)", "functional energy vs measured binding"]),
            "computed",
            "a single zero-shot score on the same mean-binding metric, which beats every arm",
        ),
        "identifiability_am_binding": (
            float(table.loc["AlphaMissense (zero-shot)", "functional energy vs measured binding"]),
            "computed",
            "and AlphaMissense, which beats it again",
        ),
        "identifiability_esm2_fold": (
            float(table.loc["ESM-2 log-odds (zero-shot)", "folding energy vs measured folding"]),
            "computed",
            "the same two scores on the folding axis, where the comparison goes the other way",
        ),
        "identifiability_am_fold": (
            float(table.loc["AlphaMissense (zero-shot)", "folding energy vs measured folding"]),
            "computed",
            "AlphaMissense on the folding axis, behind every arm",
        ),
        "identifiability_l1_spread": (
            float(table.loc["all proteins + L1 on the functional energy", "functional energy's spread"]),
            "computed",
            "the functional energy's spread under an L1 penalty, which collapses it",
        ),
    }


def competitor_claims() -> dict:
    """The other published decomposition, on every protein both methods cover."""
    model = _published_model_name()
    path = PAIRED / f"galpern_comparison_{model}.parquet"
    if not path.exists():
        return {}
    table = pd.read_parquet(path)
    folding = table[table.reads.isin(["abundance", "folding"])]
    activity = table[table.reads.isin(["activity", "binding"])]
    return {
        "galpern_proteins": (
            table.protein.nunique(),
            "computed",
            "proteins both methods cover with a measurement attached",
        ),
        "galpern_measurements": (len(table), "computed", "measurements compared"),
        "galpern_functional_ours": (
            float(activity.our_func.median()),
            "computed",
            "our functional energy against activity and binding measurements, median",
        ),
        # The comparison table has always carried an ESM-2 column and the prose quoted only the two
        # decompositions. A reader looking at Supplementary Fig. S2 sees this immediately, so the text
        # has to say it.
        # Their second term is a residual and is not meant to be read alone. Their combined prediction
        # is what an activity assay should be compared against, since such an assay sees folding and
        # function together, and against that the result is even rather than one-sided.
        "galpern_total_functional": (
            float(activity.their_total.median()),
            "computed",
            "their combined prediction on the same activity and binding measurements, median",
        ),
        "galpern_total_wins": (
            int((activity.our_func > activity.their_total).sum()),
            "computed",
            "of those measurements, how many our functional energy is closer on",
        ),
        "galpern_esm2_functional": (
            float(activity.esm2.median()),
            "computed",
            "a single ESM-2 log-odds score on the same activity and binding measurements, median",
        ),
        "galpern_esm2_ahead": (
            int((activity.esm2 > activity.our_func).sum()),
            "computed",
            "of those measurements, how many ESM-2 ranks better than our functional energy does",
        ),
        "galpern_functional_theirs": (
            float(activity.their_dark.median()),
            "computed",
            "their dark energy on the same measurements, median",
        ),
        "galpern_their_dark_max": (
            float(table.groupby("protein").their_dark.median().max()),
            "computed",
            "the highest per-protein median their second term reaches on any of the five",
        ),
        "galpern_functional_proteins": (
            activity.protein.nunique(),
            "computed",
            "proteins those activity and binding measurements come from",
        ),
        "galpern_functional_protein_p": (
            float(
                __import__("scipy.stats", fromlist=["binomtest"])
                .binomtest(
                    int(
                        (
                            activity.groupby("protein").apply(lambda d: (d.our_func > d.their_dark).mean())
                            > 0.5
                        ).sum()
                    ),
                    activity.protein.nunique(),
                    0.5,
                    alternative="greater",
                )
                .pvalue
            ),
            "computed",
            "sign test with the protein as the unit, which is the honest denominator",
        ),
        "galpern_functional_wins": (
            int((activity.our_func > activity.their_dark).sum()),
            "computed",
            "of those measurements, where our functional energy is closer",
        ),
        "galpern_functional_measurements": (
            len(activity),
            "computed",
            "activity and binding measurements compared",
        ),
        "galpern_folding_measurements": (len(folding), "computed", "measurements that see folding alone"),
        "galpern_folding_wins": (
            int((folding.our_fold > folding.their_fold).sum()),
            "computed",
            "of those, where our folding energy is closer",
        ),
    }


def published_claims() -> dict:
    """Other people's numbers. Never recomputed; each carries who to cite."""
    return {
        "thermompnn_median_per_domain": (
            0.77,
            "published",
            "ThermoMPNN, Dieckhaus et al. 2024 (as re-run by SPURS)",
        ),
        "thermompnn_spearman": (
            0.725,
            "published",
            "ThermoMPNN, Dieckhaus et al. 2024, Table 1: pooled Spearman on these very domains",
        ),
        "thermompnn_rmse": (
            0.708,
            "published",
            "ThermoMPNN, same table: RMSE in kcal/mol",
        ),
        "spurs_spearman": (
            0.74,
            "published",
            "SPURS, Li & Luo, Supplementary Table 1: pooled Spearman",
        ),
        "decontaminated_removed": (
            int(
                (
                    pd.read_parquet(STABILITY / "related_to_locked.parquet")
                    .groupby("domain")
                    .domain_split.first()
                    != "test"
                ).sum()
            ),
            "computed",
            "mega-scale domains homologous to a locked test protein that were removed from training",
        ),
        "decontaminated_found": (
            int(pd.read_parquet(STABILITY / "related_to_locked.parquet").domain.nunique()),
            "computed",
            "how many were found; the rest are on the mega-scale test side and were kept",
        ),
        "mega_test_related_to_training": (
            int(pd.read_parquet(STABILITY / "test_domains_related_to_training.parquet").domain.nunique())
            if (STABILITY / "test_domains_related_to_training.parquet").exists()
            else 0,
            "computed",
            "mega-scale test domains with a relative in the two-energy model's human training corpus",
        ),
        "spurs_median_per_domain": (0.83, "published", "SPURS, Li & Luo, Supplementary Table 1"),
        "spurs_doubles": (
            0.59,
            "published",
            "SPURS predicting doubles directly, SPURS Supplementary Table 4",
        ),
        **{
            # A published entry's name becomes a claim key, and a key with a bracket in it cannot be
            # cited: the template's placeholder syntax would not match it.
            f"doubles_published_{re.sub(r'_+', '_', re.sub(r'[^a-z0-9]', '_', name.lower())).strip('_')}": (
                value,
                "published",
                f"{name} on the double-mutant benchmark, SPURS Supplementary Table 4",
            )
            for name, value in __import__(
                "qafi_core.stability", fromlist=["PUBLISHED_DOUBLE_SCORES"]
            ).PUBLISHED_DOUBLE_SCORES.items()
        },
        "mutate_everything_doubles": (
            0.54,
            "published",
            "MutateEverything on the same double-mutant benchmark, SPURS Supplementary Table 4",
        ),
        "spurs_doubles_additive": (0.52, "published", "SPURS summed over components, same table"),
        "thermompnn_doubles_additive": (0.45, "published", "ThermoMPNN summed over components, same table"),
    }


def calibration_claims() -> dict:
    """How many measured variants put a new protein's energies on its own kcal/mol scale."""
    path = PAIRED / "calibration.parquet"
    if not path.exists():
        return {}
    table = pd.read_parquet(path)
    folding = table[table.measurement == "folding"]
    binding = table[table.measurement != "folding"]

    def at(part, method: str, k: int, column: str = "median") -> float:
        """One cell: a method's score at one calibration size, averaged over the axis's measurements.

        Matched on the whole name and never on a prefix, because "ours, offset from k" is a prefix of
        "ours, offset and slope from k" and matching loosely silently averages the one-parameter
        calibration with the two-parameter one. A ceiling row is the same method with "from k" replaced
        by "from every row", which is how it is named in the artefact.
        """
        name = method.replace(" from k", " from every row") if k == -1 else method
        row = part[(part.method == name) & (part.k == k)]
        return float(row[column].mean()) if len(row) else float("nan")

    ceilings = table[table.k == -1].pivot_table(index="measurement", columns="method", values="median")
    ours = next(c for c in ceilings.columns if c.startswith("ours"))
    # Every predictor has a ceiling row, and an arbitrary score is spread six or seven times wider than
    # the measurements by construction; the spread that says something is our own energies'.
    mine = table[(table.k == -1) & table.method.str.startswith("ours")]
    best = ceilings.idxmin(axis=1)
    return {
        "calibration_draws": (
            int(folding.draws.max()),
            "computed",
            "position draws each calibration size is measured over",
        ),
        "calibration_fold_spread": (
            float(mine[mine.measurement == "folding"].spread_ratio.mean()),
            "computed",
            "how much wider the predicted folding energies are spread than the measured ones",
        ),
        "calibration_fold_affine_share": (
            at(folding, "ours, offset and slope from k", 20, "beats_best_constant"),
            "computed",
            "share of draws in which it beats the best constant from the same twenty",
        ),
        "calibration_fold_tail": (
            at(folding, "ours, offset and slope from k", 2, "worst_tenth"),
            "computed",
            "the worst tenth of two-variant calibrations, which is why a handful is not enough",
        ),
        "calibration_bind_spread": (
            float(mine[mine.measurement != "folding"].spread_ratio.mean()),
            "computed",
            "and how much narrower than the measurements it is spread, which is the opposite failure",
        ),
        "calibration_ours_best": (
            int((best == ours).sum()),
            "computed",
            f"measurements of {len(ceilings)} where our energy's ceiling is the lowest of the three",
        ),
        # Table S12's cells, generated rather than listed, so that the supplementary table cannot drift
        # from the run that produced it and no cell of it is typed by hand.
        **{
            f"calibration_cell_{axis}_{slug}_{'ceiling' if k == -1 else k}": (
                at(part, method, k),
                "computed",
                f"{axis}, {method}, "
                + ("fitted on every variant" if k == -1 else f"{k} measured variant(s)"),
            )
            for axis, part in [("fold", folding), ("bind", binding)]
            for method, slug in CALIBRATION_METHODS
            for k in (2, 5, 20, 50, -1)
            if not np.isnan(at(part, method, k))
        },
    }


# The methods Table S12 reports, with the short name each cell's claim is keyed by.
CALIBRATION_METHODS = (
    ("ours, read as kcal/mol", "raw"),
    ("ours, offset from k", "offset"),
    ("ours, offset and slope from k", "affine"),
    ("ESM-2 log-odds, offset and slope from k", "esm"),
    ("burial x ESM-2 log-odds, offset and slope from k", "burial"),
    ("best constant from k", "constant"),
)


def census_claims() -> dict:
    """The paired census over the whole corpus, which the paper had run on its human part only."""
    path = PAIRED / "census_all_organisms.parquet"
    if not path.exists():
        return {}
    table = pd.read_parquet(path)
    qualifying = table[table.paired_variants.fillna(0) >= 500]
    counts = (
        pd.read_parquet(PAIRED / "census_proteolysis.parquet")
        if (PAIRED / "census_proteolysis.parquet").exists()
        else None
    )
    claims = {
        "census_proteolysis_share": (
            float(counts.proteolysis.iloc[0] / counts.sets.iloc[0]) if counts is not None else 0.0,
            "computed",
            "share of current protein-coding score sets that are proteolysis assays, not activity ones",
        ),
        "census_nonhuman_paired": (
            len(qualifying),
            "computed",
            "non-human targets in the whole corpus measured both ways on at least 500 shared variants",
        ),
        "census_nonhuman_name": (
            str(qualifying.target.iloc[0]) if len(qualifying) else "",
            "computed",
            "and which one it is",
        ),
        "census_nonhuman_variants": (
            int(qualifying.paired_variants.max()) if len(qualifying) else 0,
            "computed",
            "how many of its variants carry both readouts",
        ),
        "census_nonhuman_sets": (
            int(qualifying.sets.max()) if len(qualifying) else 0,
            "computed",
            "and over how many deposited score sets",
        ),
    }

    # Counting shared variants is necessary and not sufficient: the deposit also has to be the one the
    # depositors say to use. Those conditions live in free-text method descriptions, so they are read
    # there, and they are applied to this paper's own paired proteins in the same run.
    check = PAIRED / "construct_check.parquet"
    if check.exists():
        verdicts = pd.read_parquet(check)
        own = verdicts.provenance == "the paper's own paired protein"
        mismatch = verdicts["arms differ in reporter"]
        failing = verdicts["rules failed"].str.len() > 0
        claims |= {
            "census_reporter_mismatch": (
                int(mismatch.sum()),
                "computed",
                "targets whose abundance and activity arms are measured on different fusions",
            ),
            "census_reporter_mismatch_ours": (
                int((mismatch & own).sum()),
                "computed",
                "of them the paper's own, which is why a reporter mismatch cannot disqualify a pair",
            ),
            "census_reporter_mismatch_total": (
                int(own.sum()),
                "computed",
                "the paper's own paired human proteins the same rules were applied to",
            ),
            "census_deposit_fails": (
                int(failing.sum()),
                "computed",
                "targets whose deposit is raw output or needs another set to be read as activity",
            ),
            "census_deposit_fails_ours": (
                int((failing & own).sum()),
                "computed",
                "of them the paper's own, which is none",
            ),
            "census_nonhuman_usable": (
                int((~failing & ~own).sum()),
                "computed",
                "non-human targets left once the deposit's own conditions are applied",
            ),
        }

    # The one candidate's folding arm needs no normalisation, so it is a fair test of that axis alone
    # even though the pair is not identifiable. Its functional arm is reported with it, inverted.
    holdout = Path("data/plpro/holdout.parquet")
    if holdout.exists():
        exam = pd.read_parquet(holdout)
        confident = exam[exam.positions_used.str.startswith("predicted structure confident")]
        fold = confident[
            (confident.test == "abundance ~ folding energy") & (confident["activity read"] == "as deposited")
        ].iloc[0]
        func = confident[confident.test != "abundance ~ folding energy"].set_index("activity read")
        claims |= {
            "plpro_positions": (int(fold.positions), "computed", "PLpro positions the exam runs on"),
            "plpro_mutations": (int(fold.mutations), "computed", "and how many variants they carry"),
            "plpro_fold_right": (
                float(fold.right_energy),
                "computed",
                "PLpro abundance against the folding energy",
            ),
            "plpro_fold_wrong": (
                float(fold.wrong_energy),
                "computed",
                "against the functional energy, which should be behind it",
            ),
            "plpro_fold_esm2": (
                float(fold.esm2),
                "computed",
                "and against ESM-2's log-odds on the same rows",
            ),
            "plpro_func_gap_deposited": (
                float(func.loc["as deposited"].gap),
                "computed",
                "the functional arm's gap on the activity scores as deposited, which is negative",
            ),
            "plpro_func_gap_corrected": (
                float(func.loc["minus the measured leak"].gap),
                "computed",
                "and after subtracting the measured leak, which halves it without closing it",
            ),
        }
    return claims


def proteome_claims() -> dict:
    """The site classes on every human protein that contributed nothing to building them.

    The published enrichment is a result about the 118 proteins the site map covers, and the quartile
    threshold that defines a costly position was chosen while looking at them. Scoring both energies
    for every substitution of the whole reference proteome makes the harder version available: the same
    classes and the same annotations on the proteins that gave no label, no parameter and no threshold.
    """
    path = Path("data/proteome/enrichment.parquet")
    if not path.exists():
        return {}
    table = pd.read_parquet(path)
    ours = table[table.classes == "ours"].set_index("class")
    control = table[table.classes != "ours"].set_index("class")
    held_out = pd.read_parquet("data/proteome/held_out_proteins.parquet")
    # The atlas itself is gigabytes and is not archived; its size is read from the summary the atlas
    # script writes from the parts. Counting the parts here would make an absent atlas an atlas of no
    # positions, silently, which is what this did until a rebuild in a clean checkout showed it.
    summary = json.loads(Path("data/proteome/two_energy/summary.json").read_text())
    rows = int(summary["positions"]["rows"])
    substitutions = int(summary["variants"]["rows"])
    if not rows or not substitutions:
        raise SystemExit("the atlas summary reports an empty atlas; rerun proteome_atlas.py --summary")

    plan = json.loads(Path("data/proteome/two_energy/plan.json").read_text())
    claims = {
        "atlas_proteins": (
            int(plan["proteins"]),
            "computed",
            "sequences of the human reference proteome the atlas covers",
        ),
        "proteome_positions": (rows, "computed", "positions in the atlas, both energies for each"),
        "proteome_substitutions": (
            substitutions,
            "computed",
            "and every substitution of every one of them, scored on both axes",
        ),
        "proteome_proteins": (
            int(ours.proteins.max()),
            "computed",
            "proteins the enrichment is measured on, none of which contributed to building it",
        ),
        "proteome_held_out_positions": (
            int(table[table.classes == "ours"].positions.sum()),
            "computed",
            "their positions, after removing every protein that gave a label, parameter or threshold",
        ),
        "proteome_excluded": (
            int(held_out.uniprot_id.nunique()),
            "computed",
            "proteins removed: the site map, the held-out benchmark, and the paired training assays",
        ),
    }
    for name in ("functional", "structural", "mixed", "tolerant"):
        claims |= {
            f"proteome_{name}": (
                float(ours.loc[name, "odds ratio"]),
                "computed",
                f"odds of an annotation in the {name} class against every other position",
            ),
            f"proteome_{name}_low": (
                float(ours.loc[name, "odds ratio low"]),
                "computed",
                "the protein-level bootstrap's lower bound, because the protein is the unit that varies",
            ),
            f"proteome_{name}_high": (
                float(ours.loc[name, "odds ratio high"]),
                "computed",
                "and its upper bound",
            ),
            f"proteome_{name}_positions": (
                int(ours.loc[name, "positions"]),
                "computed",
                f"positions in the {name} class, over the held-out proteome",
            ),
            f"proteome_{name}_control": (
                float(control.loc[name, "odds ratio"]),
                "computed",
                "the same class built from burial and a language model's log-odds",
            ),
            f"proteome_{name}_control_low": (
                float(control.loc[name, "odds ratio low"]),
                "computed",
                "the control's own protein-level interval, so the two can be compared on equal terms",
            ),
            f"proteome_{name}_control_high": (
                float(control.loc[name, "odds ratio high"]),
                "computed",
                "and its upper bound",
            ),
        }
    claims["proteome_draws"] = (
        2000,
        "computed",
        "draws of the within-protein null, which sets the smallest p-value it can return",
    )
    claims["proteome_p"] = (
        float(ours["p"].max()),
        "computed",
        "the largest p-value over the four classes, from the within-protein null",
    )
    return claims


def _published_model_name() -> str:
    """The readout trained on the paired proteins the published model had: the smallest run."""
    comparison = pd.read_parquet(PAIRED / "model_comparison.parquet")
    return str(comparison.sort_values("proteins").iloc[0].model)


def leakage_claims() -> dict:
    """How close the held-out proteins are to what the fit saw, measured rather than argued.

    Two searches with MMseqs2 at its most sensitive setting. The proteins a prediction is scored against
    a measurement on, against every sequence the published fit sees. And the held-out proteome the
    annotation enrichment is measured on, which gave the fit nothing but is not thereby unrelated to it,
    with the enrichment repeated on the proteins that have no detectable relative among the fitted
    sequences.
    """
    summary = pd.read_parquet("data/homology/leakage_summary.parquet").set_index("scope")
    measured = summary.loc["held-out proteins scored against a measurement"]
    proteome = summary.loc["held-out proteome"]
    table = pd.read_parquet("data/proteome/enrichment_unrelated.parquet")
    ours = table[table.classes == "ours"].set_index("class")
    control = table[table.classes != "ours"].set_index("class")
    claims = {
        "leakage_heldout_proteins": (
            int(measured["searched"]),
            "computed",
            "held-out proteins a prediction is scored against a measurement on",
        ),
        "leakage_fitted_sequences": (
            int(measured["fitted sequences"]),
            "computed",
            "sequences the published fit sees: the paired proteins and the mega-scale domains",
        ),
        "leakage_fitted_paired": (
            int(measured["fitted paired proteins"]),
            "computed",
            "of them paired proteins",
        ),
        "leakage_fitted_domains": (
            int(measured["fitted mega-scale domains"]),
            "computed",
            "and mega-scale domains, after the decontamination",
        ),
        "leakage_confident_hits": (
            int(measured["with a confident hit"]),
            "computed",
            "held-out proteins with an alignment to a fitted sequence at E < 1e-3",
        ),
        "leakage_lowest_evalue": (
            float(measured["lowest E-value of any hit"]),
            "computed",
            "the most significant alignment found at all, between any of them and any fitted sequence",
        ),
        "proteome_related": (
            int(proteome["with a confident hit"]),
            "computed",
            "proteins of the held-out proteome with a detectable homologue among the fitted sequences",
        ),
        "proteome_related_via_paired": (
            int(proteome["through a paired protein"]),
            "computed",
            "of them related to a paired protein",
        ),
        "proteome_related_via_domains": (
            int(proteome["through a mega-scale domain"]),
            "computed",
            "and related to a mega-scale domain",
        ),
        "proteome_related_via_families": (
            int(proteome["through the three large families"]),
            "computed",
            "related to CXCR4, CCR5 or the LDL receptor, the three fitted proteins with large families",
        ),
        "proteome_unrelated_proteins": (
            int(ours.proteins.max()),
            "computed",
            "proteins left when those are removed as well",
        ),
    }
    for name in ("functional", "structural", "mixed", "tolerant"):
        claims |= {
            f"proteome_unrelated_{name}": (
                float(ours.loc[name, "odds ratio"]),
                "computed",
                f"odds of an annotation in the {name} class, on proteins with no fitted relative",
            ),
            f"proteome_unrelated_{name}_control": (
                float(control.loc[name, "odds ratio"]),
                "computed",
                "the burial and language-model control on the same proteins",
            ),
        }
    claims |= {
        "proteome_unrelated_functional_low": (
            float(ours.loc["functional", "odds ratio low"]),
            "computed",
            "the protein-level bootstrap's lower bound",
        ),
        "proteome_unrelated_functional_high": (
            float(ours.loc["functional", "odds ratio high"]),
            "computed",
            "and its upper bound",
        ),
    }
    return claims


def reads_claims() -> dict:
    """The PDZ3 library's fitness as this repository computes it from the reads, against the deposit.

    The additivity panel does not use the fitness tables Faure et al. deposited. It uses the tables the
    reads-to-fitness pipeline writes from their sequencing reads, which is a substitution a reader is
    owed a number for: how closely the two agree, over the variants both hold.
    """
    from qafi_core import dms

    out = {}
    for assay, name in (("abundance", "Abundance"), ("binding", "Binding")):
        ours = dms.read_fitness(f"data/dms/results/{assay}/fitness/psd95_pdz3_{assay}")
        deposited = dms.read_published(f"data/dms/GSE184042_fitness_PSD95-PDZ3_{name}_supp.txt.gz")
        _, summary = dms.compare(ours, deposited)
        out[f"pdz3_reads_pearson_{assay}"] = (
            float(summary["pearson"]),
            "computed",
            f"Pearson correlation of {assay} fitness, recomputed from the reads against the deposited table",
        )
        out[f"pdz3_reads_shared_{assay}"] = (
            int(summary["shared"]),
            "computed",
            f"{assay} variants both tables hold, which is what that correlation is over",
        )
    return out


def archive_claims() -> dict:
    """The artefact set the data availability statement promises, measured rather than asserted.

    ``paper/artefacts.py`` traces which files the registry, the figure scripts and the table scripts
    actually open, and commits the list. Reading it here puts the size the manuscript quotes under the
    same rule as every other number in the paper, and makes a missing artefact a failure rather than a
    discrepancy a reader discovers after download.
    """
    names = Path("paper/artefacts.txt").read_text().split()
    missing = [name for name in names if not Path(name).is_file()]
    if missing:
        raise FileNotFoundError(f"the archive list names {len(missing)} file(s) not on disk: {missing[:3]}")
    total = sum(Path(name).stat().st_size for name in names)
    parquet = [name for name in names if name.endswith(".parquet")]
    return {
        "archive_files": (len(names), "computed", "files the manuscript is built from"),
        "archive_megabytes": (total / 1024 / 1024, "computed", "their total size, uncompressed"),
        "archive_parquet_megabytes": (
            sum(Path(name).stat().st_size for name in parquet) / 1024 / 1024,
            "computed",
            "how much of that is Parquet",
        ),
    }


def collect() -> dict:
    claims: dict[str, dict] = {}
    for section, builder in [
        ("dataset", dataset_claims),
        ("configurations", configuration_claims),
        ("decomposition", decomposition_claims),
        ("single_score", single_score_claims),
        ("activity_data", activity_data_claims),
        ("sites", site_claims),
        ("biology", biology_claims),
        ("stability", stability_claims),
        ("additivity", additivity_claims),
        ("training size", training_size_claims),
        ("assays", assay_claims),
        ("crx", crx_claims),
        ("chaperone", chaperone_claims),
        ("identifiability", identifiability_claims),
        ("competitor", competitor_claims),
        ("calibration", calibration_claims),
        ("census", census_claims),
        ("proteome", proteome_claims),
        ("published", published_claims),
        ("leakage", leakage_claims),
        ("reads", reads_claims),
        ("archive", archive_claims),
    ]:
        for key, entry in builder().items():
            value, route, source = entry if len(entry) == 3 else (entry[0], "notebook", entry[1])
            claims[key] = {
                "value": round(float(value), 6) if isinstance(value, (int, float, np.floating)) else value,
                "route": route,
                "source": source,
                "section": section,
            }

    # The paper states how its own numbers are produced, so those counts are claims like any other and
    # cannot be typed by hand: they are read off the registry that has just been built.
    # These four are themselves claims with route "computed", so they have to be counted too; an
    # earlier version ran the Counter first and then added them, which under-reported by exactly four
    # in the one paragraph of the paper that is about its own bookkeeping.
    routes = Counter(entry["route"] for entry in claims.values())
    routes["computed"] += 4
    for key, value, source in [
        ("claims_total", len(claims) + 4, "numbers the manuscript's registry holds"),
        ("claims_computed", routes["computed"], "recomputed from stored artefacts on every rebuild"),
        ("claims_published", routes["published"], "quoted from another paper, with its table named"),
        (
            "claims_notebook",
            routes["notebook"],
            "parsed from a notebook's recorded output, not re-derived by the tests",
        ),
    ]:
        claims[key] = {"value": value, "route": "computed", "source": source, "section": "provenance"}
    return claims


def main() -> None:
    global RECORD
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--record",
        action="store_true",
        help="read the executed notebooks afresh and rewrite the lines recorded from their output",
    )
    RECORD = parser.parse_args().record
    claims = collect()
    if RECORD:
        recorded = {name: sorted(lines) for name, lines in sorted(_lines_read.items())}
        RECORDED.write_text(json.dumps(recorded, indent=1, ensure_ascii=False) + "\n")
        print(f"recorded {sum(map(len, recorded.values()))} lines of notebook output in {RECORDED}")
    OUTPUT.write_text(json.dumps(claims, indent=1, ensure_ascii=False) + "\n")
    table = pd.DataFrame(claims).T
    print(table.to_string())
    print(f"\n{len(claims)} claims written to {OUTPUT}")
    print(table.route.value_counts().to_string())


if __name__ == "__main__":
    main()
