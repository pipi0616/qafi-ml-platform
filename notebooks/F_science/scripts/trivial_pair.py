"""Two untrained features also lean in opposite directions. Do they pass the same exam?

Figure 2c shows that the model's two outputs prefer different questions while a single score has one
preference. A reviewer pointed out that the first half of that is cheap: relative solvent accessibility
and a language model's positional entropy are two numbers nobody trained, and on KRAS they lean apart
further than the two energies do. If the panel is to claim anything for the decomposition, the claim
has to be about whether each number tracks the measurement it is supposed to, not about whether two
numbers can disagree.

So this scores the trivial pair on both tests the energies are scored on: the KRAS preference
statistic, and the held-out paired-protein exam of Figure 2b.

Writes data/mavedb_paired/trivial_pair.parquet.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
from scipy import stats

sys.path.insert(0, "src")

from qafi_core import sites, validation  # noqa: E402

OUT = Path("data/mavedb_paired")
MODELS = Path("data/models")

# Burial stands in for the folding axis and the language model's positional entropy for the functional
# one. Both are signed so that a larger number means a more tolerant position, as the energies are:
# an exposed residue has a high relative accessibility, and a variable position a high entropy.
PAIR = {"fake_fold": ("rsa", 1.0), "fake_func": ("esm_entropy", 1.0)}


def kras_preference() -> pd.DataFrame:
    """How far each score leans towards the folding question rather than the binding ones."""
    table = pd.read_parquet(OUT / "kras_predictions_9.parquet")
    partners = [c for c in table.columns if c.startswith("binding_")]
    rows = []
    for label, column, sign in [
        ("our folding energy", "predicted_fold", 1.0),
        ("our functional energy", "predicted_func", 1.0),
        ("burial (relative accessibility)", "rsa", 1.0),
        ("language-model entropy", "esm_entropy", 1.0),
    ]:
        folding = table.dropna(subset=["folding", column])
        towards_folding = stats.spearmanr(-folding.folding, sign * folding[column]).statistic
        towards_binding = [
            stats.spearmanr(-part[p], sign * part[column]).statistic
            for p in partners
            for part in [table.dropna(subset=[p, column])]
        ]
        rows.append(
            {"score": label, "preference": towards_folding - float(pd.Series(towards_binding).median())}
        )
    return pd.DataFrame(rows)


def paired_exam() -> pd.DataFrame:
    """The Figure 2b tests, with burial and entropy in place of the two energies."""
    titles = pd.read_parquet(MODELS / "dataset_titles.parquet").set_index("dataset_id").title.to_dict()
    titles.update(pd.read_parquet(OUT / "set_stats.parquet").set_index("urn").title.to_dict())
    test = pd.read_parquet(MODELS / "test_variants.parquet")
    new = pd.read_parquet(OUT / "new_features.parquet")
    columns = [c for c in test.columns if c in new.columns]
    rows = pd.concat([test[columns], new[columns]], ignore_index=True)
    rows = rows.assign(title=rows.dataset_id.map(titles))

    pairs = {
        "CYP2C9": (
            "CYP2C9 abundance scores as measured by VAMP-seq",
            "CYP2C9 activity scores as measured by Click-seq",
        ),
        "G6PD": ("G6PD VAMP-seq Scores", "G6PD Yeast Growth Scores"),
    }
    crx = sorted(rows[rows.uniprot_id == "O43186"].title.dropna().unique())
    if len(crx) == 2:
        # The abundance arm is the domainome set; the activity arm is the survey's addition.
        pairs["CRX"] = tuple(
            sorted(crx, key=lambda s: "activity" in s.lower() or "transcription" in s.lower())
        )

    out = []
    for gene, (abundance_title, activity_title) in pairs.items():
        keys = ["uniprot_position", "alt_aa"]
        both = rows[rows.title == abundance_title].merge(
            rows[rows.title == activity_title][keys + ["label"]],
            on=keys,
            suffixes=("_abundance", "_activity"),
        )
        if both.empty:
            print(f"  {gene}: the two assays share no variant")
            continue
        both["function"] = sites.beyond_abundance(both.label_abundance, both.label_activity)
        for name, (column, sign) in PAIR.items():
            source = f"{column}_abundance" if f"{column}_abundance" in both else column
            both[name] = sign * both[source]
        for what, measured, right, wrong in [
            ("abundance ~ burial", "label_abundance", "fake_fold", "fake_func"),
            ("activity beyond abundance ~ entropy", "function", "fake_func", "fake_fold"),
        ]:
            result = validation.bootstrap_gap(both, measured, right, wrong, group="uniprot_position")
            out.append(
                {
                    "protein": gene,
                    "test": what,
                    "variants": len(both),
                    "right_feature": float(stats.spearmanr(both[measured], both[right]).statistic),
                    "wrong_feature": float(stats.spearmanr(both[measured], both[wrong]).statistic),
                    "p_one_sided": result["p"],
                }
            )
    return pd.DataFrame(out)


def main() -> None:
    preference = kras_preference()
    print("=== how far each score leans towards the folding question, on KRAS ===")
    print(preference.round(3).to_string(index=False))
    spread = {
        "ours": abs(
            preference.set_index("score").loc["our folding energy", "preference"]
            - preference.set_index("score").loc["our functional energy", "preference"]
        ),
        "trivial": abs(
            preference.set_index("score").loc["burial (relative accessibility)", "preference"]
            - preference.set_index("score").loc["language-model entropy", "preference"]
        ),
    }
    print(f"\nspread between the two: ours {spread['ours']:.3f}, burial and entropy {spread['trivial']:.3f}")

    exam = paired_exam()
    print("\n=== the Figure 2b exam with burial and entropy in place of the energies ===")
    print(exam.round(3).to_string(index=False))
    print(f"tests the trivial pair passes: {int((exam.p_one_sided < 0.05).sum())} of {len(exam)}")

    preference.assign(kind="preference").to_parquet(OUT / "trivial_pair.parquet", index=False)
    exam.to_parquet(OUT / "trivial_pair_exam.parquet", index=False)
    print(f"\nwrote {OUT}/trivial_pair.parquet and trivial_pair_exam.parquet")


if __name__ == "__main__":
    main()
