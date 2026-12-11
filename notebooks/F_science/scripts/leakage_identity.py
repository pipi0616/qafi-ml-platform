"""How close is each held-out protein to anything the model was fitted on?

The split holds proteins out whole together with their relatives, by a rule written for this work: a
local alignment at E < 1e-5 with at least 30% identity over at least half of the shorter sequence. Some
journals ask for a stricter default, that no pair of proteins across the training and test sets shares
20% identity, and ask authors who do not meet it to say so and why. This measures where the paper
stands against that default, instead of arguing from the rule.

The comparison that matters is narrower than the split table. The published model is fitted on nine
proteins measured both ways and on the mega-scale domains, and on nothing else in the training table, so
a held-out protein is compared with those sequences: what the fit actually saw. The held-out proteins
are the ones a prediction is scored against a measurement on -- KRAS, the three further proteins
measured both ways, alpha-galactosidase A, the four other proteins of the head-to-head, and the viral
protease.

Every held-out protein is searched against every fitted sequence with MMseqs2 at its most sensitive
setting, and every hit is kept, with no threshold applied here: the table is the evidence, and what
counts as too close is the reader's to decide.

The same search is then run for the held-out proteome, the twenty thousand proteins the annotation
enrichment is measured on. Those proteins gave no label, no parameter and no threshold, but that is a
statement about what was fitted and not about relatedness: the paralogues of a fitted receptor are
among them. The hits are written so that the enrichment can be repeated without them.

Run:

    uv run python -I notebooks/F_science/scripts/leakage_identity.py

Writes data/homology/heldout_vs_fit.parquet and data/homology/proteome_vs_fit.parquet.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))

from qafi_core import energy, stability  # noqa: E402

MODELS = Path("data/models")
STABILITY = Path("data/stability")
OUT = Path("data/homology/heldout_vs_fit.parquet")
PROTEOME = Path("data/homology/proteome_vs_fit.parquet")
SUMMARY = Path("data/homology/leakage_summary.parquet")
CONFIDENT = 1e-3
# The three fitted proteins with large human families, which is where most relatives come from.
FAMILIES = {"paired|P61073": "CXCR4", "paired|P51681": "CCR5", "paired|P01130": "LDLR"}

# The proteins a prediction is scored against a measurement on, and where the paper does it.
HELD_OUT = {
    "KRAS": "the kcal/mol and raw-fitness tests",
    "CYP2C9": "held out, measured both ways",
    "G6PD": "held out, measured both ways",
    "CRX": "held out, measured both ways",
    "GLA": "the chaperone's response list",
    "TP53": "the head-to-head",
    "EP300": "the head-to-head",
    "PBRM1": "the head-to-head",
    "SPOP": "the head-to-head",
}
COLUMNS = "query,target,fident,alnlen,qlen,tlen,qcov,tcov,evalue,bits"


def fitted() -> dict[str, str]:
    """Every sequence the published fit sees: the nine paired proteins and the mega-scale domains."""
    labels = pd.read_parquet(
        MODELS / "train_variants.parquet", columns=["dataset_id", "data_kind", "uniprot_id"]
    )
    titles = pd.read_parquet(MODELS / "dataset_titles.parquet").set_index("dataset_id").title.to_dict()
    sets = labels.drop_duplicates(["dataset_id", "uniprot_id"])
    kinds = (
        sets.assign(
            reads=[
                energy.readout_kind(k, titles.get(d))
                for k, d in zip(sets.data_kind, sets.dataset_id, strict=True)
            ]
        )
        .groupby("uniprot_id")
        .reads.apply(set)
    )
    paired = sorted(p for p, k in kinds.items() if {energy.ABUNDANCE, energy.ACTIVITY} <= k)
    sequences = pd.read_parquet(MODELS / "proteome_sequences.parquet").set_index("uniprot_id").sequence
    out = {f"paired|{protein}": sequences[protein] for protein in paired}

    splits = stability.load_splits(STABILITY / "mega_splits.pkl")
    mega = stability.megascale(STABILITY / "Tsuboyama2023_Dataset2_Dataset3_20230416.csv", splits)
    related = set(
        pd.read_parquet(STABILITY / "related_to_locked.parquet")
        .query("domain_split in ['train', 'val']")
        .domain
    )
    kept = mega[mega.split.isin(["train", "val"]) & ~mega.domain.isin(related)]
    for domain, sequence in kept.groupby("domain").seq.first().items():
        out[f"mega|{domain}"] = sequence
    return out


def held_out() -> dict[str, str]:
    genes = pd.read_parquet(MODELS / "gene_names.parquet")
    sequences = pd.read_parquet(MODELS / "proteome_sequences.parquet").set_index("uniprot_id").sequence
    split = pd.read_csv("dbt/seeds/protein_split.csv").set_index("uniprot_id").split
    out = {}
    for gene in HELD_OUT:
        candidates = [u for u in genes.loc[genes.gene == gene, "uniprot_id"] if u in sequences.index]
        on_test = [u for u in candidates if split.get(u) == "test"] or candidates
        if len(on_test) != 1:
            raise SystemExit(f"{gene}: expected one reference protein, found {on_test}")
        out[gene] = sequences[on_test[0]]
    construct = Path("data/plpro/construct.txt")
    if construct.exists():
        out["PLpro"] = "".join(construct.read_text().split())
    return out


def fasta(sequences: dict[str, str], path: Path) -> None:
    path.write_text("".join(f">{name}\n{sequence}\n" for name, sequence in sequences.items()))


def search(queries: dict[str, str], targets: dict[str, str]) -> pd.DataFrame:
    """Every alignment MMseqs2 finds between the two sets at its most sensitive setting."""
    mmseqs = shutil.which("mmseqs")
    if mmseqs is None:
        raise SystemExit("mmseqs is not installed")
    with tempfile.TemporaryDirectory() as scratch:
        work = Path(scratch)
        fasta(queries, work / "queries.fasta")
        fasta(targets, work / "targets.fasta")
        subprocess.run(
            [
                mmseqs, "easy-search", str(work / "queries.fasta"), str(work / "targets.fasta"),
                str(work / "hits.m8"), str(work / "tmp"),
                "-s", "7.5", "-e", "10", "--max-seqs", "5000", "--format-output", COLUMNS, "-v", "1",
            ],
            check=True,
        )  # fmt: skip
        hits = pd.read_csv(work / "hits.m8", sep="\t", names=COLUMNS.split(","))
    hits["fitted_as"] = hits.target.str.split("|").str[0]
    return hits


def proteome(targets: dict[str, str]) -> dict:
    """The held-out proteome against the fitted sequences, for the enrichment run without relatives."""
    sequences = pd.read_parquet(MODELS / "proteome_sequences.parquet").set_index("uniprot_id").sequence
    excluded = set(pd.read_parquet("data/proteome/held_out_proteins.parquet").uniprot_id)
    queries = {protein: sequence for protein, sequence in sequences.items() if protein not in excluded}
    hits = search(queries, targets)
    hits.to_parquet(PROTEOME, index=False)
    confident = hits[hits.evalue < CONFIDENT]
    by_kind = confident.groupby("fitted_as")["query"].nunique().to_dict()
    print(
        f"\n{len(queries):,} proteins of the held-out proteome: {confident['query'].nunique():,} have a "
        f"hit at E < 1e-3 to a fitted sequence ({by_kind})\nwrote {PROTEOME}"
    )
    return {
        "scope": "held-out proteome",
        "searched": len(queries),
        "with a confident hit": int(confident["query"].nunique()),
        "through a paired protein": int(by_kind.get("paired", 0)),
        "through a mega-scale domain": int(by_kind.get("mega", 0)),
        "through the three large families": int(
            confident[confident.target.isin(FAMILIES)]["query"].nunique()
        ),
    }


def main() -> None:
    queries, targets = held_out(), fitted()
    paired = sum(name.startswith("paired|") for name in targets)
    print(
        f"{len(queries)} held-out proteins against {len(targets)} fitted sequences ({paired} paired proteins)"
    )
    hits = search(queries, targets)
    hits["what_it_tests"] = hits["query"].map(HELD_OUT).fillna("the non-human paired candidate")
    hits.to_parquet(OUT, index=False)

    confident = hits[hits.evalue < CONFIDENT]
    summary = []
    for name in queries:
        mine, sure = hits[hits["query"] == name], confident[confident["query"] == name]
        best = sure.sort_values("fident", ascending=False).head(1)
        summary.append(
            {
                "held-out protein": name,
                "length": len(queries[name]),
                "hits at any E": len(mine),
                "hits at E < 1e-3": len(sure),
                "highest identity among them": float(best.fident.iloc[0]) if len(best) else float("nan"),
                "to": best.target.iloc[0] if len(best) else "",
                "over (residues)": int(best.alnlen.iloc[0]) if len(best) else 0,
                "lowest E": float(mine.evalue.min()) if len(mine) else float("nan"),
            }
        )
    print(pd.DataFrame(summary).to_string(index=False))
    print(f"\nwrote {OUT}")
    measured = {
        "scope": "held-out proteins scored against a measurement",
        "searched": len(queries),
        "with a confident hit": int(confident["query"].nunique()),
        "fitted sequences": len(targets),
        "fitted paired proteins": paired,
        "fitted mega-scale domains": len(targets) - paired,
        "lowest E-value of any hit": float(hits.evalue.min()) if len(hits) else float("nan"),
    }
    pd.DataFrame([measured, proteome(targets)]).to_parquet(SUMMARY, index=False)
    print(f"wrote {SUMMARY}")


if __name__ == "__main__":
    main()
