"""Which human proteins MaveDB measures both ways, and how many of them the model never used.

The decomposition into a folding and a functional energy is only identifiable for a protein measured
*both* by an abundance assay (which sees folding alone) and by an activity or binding assay (which sees
folding and function together). The published model fits its readout on nine such proteins, and that
number is the binding constraint on the whole method.

Nine is what survived the label pipeline, not what MaveDB holds. The label pipeline asks every score set
for synonymous and nonsense anchors, because a label has to mean "1 = wild type, 0 = function lost" on a
common scale. The energy readout does not need that: it fits an offset and a scale for every dataset, so
any monotone scale is absorbed. Relaxing the anchor requirement therefore costs nothing *here* while
possibly adding paired proteins -- and this script measures how many.

What it does not relax is direction. Without nonsense variants a score column's sign is unknown, and a
set entered upside down would teach the readout the opposite of function. Sets without anchors are
oriented against measured data only -- the same protein's other assay -- never against a model score.

Reads the MaveDB bulk dump (pinned in config/sources.toml) as a stream; writes
data/mavedb_paired/score_sets.parquet and candidates.parquet.
"""

from __future__ import annotations

import json
import sys
import tarfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parents[3] / "databricks" / "src"))
sys.path.insert(0, str(Path(__file__).parents[3] / "src"))

from qafi_core.energy import readout_kind  # noqa: E402

DUMP = Path("data/mavedb_dump/mavedb-dump.tar.gz")
OUT = Path("data/mavedb_paired")
MODELS = Path("data/models")


def score_sets(dump: Path) -> pd.DataFrame:
    """Every score set in the dump, flattened, from main.json alone.

    main.json nests experiment set > experiment > score set. The fields that decide usability are the
    target's organism and sequence type, whether a newer version supersedes this set, and the title,
    which is the only place an assay says what it measured.
    """
    with tarfile.open(dump, "r|gz") as tar:
        for member in tar:
            if Path(member.name).name == "main.json":
                main = json.load(tar.extractfile(member))
                break
        else:
            raise SystemExit("main.json not found in the dump")

    rows = []
    for experiment_set in main["experimentSets"]:
        for experiment in experiment_set.get("experiments") or []:
            for score_set in experiment.get("scoreSets") or []:
                target = (score_set.get("targetGenes") or [{}])[0] or {}
                sequence = target.get("targetSequence") or {}
                taxonomy = sequence.get("taxonomy") or {}
                # MaveDB records, per external gene identifier, how far the target sits into the
                # reference. Without it a set numbered against the full-length protein cannot be mapped.
                offsets = [
                    e.get("offset") for e in (target.get("externalIdentifiers") or []) if e.get("offset")
                ]
                publications = score_set.get("primaryPublicationIdentifiers") or []
                first = publications[0] if publications else {}
                authors = first.get("authors") or []
                rows.append(
                    {
                        "urn": score_set.get("urn"),
                        "title": score_set.get("title") or "",
                        "short_description": score_set.get("shortDescription") or "",
                        "uniprot_id": target.get("uniprotIdFromMappedMetadata"),
                        "target_name": target.get("name"),
                        "hgnc": target.get("mappedHgncName"),
                        "category": target.get("category"),
                        "sequence_type": sequence.get("sequenceType"),
                        "sequence": sequence.get("sequence"),
                        "offset": max(offsets) if offsets else None,
                        "organism": taxonomy.get("organismName"),
                        "superseded": bool(score_set.get("supersedingScoreSet")),
                        "num_variants": score_set.get("numVariants"),
                        "first_author": (authors[0] or {}).get("name") if authors else None,
                        "year": first.get("publicationYear"),
                        "doi": first.get("doi"),
                    }
                )
    return pd.DataFrame(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    sets = score_sets(DUMP)
    print(f"score sets in the dump: {len(sets):,}")

    human = sets[
        (sets.organism == "Homo sapiens")
        & (~sets.superseded)
        & (sets.category == "protein_coding")
        & sets.uniprot_id.notna()
    ].copy()
    print(
        f"human, current, protein coding, mapped to UniProt: {len(human):,} sets "
        f"on {human.uniprot_id.nunique()} proteins"
    )

    # Domainome is one publication of AbundancePCA on hundreds of domains; its titles do not carry an
    # abundance word, so it is recognised the way the lakehouse recognises it, by publication.
    domainome = human.title.str.contains("domainome", case=False, na=False) | (
        human.first_author.fillna("").str.startswith("Beltran")
    )
    human["data_kind"] = ["domainome" if d else "mavedb" for d in domainome]
    # The title alone decides, as it does in the published pipeline. Reading the description too looks
    # more informative and is worse: a description names the detection mechanism, so "Carboxylation
    # activity of VKOR variants by substrate surface expression" matched an abundance word and an
    # activity assay was filed as an abundance one. Descriptions are read by hand during curation
    # instead, where a human can tell a mechanism from a readout.
    human["kind"] = [readout_kind(k, t) for k, t in zip(human.data_kind, human.title, strict=True)]
    print(human.groupby(["data_kind", "kind"]).size().to_string())

    per_protein = human.groupby("uniprot_id")["kind"].apply(set)
    paired = sorted(per_protein[per_protein.apply(lambda s: {"abundance", "activity"} <= s)].index)
    print(f"\nproteins measured BOTH ways in MaveDB: {len(paired)}")

    # What the model has now, from the tables 14c trained on.
    titles = pd.read_parquet(MODELS / "dataset_titles.parquet").set_index("dataset_id").title.to_dict()
    used = {}
    for name in ("train_variants", "test_variants"):
        df = pd.read_parquet(MODELS / f"{name}.parquet", columns=["dataset_id", "data_kind", "uniprot_id"])
        df = df.drop_duplicates()
        df["kind"] = [
            readout_kind(k, titles.get(d)) for k, d in zip(df.data_kind, df.dataset_id, strict=True)
        ]
        side = df.groupby("uniprot_id")["kind"].apply(set)
        used[name.split("_")[0]] = side
    now_paired = {
        side: sorted(s[s.apply(lambda x: {"abundance", "activity"} <= x)].index) for side, s in used.items()
    }
    print(f"  already paired in training: {len(now_paired['train'])} {now_paired['train']}")
    print(f"  already paired in test:     {len(now_paired['test'])} {now_paired['test']}")

    known = set(now_paired["train"]) | set(now_paired["test"])
    new = [p for p in paired if p not in known]
    print(f"  NEW paired proteins MaveDB offers: {len(new)}")

    candidates = human[human.uniprot_id.isin(paired)].copy()
    candidates["is_new"] = candidates.uniprot_id.isin(new)
    human.to_parquet(OUT / "score_sets.parquet", index=False)
    candidates.to_parquet(OUT / "candidates.parquet", index=False)
    print(
        f"\nwrote {OUT}/score_sets.parquet ({len(human):,} sets) "
        f"and candidates.parquet ({len(candidates):,} sets)"
    )

    counts = (
        candidates.groupby(["uniprot_id", "kind"])
        .size()
        .unstack(fill_value=0)
        .assign(new=lambda d: d.index.isin(new))
    )
    print("\nper candidate protein (sets per readout):")
    print(counts.sort_values("new", ascending=False).to_string())


if __name__ == "__main__":
    main()
