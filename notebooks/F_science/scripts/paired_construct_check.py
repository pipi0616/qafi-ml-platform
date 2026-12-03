"""Do a candidate pair's two assays actually measure the same molecule?

The census finds targets with an abundance assay and an activity assay over the same variants, which
is what the readout needs on paper. It is not sufficient. The decomposition reads the abundance assay
as the folded fraction *f* of a protein and the activity assay as *f* times that protein's specific
activity, so both assays have to be reading the same protein. A deposit can satisfy every structured
field and still break that: the abundance arm can be a fluorescent-protein fusion while the activity
arm is the bare enzyme, in which case the two *f* are not the same quantity and the pair is not
identifiable however many variants it shares.

MaveDB does not record this anywhere a query can reach. The target sequence it stores for both arms of
the one non-human candidate is the same 951-nucleotide open reading frame, because the fusion partner
belongs to the vector and not to the target; the difference appears only in the free-text method of
each experiment. So this check reads that text, which also carries two further conditions the
structured record does not: whether the deposited scores are the final ones, and whether the activity
arm needs a separate deposited set to be normalised before it can be read as activity.

Three conditions were written down before any was run. Only two survived being applied to the paper's
own data, and the one that did not is the more interesting:

* **same construct** -- neither arm names a fusion reporter the other does not. This is *not* used as a
  disqualifier, because it fires on most of the paper's own paired proteins: abundance in this field is
  measured almost entirely by fusion, to a fluorescent protein in VAMP-seq or to a DHFR fragment in the
  domainome's complementation assay, while activity is measured on the protein itself. A rule that
  removes CYP2C9 and CRX removes the evidence the method is built on, and both pass their held-out
  tests, so a reporter mismatch is a standing property of paired deep mutational scanning rather than a
  defect of one deposit. It is recorded per target and left out of the verdict.
* **final scores** -- the deposit is not described as raw pipeline output superseded by a publication;
* **self-contained activity** -- no other set in the experiment is offered as a normaliser for it.

A rule that disqualifies someone else's deposit and not our own is not a rule, so all three are run
over the human proteins this paper trains and tests on, and both sets of targets are reported
together. The method texts are saved so the verdict is reproducible without the network, and
``--fetch`` refreshes them.

Run:

    uv run python -I notebooks/F_science/scripts/paired_construct_check.py --fetch

Writes data/mavedb_paired/method_text.parquet and data/mavedb_paired/construct_check.parquet.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import urllib.request
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))

from census_all_organisms import (  # noqa: E402
    MIN_CONSTRUCT,
    classify,
    group_targets,
    protein_sequences,
)

OUT = Path("data/mavedb_paired")
CACHE = OUT / "score_sets_all_organisms.parquet"
API = "https://api.mavedb.org/api/v1/experiment-sets/"
MIN_PAIRED = 500

# Named reporters that make an assay read a fusion rather than the protein itself. A reporter in one
# arm and not the other is the disqualifying case; a reporter in both is the same molecule twice.
REPORTERS = (
    "mclover",
    "gfp",
    "egfp",
    "mcherry",
    "mscarlet",
    "yfp",
    "cfp",
    "dhfr",
    "luciferase",
    "halotag",
    "snap-tag",
)
RAW = re.compile(r"\braw\b[^.]*\boutput\b|refer to (?:the )?publication for (?:final|normalis)", re.I)
NORMALISER = re.compile(r"(?:can be |to )?(?:used to )?normalis[e|ing][^.]*(?:dataset|activity)", re.I)


def experiment_set(urn: str) -> dict:
    request = urllib.request.Request(API + urn, headers={"User-Agent": "dataset-metadata/1.0"})
    with urllib.request.urlopen(request, timeout=60) as response:  # noqa: S310 - fixed https host
        return json.loads(response.read())


def fetch(sets: pd.DataFrame) -> pd.DataFrame:
    """Every experiment's method text for each candidate target, keyed by its own URN."""
    rows = []
    for urn in sorted(sets.experiment_set.dropna().unique()):
        record = experiment_set(urn)
        for experiment in record.get("experiments", []):
            rows.append(
                {
                    "experiment_set": urn,
                    "experiment": experiment.get("urn"),
                    "title": experiment.get("title") or "",
                    "short_description": experiment.get("shortDescription") or "",
                    "method": experiment.get("methodText") or "",
                }
            )
        print(f"  {urn}: {len(record.get('experiments', []))} experiments")
    return pd.DataFrame(rows)


def reporters(text: str) -> set[str]:
    lowered = text.lower()
    return {name for name in REPORTERS if name in lowered}


def human_sets() -> pd.DataFrame:
    """The paper's own paired human proteins, in the shape the rules are applied to."""
    candidates = pd.read_parquet(OUT / "candidates.parquet")
    readouts = candidates.groupby("uniprot_id")["kind"].apply(set)
    paired = readouts[readouts.apply(lambda s: {"abundance", "activity"} <= s)].index
    mine = candidates[candidates.uniprot_id.isin(paired)].copy()
    mine["target"] = mine.uniprot_id
    mine["readout"] = mine.kind
    mine["experiment"] = mine.urn.str.replace(r"-[a-z0-9]+$", "", regex=True)
    mine["experiment_set"] = mine.urn.str.extract(r"(urn:mavedb:\d+)", expand=False)
    return mine[["target", "urn", "experiment", "experiment_set", "readout", "title"]]


def reconstruct(targets: set[str]) -> pd.DataFrame:
    """The deposited sets behind each candidate target, with the readout the census assigned them.

    The census writes one row per target, not per set, so the sets are recovered by replaying its
    grouping and classification on the cached score-set table. Replaying rather than re-deriving keeps
    the readout of a set the same here as in the count this check is about to overturn.
    """
    sets = pd.read_parquet(CACHE)
    current = sets[(~sets.superseded) & (sets.category == "protein_coding")].copy()
    current["protein"] = protein_sequences(current)
    usable = current[current.protein.str.len() >= MIN_CONSTRUCT].copy()
    usable["group"] = usable.protein.map(group_targets(usable.protein))
    usable = classify(usable)
    longest = usable.loc[usable.groupby("group").protein.transform(len).groupby(usable.group).idxmax()]
    usable["target"] = usable.group.map(longest.set_index("group").target_name)
    mine = usable[usable.target.isin(targets)].copy()
    mine["readout"] = mine.kind
    mine["experiment"] = mine.urn.str.replace(r"-[a-z0-9]+$", "", regex=True)
    mine["experiment_set"] = mine.urn.str.extract(r"(urn:mavedb:\d+)", expand=False)
    return mine[["target", "urn", "experiment", "experiment_set", "readout", "title"]]


def verdict(methods: pd.DataFrame, sets: pd.DataFrame, target: str, provenance: str) -> dict:
    """Apply the rules to one target and say which it fails."""
    mine = sets[sets.target == target]
    arms = {}
    for readout in ("abundance", "activity"):
        urns = set(mine[mine.readout == readout].experiment)
        part = methods[methods.experiment.isin(urns)]
        arms[readout] = " ".join(part.method) + " " + " ".join(part.short_description)

    found = {readout: reporters(text) for readout, text in arms.items()}
    only_abundance = found["abundance"] - found["activity"]
    only_activity = found["activity"] - found["abundance"]

    # A set offered as a normaliser for the activity arm is named in its own description, not in the
    # arm it corrects, so the whole experiment set is searched for the offer.
    everything = methods[methods.experiment_set.isin(set(mine.experiment_set))]
    offers = [
        row.experiment
        for row in everything.itertuples()
        if NORMALISER.search(row.short_description) or NORMALISER.search(row.method)
    ]

    raw = sorted({row.experiment for row in everything.itertuples() if RAW.search(row.method)})
    fails = []
    if raw:
        fails.append("final scores")
    if offers:
        fails.append("self-contained activity")
    return {
        "target": target,
        "provenance": provenance,
        "fusion in abundance only": ", ".join(sorted(only_abundance)),
        "fusion in activity only": ", ".join(sorted(only_activity)),
        "arms differ in reporter": bool(only_abundance or only_activity),
        "raw deposits": len(raw),
        "normaliser sets offered": len(offers),
        "rules failed": ", ".join(fails),
        "qualifies": not fails,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fetch", action="store_true", help="refresh the method texts from MaveDB")
    args = parser.parse_args()

    census = pd.read_parquet(OUT / "census_all_organisms.parquet")
    candidates = census[census.paired_variants.fillna(0) >= MIN_PAIRED]
    print(
        f"{len(candidates)} candidate target(s) over {MIN_PAIRED} shared variants: "
        f"{', '.join(sorted(candidates.target))}"
    )

    # Which deposited sets belong to a candidate, and which readout each one is, are decided here by
    # the census's own functions rather than by a second rule that could drift from them.
    sets = reconstruct(set(candidates.target))

    path = OUT / "method_text.parquet"
    if args.fetch or not path.exists():
        fetch(sets).to_parquet(path, index=False)
        print(f"wrote {path}")
    methods = pd.read_parquet(path)

    human = human_sets()
    path = OUT / "method_text_human.parquet"
    if args.fetch or not path.exists():
        fetch(human).to_parquet(path, index=False)
        print(f"wrote {path}")
    human_methods = pd.read_parquet(path)

    rows = [verdict(methods, sets, target, "non-human candidate") for target in sorted(candidates.target)]
    rows += [
        verdict(human_methods, human, target, "the paper's own paired protein")
        for target in sorted(human.target.unique())
    ]
    table = pd.DataFrame(rows)
    print()
    print(table.to_string(index=False))
    print()
    own = table.provenance == "the paper's own paired protein"
    mismatch = table["arms differ in reporter"]
    print(
        f"  reporter mismatch        {int(mismatch.sum())} of {len(table)} targets, including "
        f"{int((mismatch & own).sum())} of the paper's own {int(own.sum())}"
        " -- recorded, not disqualifying"
    )
    for rule in ("final scores", "self-contained activity"):
        fires = table["rules failed"].str.contains(rule, regex=False)
        print(
            f"  {rule:24s} {int(fires.sum())} of {len(table)} targets, "
            f"{int((fires & own).sum())} of the paper's own"
        )
    table.to_parquet(OUT / "construct_check.parquet", index=False)
    print(f"\nwrote {OUT}/construct_check.parquet")


if __name__ == "__main__":
    main()
