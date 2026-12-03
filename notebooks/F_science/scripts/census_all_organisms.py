"""The paired census over the whole corpus, not only its human part.

The paper's census counts the human proteins MaveDB measures both ways, because the labels the model
trains on are human. Its Discussion then concedes the obvious hole: nothing in the thermodynamic readout
requires a human protein, the mega-scale rows that supply its kcal/mol anchor are not human, so a
non-human library measured both ways would count -- "none was surveyed here, which is a gap in the survey
rather than a claim about the world". This closes that gap.

It cannot be closed by relaxing one filter. MaveDB maps a target to UniProt only for human targets: of
the current protein-coding score sets, every non-human one has no UniProt accession at all, so the
published census's way of deciding when two assays are on the same protein does not exist outside human.
Targets are therefore grouped by their own sequence instead -- translated to protein when the target is
recorded as a coding sequence -- and groups are merged when one target's sequence contains another's, so
a domain construct joins the full-length protein it came from.

Changing how targets are grouped changes what gets counted, so the grouping is checked against the
published count before it is trusted anywhere else: run on the human sets alone it has to recover the
proteins the UniProt-keyed census found. The script prints that check first and the non-human answer
second.

Run:

    uv run python -I notebooks/F_science/scripts/census_all_organisms.py

Reads the MaveDB bulk dump (pinned in config/sources.toml), writes
data/mavedb_paired/census_all_organisms.parquet.
"""

from __future__ import annotations

import io
import re
import sys
import tarfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
sys.path.insert(0, str(Path(__file__).parents[3] / "src"))

from paired_census import DUMP, OUT, score_sets  # noqa: E402

from qafi_core.energy import readout_kind  # noqa: E402

CACHE = OUT / "score_sets_all_organisms.parquet"
# MaveDB writes a substitution as p.Ala12Gly; only single missense rows bear on identifiability.
MISSENSE = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")
# Shorter than this a construct is contained in unrelated targets by chance, and the published
# corpus holds a few such fragments (an 12-residue SCN5A peptide, an 18-residue SRC SH4).
MIN_CONSTRUCT = 30
# Proteolysis resistance reads the folding energy, so it is neither of the two readouts the
# decomposition needs paired; it is named rather than folded into "abundance" so the count stays legible.
PROTEOLYSIS = "proteolysis"
THREE = {
    "Ala": "A",
    "Arg": "R",
    "Asn": "N",
    "Asp": "D",
    "Cys": "C",
    "Gln": "Q",
    "Glu": "E",
    "Gly": "G",
    "His": "H",
    "Ile": "I",
    "Leu": "L",
    "Lys": "K",
    "Met": "M",
    "Phe": "F",
    "Pro": "P",
    "Ser": "S",
    "Thr": "T",
    "Trp": "W",
    "Tyr": "Y",
    "Val": "V",
}
CODONS = {}
for _i, _base1 in enumerate("TCAG"):
    for _j, _base2 in enumerate("TCAG"):
        for _k, _base3 in enumerate("TCAG"):
            CODONS[_base1 + _base2 + _base3] = (
                "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[_i * 16 + _j * 4 + _k]
            )


def translate(dna: str) -> str:
    """The target's protein sequence, in whichever of the three frames reads through without stopping.

    A coding target is expected in frame, and most are; the frames are tried in order so that the few
    deposited with a leading partial codon still translate rather than being dropped.
    """
    clean = "".join(c for c in dna.upper() if c in "ACGT")
    best = ""
    for frame in (0, 1, 2):
        codons = [clean[i : i + 3] for i in range(frame, len(clean) - 2, 3)]
        protein = "".join(CODONS.get(c, "X") for c in codons)
        protein = protein.rstrip("*")
        if "*" not in protein and len(protein) > len(best):
            best = protein
    return best


def protein_sequences(sets: pd.DataFrame) -> pd.Series:
    """One protein sequence per score set, translated where the target is a coding sequence."""
    out = []
    for kind, sequence in zip(sets.sequence_type, sets.sequence, strict=True):
        if not isinstance(sequence, str) or not sequence:
            out.append("")
        elif kind == "protein":
            out.append(sequence.upper().rstrip("*"))
        else:
            out.append(translate(sequence))
    return pd.Series(out, index=sets.index)


def group_targets(sequences: pd.Series) -> dict[str, int]:
    """Give every distinct target sequence a group, merging a sequence into one that contains it.

    Two assays are on the same protein when they are on the same sequence, or when one is a construct cut
    out of the other -- a domain measured for abundance beside the full-length protein measured for
    activity is the case that matters and the case the published census handles through UniProt.
    """
    distinct = sorted({s for s in sequences if len(s) >= MIN_CONSTRUCT}, key=len, reverse=True)
    groups: dict[str, int] = {}
    representatives: list[str] = []
    for sequence in distinct:
        for number, representative in enumerate(representatives):
            if sequence in representative:
                groups[sequence] = number
                break
        else:
            groups[sequence] = len(representatives)
            representatives.append(sequence)
    return groups


def paired(frame: pd.DataFrame) -> pd.DataFrame:
    """Per target group: the readouts it carries, and whether it carries both."""
    readouts = frame.groupby("group")["kind"].apply(set)
    counts = frame.groupby(["group", "kind"]).size().unstack(fill_value=0)
    # Named after the longest member, which is the sequence the others sit inside: a group labelled from
    # whichever row came first gets the name of a fragment and, where organisms differ, the wrong species.
    longest = frame.loc[frame.groupby("group").protein.transform(len).groupby(frame.group).idxmax()]
    first = (
        longest.set_index("group")[["organism", "target_name"]]
        .rename(columns={"target_name": "target"})
        .join(
            frame.groupby("group").agg(
                sets=("urn", "size"),
                variants=("num_variants", "sum"),
                length=("protein", lambda s: s.str.len().max()),
                organisms=("organism", "nunique"),
            )
        )
    )
    out = first.join(counts).assign(both=readouts.apply(lambda s: {"abundance", "activity"} <= s))
    return out[out.both].drop(columns="both").sort_values("variants", ascending=False)


def overlap(frame: pd.DataFrame, dump: Path) -> pd.DataFrame:
    """Per group: how many single substitutions carry both readouts, which is what identifiability needs.

    Two assays attached to the same protein are not enough -- the published census's own rule is that a
    protein counts only when its *variants* carry both readouts -- and here the two assays are often on
    different constructs numbered from their own first residue. Because a group was built by containment,
    each construct's offset into the group's longest sequence is known exactly, so both sets can be put
    on one numbering. The reference residue each row names is then checked against that sequence, and the
    rows that disagree are counted rather than mapped, because a silently wrong offset would invent an
    overlap out of two assays that share nothing.
    """
    representative = frame.groupby("group").protein.apply(lambda s: max(s, key=len))
    wanted = {}
    for row in frame.itertuples():
        whole = representative[row.group]
        wanted[f"urn-mavedb-{row.urn.split(':')[-1]}.scores.csv"] = (
            row.group,
            row.kind,
            whole.find(row.protein),
            whole,
        )

    found, mismatched, parsed = [], 0, 0
    with tarfile.open(dump, "r|gz") as tar:
        for member in tar:
            got = wanted.get(Path(member.name).name)
            if got is None:
                continue
            group, kind, offset, whole = got
            handle = tar.extractfile(member)
            if handle is None or offset < 0:
                continue
            table = pd.read_csv(io.StringIO(handle.read().decode("utf-8", "replace")))
            column = next((c for c in ("hgvs_pro", "hgvs_p") if c in table.columns), None)
            if column is None:
                continue
            hits = table[column].astype(str).str.extract(MISSENSE).dropna()
            parsed += len(hits)
            for three_ref, where, three_alt in hits.itertuples(index=False):
                reference, alternate = THREE.get(three_ref), THREE.get(three_alt)
                position = int(where) + offset
                if reference is None or alternate is None or not 1 <= position <= len(whole):
                    mismatched += 1
                elif whole[position - 1] != reference:
                    mismatched += 1
                else:
                    found.append((group, kind, f"{reference}{position}{alternate}"))

    print(
        f"  parsed {parsed:,} substitutions from the groups' score sets; "
        f"{mismatched:,} named a reference residue the group's sequence does not carry and were dropped"
    )
    seen = pd.DataFrame(found, columns=["group", "kind", "variant"])
    rows = []
    for group, part in seen.groupby("group"):
        abundance = set(part[part.kind == "abundance"].variant)
        activity = set(part[part.kind == "activity"].variant)
        rows.append(
            {
                "group": group,
                "abundance_variants": len(abundance),
                "activity_variants": len(activity),
                "paired_variants": len(abundance & activity),
            }
        )
    return pd.DataFrame(rows).set_index("group")


def classify(frame: pd.DataFrame) -> pd.DataFrame:
    """Readout kind from the title, as the published census decides it, plus proteolysis.

    The published rule reads an abundance word or else says activity, and on the human sets that is
    right. Over the whole corpus it is not: a sixth of all current score sets are proteolysis assays --
    "trypsin digestion", "chymotrypsin digestion", and the combined free energy fitted from the pair --
    and proteolysis resistance is a folding readout, not an activity one. Left as activity they pair with
    an abundance assay on the same domain and manufacture an identifiable protein out of two readings of
    the same energy, which is the error this script exists to avoid. The shared ``readout_kind`` is not
    changed, because the human path never meets these sets and changing it would move published numbers;
    the correction is applied here, where the corpus-wide sets are.
    """
    domainome = frame.title.str.contains("domainome", case=False, na=False) | (
        frame.first_author.fillna("").str.startswith("Beltran")
    )
    data_kind = ["domainome" if d else "mavedb" for d in domainome]
    kind = [readout_kind(k, t) for k, t in zip(data_kind, frame.title, strict=True)]

    digestion = frame.title.str.contains(r"\b(?:tryp|chymotryp)sin digestion\b", case=False, na=False)
    # A "combined scores" set is the free energy fitted from a pair of digestions, so it is proteolysis
    # too -- but only where its own experiment holds those digestions. Elsewhere the same words mean an
    # experiment's two assays merged, which is a different thing and not ours to reinterpret.
    experiment = frame.urn.str.extract(r"urn:mavedb:(\d+)-", expand=False)
    proteolysis = set(experiment[digestion])
    combined = frame.title.str.contains("combined scores", case=False, na=False) & experiment.isin(
        proteolysis
    )
    folding = (digestion | combined).to_numpy()
    out = frame.assign(
        data_kind=data_kind,
        kind=[PROTEOLYSIS if f else k for k, f in zip(kind, folding, strict=True)],
    )
    print(f"  {int(folding.sum()):,} of {len(frame):,} sets are proteolysis assays, not activity assays")
    pd.DataFrame([{"sets": len(frame), "proteolysis": int(folding.sum())}]).to_parquet(
        OUT / "census_proteolysis.parquet", index=False
    )
    return out


def main() -> None:
    sets = pd.read_parquet(CACHE) if CACHE.exists() else score_sets(DUMP)
    if not CACHE.exists():
        OUT.mkdir(parents=True, exist_ok=True)
        sets.to_parquet(CACHE, index=False)
    current = sets[(~sets.superseded) & (sets.category == "protein_coding")].copy()
    current["protein"] = protein_sequences(current)
    usable = current[current.protein.str.len() >= MIN_CONSTRUCT].copy()
    groups = group_targets(usable.protein)
    usable["group"] = usable.protein.map(groups)
    usable = classify(usable)
    print(
        f"current protein-coding score sets: {len(current):,}, of which {len(usable):,} carry a target "
        f"sequence that translates, on {usable.group.nunique():,} target groups"
    )

    # The check that licenses the rest: sequence grouping, run on the human sets alone, against the
    # published census's UniProt grouping of the same sets.
    human = usable[usable.organism == "Homo sapiens"]
    by_sequence = paired(human)
    published = pd.read_parquet(OUT / "candidates.parquet")
    print(
        f"\nhuman check -- sequence grouping finds {len(by_sequence)} paired targets; "
        f"the published UniProt-keyed census found {published.uniprot_id.nunique()}"
    )
    mapped = human.dropna(subset=["uniprot_id"])
    agree = mapped.groupby("group").uniprot_id.nunique()
    print(
        f"  of the {len(agree)} groups holding a mapped human target, "
        f"{int((agree == 1).sum())} hold exactly one accession and {int((agree > 1).sum())} hold more"
    )
    found = set(mapped[mapped.group.isin(by_sequence.index)].uniprot_id)
    expected = set(published.uniprot_id)
    print(
        f"  recovers {len(found & expected)} of the {len(expected)} published paired proteins; "
        f"misses {sorted(expected - found)}; adds {sorted(found - expected)}"
    )
    # Both disagreements were read individually, and neither is the grouping going wrong. The three it
    # does not find are proteins whose two assays are on constructs that do not overlap -- SRC's
    # abundance is on the SH3 domain and its activity on the catalytic domain and the SH4 -- so they
    # share no variant and the published rule drops them at the next step anyway. The ones it adds are
    # PAX6 under two accessions, because MaveDB maps the domainome's homeobox construct to an isoform,
    # and rhodopsin, whose trafficking assays the title rule reads as activity.
    print("  both disagreements were checked by hand; see the comment in this script")

    # The three the sequence grouping does not find are not a failure of the grouping: their two assays
    # are on constructs that do not overlap at all -- SRC's abundance is on the SH3 domain and its
    # activity on the catalytic domain and the SH4 -- so they share no variant and the published rule
    # drops them too. Which is the point of counting variants rather than assays, below.
    others = usable[usable.organism != "Homo sapiens"]
    answer = paired(others)
    print(f"\nnon-human targets carrying both readouts: {len(answer)}")
    print("counting the variants that carry both, on the group's own numbering")
    counted = answer.join(overlap(others[others.group.isin(answer.index)], DUMP))
    columns = [
        "organism",
        "target",
        "sets",
        "abundance",
        "activity",
        "abundance_variants",
        "activity_variants",
        "paired_variants",
        "length",
    ]
    counted = counted[[c for c in columns if c in counted.columns]].sort_values(
        "paired_variants", ascending=False, na_position="last"
    )
    print(counted.to_string())
    usable_now = counted[counted.paired_variants.fillna(0) >= 500]
    print(
        f"\nof those, {len(usable_now)} meet the rule the paper applies to human proteins "
        f"(at least 500 variants carrying both readouts): {', '.join(usable_now.target)}"
    )

    counted.to_parquet(OUT / "census_all_organisms.parquet")
    print(f"\nwrote {OUT / 'census_all_organisms.parquet'}")


if __name__ == "__main__":
    main()
