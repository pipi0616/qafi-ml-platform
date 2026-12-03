"""A fourth held-out paired protein, and the first one that is not human.

The paper's held-out exam for the decomposition runs on three proteins measured both ways, and the
functional axis's weakness is openly a power problem: with so few proteins neither the cross-validation
nor the specific cases can say much. The census extended beyond human (``census_all_organisms.py``)
turned up exactly one more target in the whole public corpus that meets the paper's own rule, and it is
a good one -- SARS-CoV-2 PLpro, abundance and activity measured on the same 316-residue construct, with
5,833 variants carrying both readouts, more than KRAS has.

Nothing about it was seen in training. It is not human, so it is outside the corpus the readout was
fitted on; it is viral, so it is outside the kingdom; and its two assays were never ingested. That makes
it the cleanest test in this work of whether the thermodynamic readout is a property of the measurements
rather than of the human training set.

Three stages, each cached, because the middle one loads the language model and the machine cannot hold
that beside a proteome-scale run:

    plpro_holdout.py --labels                                  # the two assays, oriented and scaled
    plpro_holdout.py --structure --pdb data/plpro/predicted.pdb # per-residue structure features
    plpro_holdout.py --language-model --model data/esm2-650m/weights
    plpro_holdout.py --exam                                    # the two tests

The construct is its own reference: MaveDB maps no UniProt accession to a viral target, and the assays
number from the construct's first residue, so positions here are construct positions 1-316 and the
sequence the score sets carry is the sequence everything is computed on.

Writes data/plpro/.
"""

from __future__ import annotations

import argparse
import io
import re
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, "src")
sys.path.insert(0, str(Path(__file__).parents[3] / "databricks" / "src"))

from scipy import stats  # noqa: E402

from qafi_core import energy, sites, stability, validation  # noqa: E402


def rho(a, b) -> float:
    return float(stats.spearmanr(a, b).statistic)


DUMP = Path("data/mavedb_dump/mavedb-dump.tar.gz")
PAIRED = Path("data/mavedb_paired")
OUT = Path("data/plpro")
# Both arms of one deposition: the abundance and the activity map of the same variant library. The
# drug-escape sets are not used, because escape from a compound is not a loss of function of the
# protease.
ASSAYS = {
    "urn:mavedb:00000672-d-3": ("abundance", "PLpro Abundance - All variants"),
    "urn:mavedb:00000672-a-1": ("activity", "PLpro Activity - all variants"),
    # The third set is not another readout to predict. PLpro here sits under doxycycline control and
    # some variants express without it, so a variant can cleave the biosensor before induction and
    # score as active for a reason that has nothing to do with its catalysis. The depositors measured
    # that leak on the same library and say in the set's own description that it "can be used to
    # normalise other activity datasets in the experiment set". An earlier version of this script
    # called the leak a property of the vector and left it out, which is wrong: it is a property of the
    # variant, and leaving it in the activity score puts an expression effect into the arm that is
    # supposed to carry catalysis.
    "urn:mavedb:00000672-c-1": ("leaky", "PLpro Leaky Expression - All variants"),
}
# Each arm's synonymous wild-type barcodes were deposited as their own score set, on the same
# experiment's scale, and they are the intact anchor the direction rule asks for.
SYNONYMOUS = {
    "urn:mavedb:00000672-d-3": "urn:mavedb:00000672-d-4",
    "urn:mavedb:00000672-a-1": "urn:mavedb:00000672-a-2",
    "urn:mavedb:00000672-c-1": "urn:mavedb:00000672-c-2",
}
PROTEIN = "PLPRO_SARS2"
# AlphaFold's own cutoff for a region it does not trust, used here for the same purpose: below it the
# predicted geometry turns out to be uncorrelated with the crystal structure's, above it almost identical.
CONFIDENT = 50
# A crystal structure of the same protease, to check the predicted geometry against something measured.
REFERENCE = OUT / "reference" / "6wzu.pdb"
WINSOR = 0.002  # the quantile each set is clipped to at both ends, as in the published label pipeline
THREE = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G",
    "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S",
    "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}  # fmt: skip
ONE = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)(?:([A-Z][a-z]{2})|(=))$")


def construct() -> str:
    """The sequence both assays were measured on, taken from the score sets' own target."""
    sys.path.insert(0, str(Path(__file__).parent))
    from census_all_organisms import CACHE, protein_sequences

    sets = pd.read_parquet(CACHE)
    mine = sets[sets.urn.isin(ASSAYS)].copy()
    mine["protein"] = protein_sequences(mine)
    sequences = set(mine.protein)
    if len(sequences) != 1:
        raise SystemExit(f"the assays carry {len(sequences)} different target sequences")
    return sequences.pop()


def scores(urns) -> pd.DataFrame:
    """The deposited score tables of the named sets, from the bulk dump."""
    wanted = {f"urn-mavedb-{u.split(':')[-1]}.scores.csv": u for u in urns}
    frames = []
    with tarfile.open(DUMP, "r|gz") as tar:
        for member in tar:
            urn = wanted.get(Path(member.name).name)
            if urn is None:
                continue
            handle = tar.extractfile(member)
            if handle is None:
                continue
            table = pd.read_csv(io.StringIO(handle.read().decode("utf-8", "replace")))
            frames.append(table.assign(urn=urn))
    if len(frames) != len(wanted):
        raise SystemExit(f"found {len(frames)} of {len(wanted)} score tables in the dump")
    return pd.concat(frames, ignore_index=True)


def parse(table: pd.DataFrame, sequence: str) -> pd.DataFrame:
    """One row per protein-level change, classified, with the reference residue checked.

    Nonsense is tested before missense because "Ter" parses as an amino acid, which is the same trap the
    published pipeline calls out.
    """
    column = next(c for c in ("hgvs_pro", "hgvs_p") if c in table.columns)
    column_score = next(c for c in ("scores.score", "score") if c in table.columns)
    out = table.assign(hgvs=table[column].astype(str), score=table[column_score])
    parts = out.hgvs.str.extract(ONE)
    out["ref_aa"] = parts[0].map(THREE)
    out["position"] = pd.to_numeric(parts[1], errors="coerce")
    out["alt_aa"] = parts[2].map(THREE)
    nonsense = parts[2] == "Ter"
    # A synonymous row is written either as a change back to the same residue or -- for the wild-type
    # barcodes deposited as their own set -- as a bare "p.=" carrying no position, which is all an
    # anchor needs to carry.
    synonymous = parts[3].notna() | (out.ref_aa == out.alt_aa) | out.hgvs.str.fullmatch(r"p\.=")
    out["what"] = np.select(
        [nonsense, synonymous, out.alt_aa.notna()],
        ["nonsense", "synonymous", "missense"],
        default="other",
    )
    located = out.position.between(1, len(sequence))
    out["reference_agrees"] = located & (
        out.position.where(located, 1).astype(int).map(lambda p: sequence[p - 1]) == out.ref_aa
    )
    return out


def labels() -> None:
    sequence = construct()
    table = parse(scores(list(ASSAYS) + list(SYNONYMOUS.values())), sequence)
    # Each synonymous set is folded into the arm it anchors, so that one arm's anchors and its
    # measurements are read off one frame on one scale.
    arm = {**{u: u for u in ASSAYS}, **{v: k for k, v in SYNONYMOUS.items()}}
    table["arm"] = table.urn.map(arm)
    table["kind_readout"] = table.arm.map(lambda u: ASSAYS[u][0])
    print(f"construct: {len(sequence)} residues, {sequence[:24]}...")
    print(table.groupby(["kind_readout", "what"]).size().unstack(fill_value=0).to_string())

    missense = table[(table.what == "missense") & table.score.notna()]
    agree = missense.groupby("kind_readout").reference_agrees.mean()
    print(f"\nreference residue agrees with the construct: {agree.round(4).to_dict()}")
    if (agree < 0.95).any():
        raise SystemExit("a set locates fewer than 95% of its variants on the construct")

    # Direction from the assay's own anchors, never from a model: synonymous variants are the intact end
    # and nonsense the lost end, so their medians settle which way the scores run.
    rows = []
    for urn, part in table[table.score.notna()].groupby("arm"):
        kind, title = ASSAYS[urn]
        anchors = part.groupby("what").score.median()
        if not {"synonymous", "nonsense"} <= set(anchors.index):
            raise SystemExit(f"{urn} carries no anchors; the published rule would orient it on a sibling")
        sign = 1.0 if anchors["synonymous"] > anchors["nonsense"] else -1.0
        rows.append(
            {
                "urn": urn,
                "kind_readout": kind,
                "title": title,
                "synonymous": anchors["synonymous"],
                "nonsense": anchors["nonsense"],
                "missense": anchors.get("missense", np.nan),
                "sign": sign,
                "n_synonymous": int((part.what == "synonymous").sum()),
                "n_nonsense": int((part.what == "nonsense").sum()),
            }
        )
    orientation = pd.DataFrame(rows)
    print(f"\norientation from the anchors\n{orientation.round(3).to_string(index=False)}")

    keep = missense[missense.reference_agrees].copy()
    keep = keep.merge(
        orientation[["urn", "sign", "kind_readout", "title"]].rename(columns={"urn": "arm"}),
        on=["arm", "kind_readout"],
    )
    low = keep.groupby("arm").score.transform(lambda s: s.quantile(WINSOR))
    high = keep.groupby("arm").score.transform(lambda s: s.quantile(1 - WINSOR))
    keep["label"] = keep.sign * keep.score.clip(low, high)
    keep = keep.assign(
        uniprot_id=PROTEIN,
        uniprot_position=keep.position.astype(int),
        dataset_id=keep.arm,
        data_kind="mavedb",
    )
    columns = [
        "dataset_id",
        "data_kind",
        "uniprot_id",
        "uniprot_position",
        "ref_aa",
        "alt_aa",
        "label",
        "score",
        "sign",
        "kind_readout",
        "title",
    ]
    OUT.mkdir(parents=True, exist_ok=True)
    keep[columns].to_parquet(OUT / "labels.parquet", index=False)
    Path(OUT / "construct.txt").write_text(sequence + "\n")

    shared = keep.pivot_table(
        index=["uniprot_position", "alt_aa"], columns="kind_readout", values="label", aggfunc="first"
    ).dropna()
    print(
        f"\n{len(keep):,} labelled missense rows; {len(shared):,} variants carry both readouts "
        f"at {shared.index.get_level_values(0).nunique()} positions"
    )
    print(f"wrote {OUT / 'labels.parquet'}")


def structure_features(pdb: Path) -> None:
    """Per-residue structure features from a predicted model of the construct.

    A predicted model and not an experimental one, because the feature the network calls ``plddt`` is
    read straight off the B-factor column, and every structure it was trained on -- the mega-scale
    domains and the human AlphaFold models alike -- carries a prediction confidence there. An X-ray
    temperature factor occupies the same column with the opposite meaning, so using one would corrupt a
    feature silently rather than fail.
    """
    from lakehouse import structure as struct

    sequence = Path(OUT / "construct.txt").read_text().strip()
    text = pdb.read_text()
    frame = struct.fragment_features(text)
    if len(frame) != len(sequence):
        raise SystemExit(f"the model has {len(frame)} residues and the construct {len(sequence)}")
    if "".join(frame.aa) != sequence:
        raise SystemExit("the predicted model's sequence is not the construct's")
    # ESMFold's API writes its confidence on 0-1; every structure this model was trained on carries
    # pLDDT on 0-100, and the feature is used unscaled, so the units have to be made to match.
    if frame.plddt.max() <= 1.0:
        frame["plddt"] = frame.plddt * 100
        print("  rescaled the model's confidence from 0-1 to 0-100")
    weak = int((frame.plddt < 50).sum())
    print(f"  pLDDT over the construct: median {frame.plddt.median():.1f}, {weak} residues below 50")
    frame.assign(domain=PROTEIN)[
        ["domain", "position", "aa", "plddt", "rsa", "contacts_8", "contacts_12", "hse_up", "hse_down"]
    ].to_parquet(OUT / "structure.parquet", index=False)
    print(f"wrote structure features for {len(frame)} residues")
    if REFERENCE.exists():
        against_experiment(frame, sequence)


def against_experiment(predicted: pd.DataFrame, sequence: str) -> None:
    """Whether the predicted geometry is the real geometry, judged against a crystal structure.

    A held-out protein's structure features are only as good as the model they come from, and a
    confidence number is a claim about the model, not a measurement of it. The crystal structure settles
    it per residue, and the answer decides which positions the exam runs on -- chosen here, from the
    model's own confidence against an independent structure, rather than later from the results.
    """
    from lakehouse import structure as struct

    lines = [
        line
        for line in REFERENCE.read_text().splitlines()
        if not line.startswith(("ATOM", "HETATM", "ANISOU", "TER")) or (len(line) > 21 and line[21] == "A")
    ]
    crystal = struct.fragment_features(
        "\n".join(line for line in lines if not line.startswith(("HETATM", "ANISOU")))
    )
    deposited = "".join(crystal.aa)
    # The deposited construct carries its own leading residues, so the two numberings are offset; the
    # offset is the one that makes the most residues agree, and it has to explain nearly all of them.
    offsets = range(-12, 13)
    scored = {
        off: sum(
            1 for i, aa in enumerate(sequence) if 0 <= i + off < len(deposited) and deposited[i + off] == aa
        )
        for off in offsets
    }
    offset = max(scored, key=scored.get)
    if scored[offset] < 0.9 * len(sequence):
        print(f"  the crystal structure matches only {scored[offset]} residues; comparison skipped")
        return
    first = int(crystal.position.min())
    by_position = crystal.set_index("position")
    rows = [
        {
            "position": i,
            "rsa_crystal": by_position.loc[j, "rsa"],
            "contacts_crystal": by_position.loc[j, "contacts_12"],
        }
        for i, aa in enumerate(sequence, start=1)
        for j in [first + (i - 1) + offset]
        if j in by_position.index and by_position.loc[j, "aa"] == aa
    ]
    both = pd.DataFrame(rows).merge(predicted, on="position")
    out = []
    for part, name in [
        (both, "every residue"),
        (both[both.plddt >= CONFIDENT], f"pLDDT at least {CONFIDENT}"),
        (both[both.plddt < CONFIDENT], f"pLDDT below {CONFIDENT}"),
    ]:
        if len(part) < 5:
            continue
        out.append(
            {
                "residues": name,
                "n": len(part),
                "rsa": float(stats.spearmanr(part.rsa, part.rsa_crystal).statistic),
                "contacts_12": float(stats.spearmanr(part.contacts_12, part.contacts_crystal).statistic),
            }
        )
    answer = pd.DataFrame(out)
    answer.to_parquet(OUT / "structure_check.parquet", index=False)
    print(f"\nagainst the crystal structure {REFERENCE.stem.upper()}, Spearman per residue")
    print(answer.round(3).to_string(index=False))


def language_features(model_folder: Path | None) -> None:
    """The pinned language model's reading of the construct: log-probabilities and residue vectors.

    Its own stage because loading the model costs a few gigabytes, which cannot be spared while a
    proteome-scale run holds the machine.
    """
    from lakehouse import language_model as lm

    sequence = Path(OUT / "construct.txt").read_text().strip()
    network, tokenizer = lm.load(str(model_folder), revision=None) if model_folder else lm.load()
    logprobs, vectors = lm.read_proteins([sequence], network, tokenizer, embeddings=True)[0]
    np.save(OUT / "logprobs.npy", logprobs)
    np.save(OUT / "vectors.npy", vectors.astype(np.float16))
    pd.DataFrame({"domain": PROTEIN, "position": np.arange(1, len(sequence) + 1)}).to_parquet(
        OUT / "index.parquet", index=False
    )
    print(f"wrote language-model features for {len(sequence)} residues, vectors {vectors.shape}")


def exam(arm: str) -> None:
    """The two tests the paper runs on every held-out paired protein, on this one."""
    models = energy.load(PAIRED / f"energy_models_{arm}.pt")
    if not models:
        raise SystemExit(f"no cached models at {PAIRED}/energy_models_{arm}.pt")

    rows = pd.read_parquet(OUT / "labels.parquet")
    wide = rows.pivot_table(
        index=["uniprot_position", "ref_aa", "alt_aa"],
        columns="kind_readout",
        values="label",
        aggfunc="first",
    ).reset_index()
    both = wide.dropna(subset=["abundance", "activity", "leaky"]).copy()
    table = stability.add_features(
        both.assign(
            domain=PROTEIN, position=both.uniprot_position, wt_aa=both.ref_aa, mut_aa=both.alt_aa, ddg=0.0
        ),
        pd.read_parquet(OUT / "structure.parquet"),
        pd.read_parquet(OUT / "index.parquet"),
        np.load(OUT / "logprobs.npy"),
    )
    vectors = np.load(OUT / "vectors.npy").astype(np.float32)
    fold, func = zip(
        *(energy.energies(m, s, table, vectors, energy.FEATURES) for m, s, _ in models), strict=True
    )
    table["predicted_fold"], table["predicted_func"] = np.mean(fold, axis=0), np.mean(func, axis=0)

    # The positions the exam runs on are the ones whose predicted structure the crystal structure
    # agrees with. Below the confidence cutoff the predicted burial and contact counts correlate with
    # the measured ones at about zero (see --structure), so three of the model's nine features are
    # noise there. The restriction comes from the structure check and not from the results, and the
    # unrestricted answer is reported beside it.
    confident = set(pd.read_parquet(OUT / "structure.parquet").query(f"plddt >= {CONFIDENT}").position)
    # Two readings of the activity arm. As deposited it is the cleavage score after induction, which
    # also counts the cleavage a leaky variant achieved before any induction. Corrected, the measured
    # leak is subtracted from it, which is what the leak set's own description offers it for;
    # subtraction is the natural form on an enrichment-score scale, but it is not necessarily the one
    # the publication used, and the publication's normalised scores are not what MaveDB holds.
    readings = {
        "as deposited": table.activity,
        "minus the measured leak": table.activity - table.leaky,
    }
    out = []
    for how, activity in readings.items():
        scored = table.assign(activity=activity)
        for where, part in [
            (
                f"predicted structure confident (pLDDT >= {CONFIDENT})",
                scored[scored.uniprot_position.isin(confident)],
            ),
            ("every position", scored),
        ]:
            part = part.copy()
            # The part of activity that abundance does not explain, by the same isotonic fit the paper
            # uses. It is fitted inside each set of positions, so the restricted answer is not a
            # residual carried over from rows it no longer contains.
            part["function"] = sites.beyond_abundance(part.abundance, part.activity)
            out += exam_rows(arm, where, part, how)
    answer = pd.DataFrame(out)
    answer.to_parquet(OUT / "holdout.parquet", index=False)
    table.to_parquet(OUT / "predictions.parquet", index=False)
    print(answer.round(4).to_string(index=False))
    print(f"\nwrote {OUT / 'holdout.parquet'}")


def exam_rows(arm: str, where: str, table: pd.DataFrame, how: str) -> list[dict]:
    """Abundance against the folding energy, the activity residual against the functional one."""
    out = []
    for what, measured, right, wrong in [
        ("abundance ~ folding energy", "abundance", "predicted_fold", "predicted_func"),
        ("activity beyond abundance ~ functional energy", "function", "predicted_func", "predicted_fold"),
    ]:
        result = validation.bootstrap_gap(table, measured, right, wrong, group="uniprot_position")
        against_esm = validation.bootstrap_gap(table, measured, right, "esm_delta", group="uniprot_position")
        out.append(
            {
                "model": arm,
                "protein": "PLpro",
                "activity read": how,
                "positions_used": where,
                "test": what,
                "mutations": len(table),
                "positions": int(table.uniprot_position.nunique()),
                "right_energy": rho(table[measured], table[right]),
                "wrong_energy": rho(table[measured], table[wrong]),
                "esm2": rho(table[measured], table.esm_delta),
                "esm2_p": against_esm["p"],
                "right_energy_wins": result["wins"],
                "p_one_sided": result["p"],
                "gap": result["gap"],
            }
        )
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--labels", action="store_true")
    parser.add_argument("--structure", action="store_true")
    parser.add_argument("--language-model", action="store_true", dest="language_model")
    parser.add_argument("--exam", action="store_true")
    parser.add_argument("--arm", default="9")
    parser.add_argument("--model", default=None, help="a local folder holding the pinned language model")
    parser.add_argument("--pdb", default="data/plpro/predicted.pdb")
    args = parser.parse_args()
    if not (args.labels or args.structure or args.language_model or args.exam):
        raise SystemExit("pick a stage: --labels, --structure, --language-model or --exam")
    if args.labels:
        labels()
    if args.structure:
        structure_features(Path(args.pdb))
    if args.language_model:
        language_features(Path(args.model) if args.model else None)
    if args.exam:
        exam(args.arm)


if __name__ == "__main__":
    main()
