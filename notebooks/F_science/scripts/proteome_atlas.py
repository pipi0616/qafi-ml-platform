"""Both energies of every possible missense substitution in the human proteome.

The paper's tests are on a handful of proteins measured both ways, and the site map that the position
classes and the drug pockets are built from covers 118. Nothing in the model restricts it to those: the
features exist for the whole reference proteome, so the decomposition can be run over all of it, which
turns the method into a resource rather than only a result -- two energies for every substitution of
every human protein, where the public alternatives give one number.

Memory bounds the batch size rather than time. The language model's residue vectors are 1,280 floats
each and every residue carries nineteen substitutions, so a batch is chosen by residue count and not by
protein count: the proteome's longest protein is longer than most batches would be.

Run:

    uv run python -I notebooks/F_science/scripts/proteome_atlas.py --limit 100     # pilot
    uv run python -I notebooks/F_science/scripts/proteome_atlas.py                 # all of it

Writes data/proteome/two_energy/positions/part-*.parquet, one row per position, and with --variants
also data/proteome/two_energy/variants/part-*.parquet, one row per substitution.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
import tomllib
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, "src")
sys.path.insert(0, str(Path(__file__).parents[3] / "databricks" / "src"))

from lakehouse import language_model as lm  # noqa: E402

from qafi_core import (
    energy,  # noqa: E402
    sites,  # noqa: E402
)

MODELS = Path("data/models")
PAIRED = Path("data/mavedb_paired")
OUT = Path("data/proteome/two_energy")
RESIDUES = MODELS / "proteome_residues.parquet"
BATCH_RESIDUES = 40_000


def checked(folder: Path) -> str:
    """A local weights folder, verified against the digest config/sources.toml pins for this revision.

    A resumed download can finish at the right length with the wrong bytes, and wrong weights would
    change every language-model feature silently rather than failing, so this is checked before a run
    that takes hours. Hashing 2.6 GB costs about ten seconds.
    """
    manifest = tomllib.loads(Path("config/sources.toml").read_text())
    want = next(d for d in manifest["dataset"] if d["name"] == "esm2-650m")["sha256"]
    for name, digest in want.items():
        got = hashlib.sha256((folder / name).read_bytes()).hexdigest()
        if got != digest:
            raise SystemExit(f"{folder / name} is not the pinned revision: {got} != {digest}")
    return str(folder)


def batches(lengths: pd.Series, budget: int) -> list[list[str]]:
    """Proteins grouped so that no group embeds more than ``budget`` residues at once."""
    groups: list[list[str]] = []
    current: list[str] = []
    total = 0
    for uniprot_id, length in lengths.items():
        if current and total + length > budget:
            groups.append(current)
            current, total = [], 0
        current.append(uniprot_id)
        total += length
    if current:
        groups.append(current)
    return groups


def plan(lengths: pd.Series, budget: int, folder: Path) -> list[list[str]]:
    """The batch plan, written once and reused, so that a resume cannot leave a gap.

    A run resumes by skipping the part files that already exist, and which proteins ``part-0007``
    holds depends on the residue budget. Resuming a half-finished run with a different budget would
    skip a part that used to hold three proteins and now holds two, and the third would never be
    scored -- a silent hole in the atlas rather than an error. So the plan is stored beside the parts
    and reused whatever the budget says; a run that wants a different budget has to start a new folder.
    """
    manifest = folder / "plan.json"
    if manifest.exists():
        stored = json.loads(manifest.read_text())
        if stored["budget"] != budget:
            print(
                f"  resuming the stored plan of {stored['budget']:,} residues per batch, not the"
                f" {budget:,} asked for: the existing parts are numbered by that plan"
            )
        if stored["proteins"] != len(lengths):
            raise SystemExit(
                f"the plan covers {stored['proteins']:,} proteins and this run has"
                f" {len(lengths):,}; the parts already written cannot be matched to it"
            )
        return [list(group) for group in stored["batches"]]
    groups = batches(lengths, budget)
    folder.mkdir(parents=True, exist_ok=True)
    manifest.write_text(json.dumps({"budget": budget, "proteins": len(lengths), "batches": groups}, indent=0))
    return groups


def summarise(folder: Path) -> dict:
    """What the atlas holds, counted from its own files and written beside them.

    The atlas is gigabytes and stays where it was computed. The paper quotes how large it is, and a
    number in the paper has to come from a file the archived release carries, so the two row counts are
    written here, each read from the metadata of the parts themselves. Counting the parts where the
    number is used instead would report an atlas of no positions wherever the atlas is not on disk,
    which is everywhere but the machine that made it.
    """
    counts = {}
    for table in ("positions", "variants"):
        files = sorted((folder / table).glob("part-*.parquet"))
        rows = int(sum(pq.ParquetFile(f).metadata.num_rows for f in files))
        counts[table] = {"parts": len(files), "rows": rows}
    (folder / "summary.json").write_text(json.dumps(counts, indent=1) + "\n")
    return counts


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit", type=int, default=0, help="score only this many proteins (a pilot)")
    parser.add_argument(
        "--summary",
        action="store_true",
        help="rewrite the summary of an atlas already on disk, without scoring anything",
    )
    parser.add_argument("--arm", default="9", help="which cached readout to score with")
    parser.add_argument("--variants", action="store_true", help="also write the per-substitution table")
    parser.add_argument("--budget", type=int, default=BATCH_RESIDUES)
    parser.add_argument(
        "--model",
        default=None,
        help="a local folder holding the pinned language model, instead of the Hugging Face cache",
    )
    args = parser.parse_args()
    if args.summary:
        print(summarise(OUT))
        return

    models = energy.load(PAIRED / f"energy_models_{args.arm}.pt")
    if not models:
        raise SystemExit(f"no cached models at {PAIRED}/energy_models_{args.arm}.pt")

    sequences = pd.read_parquet(MODELS / "proteome_sequences.parquet").set_index("uniprot_id").sequence
    # Longest first, so a batch that cannot fit fails on the first batch rather than after hours.
    lengths = sequences.str.len().sort_values(ascending=False)
    if args.limit:
        lengths = lengths.iloc[: args.limit]
    OUT.mkdir(parents=True, exist_ok=True)
    groups = plan(lengths, args.budget, OUT)
    print(
        f"{len(lengths):,} proteins, {lengths.sum():,} residues, {len(groups):,} batches "
        f"of at most {args.budget:,} residues"
    )

    positions_dir, variants_dir = OUT / "positions", OUT / "variants"
    positions_dir.mkdir(parents=True, exist_ok=True)
    if args.variants:
        variants_dir.mkdir(parents=True, exist_ok=True)

    network, tokenizer = lm.load(checked(Path(args.model)), revision=None) if args.model else lm.load()
    started = time.time()
    # The rate is measured over the residues this run actually scores, not over the ones a previous run
    # left behind, so a resumed run's estimate of the time left is the real one rather than an instant
    # one divided by the whole proteome.
    done_residues = 0
    todo = [part for part in range(len(groups)) if not (positions_dir / f"part-{part:04d}.parquet").exists()]
    left_residues = int(sum(lengths.loc[groups[part]].sum() for part in todo))
    if len(todo) < len(groups):
        print(
            f"resuming: {len(groups) - len(todo)} batches already written, "
            f"{left_residues:,} residues left to score"
        )
    for part, proteins in enumerate(groups):
        target = positions_dir / f"part-{part:04d}.parquet"
        if target.exists():
            continue
        residues = pd.read_parquet(RESIDUES, filters=[("uniprot_id", "in", proteins)])
        every = sites.score(
            models,
            residues,
            sequences.loc[proteins].to_dict(),
            lambda seqs: lm.read_proteins(seqs, network, tokenizer, embeddings=True),
        )
        by_position = sites.classify(every)
        by_position.to_parquet(target, index=False)
        if args.variants:
            keep = ["uniprot_id", "position", "wt_aa", "mut_aa", "ddg_fold", "ddg_func", "esm_delta"]
            columns = [c for c in keep if c in every.columns]
            every[columns].to_parquet(variants_dir / f"part-{part:04d}.parquet", index=False)

        done_residues += int(lengths.loc[proteins].sum())
        elapsed = time.time() - started
        rate = done_residues / elapsed
        remaining = (left_residues - done_residues) / rate / 3600
        print(
            f"  batch {part + 1}/{len(groups)}: {len(proteins):3d} proteins, "
            f"{len(every):,} substitutions, {rate:,.0f} residues/s, {remaining:.1f} h left",
            flush=True,
        )

    counts = summarise(OUT)
    print(
        f"\n{counts['positions']['rows']:,} positions in {counts['positions']['parts']} files, "
        f"{(time.time() - started) / 60:.1f} min"
    )


if __name__ == "__main__":
    main()
