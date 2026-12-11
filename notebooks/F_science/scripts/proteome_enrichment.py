"""Does the decomposition find annotated functional sites in proteins that played no part in it?

The site map in the paper covers 118 proteins, and the quarter-of-the-positions threshold that defines
a costly position was chosen while looking at them. The enrichment of annotated active and binding
sites in the functionally costly class is therefore a result about the proteins the method was built
on. The proteome atlas makes the harder version of the test available: the same classes, the same
annotations, the same curation, on every other human protein -- none of which contributed a label, a
parameter or a threshold.

Three things are reported for each class, for the decomposition and for the control built from burial
and a language model's log-odds:

* the pooled odds ratio against every other position, as in the paper;
* a protein-level bootstrap interval, because 11 million positions are not 11 million independent
  observations -- they are twenty thousand proteins' worth, and the protein is the unit that varies;
* a p-value from the within-protein null, which holds each protein's class sizes and its annotation
  count fixed and asks how often chance puts that many annotations in the class.

That null is the permutation the paper already uses, drawn from its exact distribution rather than by
shuffling: with each protein's class sizes and annotation count held, the annotated count in a class
is hypergeometric. ``--check`` runs it on the 118-protein site map and prints the published
permutation p-values beside it, so the fast path is shown to agree with the slow one before it is
trusted on a thousand times as many positions.

Run (after notebooks/F_science/scripts/proteome_atlas.py):

    uv run python -I notebooks/F_science/scripts/proteome_enrichment.py --check
    uv run python -I notebooks/F_science/scripts/proteome_enrichment.py

Writes data/proteome/enrichment.parquet and data/proteome/held_out_proteins.parquet.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, "src")

from qafi_core import energy, sites  # noqa: E402

ATLAS = Path("data/proteome/two_energy/positions")
OUT = Path("data/proteome")
SITES = Path("data/sites")
MODELS = Path("data/models")
PAIRED = Path("data/mavedb_paired")
SWISSPROT = Path("data/knowledge/uniprot_sprot_human.dat.gz")
RELATED = Path("data/homology/proteome_vs_fit.parquet")
CLASSES = ("functional", "structural", "mixed", "tolerant")


def non_metal_sites() -> pd.DataFrame:
    """The annotations the site map is judged against, under the curation rule the paper uses.

    A residue holding a structural zinc is annotated as a binding site and is not evidence about
    function, so metals are dropped here exactly as they are everywhere else that reads these
    annotations.
    """
    every = sites.known_sites_from_flatfile(SWISSPROT)
    return every[~every.metal]


def used_in_fitting() -> pd.DataFrame:
    """Every protein that contributed a label, a parameter or a threshold, and why.

    The readout's weights come from the paired proteins; the class definition's quantile and the
    comparison that justified it were settled on the site map's proteins; the held-out benchmark
    proteins informed which arm was carried forward. None of the three can appear in a test that
    claims to be about proteins the method has not seen.
    """
    rows = []
    for reason, frame, column in [
        ("paired training assays", pd.read_parquet(PAIRED / "variants.parquet"), "uniprot_id"),
        ("site map the quantile was chosen on", pd.read_parquet(SITES / "positions.parquet"), "uniprot_id"),
        ("held-out benchmark", pd.read_parquet(MODELS / "test_variants.parquet"), "uniprot_id"),
    ]:
        rows.append(pd.DataFrame({"uniprot_id": sorted(frame[column].unique()), "reason": reason}))
    return pd.concat(rows, ignore_index=True)


def atlas_positions(exclude: set[str]) -> pd.DataFrame:
    """The atlas's position table for the proteins outside ``exclude``, read part by part.

    The parts are read one at a time and filtered before being kept, because the whole table is eleven
    million rows and the point of this script is to run beside whatever else is on the machine.
    """
    frames = []
    for part in sorted(ATLAS.glob("part-*.parquet")):
        frame = pd.read_parquet(part)
        frames.append(frame[~frame.uniprot_id.isin(exclude)])
    if not frames:
        raise SystemExit(f"no atlas parts in {ATLAS}; run proteome_atlas.py first")
    return pd.concat(frames, ignore_index=True)


def trivial_classes(positions: pd.DataFrame) -> pd.DataFrame:
    """The same classes built from burial and a language model's log-odds, on the same positions.

    Burial stands in for "structural" and the position's mean log-odds for "functional", neither
    negated, since a buried position already has a low relative accessibility and a conserved one low
    log-odds. This is the baseline the result has to beat: if one conservation score and one
    accessibility number sort annotated sites as well as two fitted energies do, the decomposition is
    not what is doing the work.
    """
    order = {a: i for i, a in enumerate(energy.AMINO_ACIDS)}
    wanted = set(zip(positions.uniprot_id, positions.position, strict=True))
    columns = ["uniprot_id", "position", "aa", "logprobs", "rsa"]
    kept = []
    # Row group at a time: the log-odds column is twenty floats per residue, and materialising it for
    # the whole proteome at once costs more memory than the atlas run itself.
    handle = pq.ParquetFile(MODELS / "proteome_residues.parquet")
    for batch in handle.iter_batches(batch_size=200_000, columns=columns):
        frame = batch.to_pandas()
        frame = frame[[(u, p) in wanted for u, p in zip(frame.uniprot_id, frame.position, strict=True)]]
        if frame.empty:
            continue
        logprobs = np.stack(frame.logprobs.to_numpy())
        wild_type = logprobs[np.arange(len(frame)), [order[a] for a in frame.aa]]
        mean_odds = (logprobs.sum(axis=1) - wild_type) / (logprobs.shape[1] - 1) - wild_type
        kept.append(
            pd.DataFrame(
                {
                    "uniprot_id": frame.uniprot_id.to_numpy(),
                    "position": frame.position.to_numpy(),
                    "fake_fold": frame.rsa.to_numpy().astype("float32"),
                    "fake_func": mean_odds.astype("float32"),
                }
            )
        )
    slim = pd.concat(kept, ignore_index=True)
    return sites.classify(slim, fold="fake_fold", func="fake_func")


def counts(positions: pd.DataFrame, annotated: pd.DataFrame) -> pd.DataFrame:
    """Per protein and class: how many positions, and how many of them are annotated.

    Everything downstream -- the odds ratio, the bootstrap and the null -- is a function of this table,
    which is why it is built once. It also makes the unit of analysis visible: one row per protein per
    class, not one per position.
    """
    known = set(zip(annotated.uniprot_id, annotated.position, strict=True))
    marked = positions.assign(
        annotated=[(u, p) in known for u, p in zip(positions.uniprot_id, positions.position, strict=True)]
    )
    table = (
        marked.groupby(["uniprot_id", "position_is"])
        .agg(positions=("annotated", "size"), annotated=("annotated", "sum"))
        .reset_index()
        .pivot(index="uniprot_id", columns="position_is", values=["positions", "annotated"])
        .fillna(0)
        .astype(int)
    )
    for kind in ("positions", "annotated"):
        for name in CLASSES:
            if (kind, name) not in table.columns:
                table[(kind, name)] = 0
    return table.sort_index(axis=1)


def odds(table: pd.DataFrame, name: str) -> float:
    """The pooled odds ratio of annotation in one class against every other position."""
    inside_hit = table[("annotated", name)].sum()
    inside = table[("positions", name)].sum() - inside_hit
    outside_hit = sum(table[("annotated", other)].sum() for other in CLASSES if other != name)
    outside = sum(table[("positions", other)].sum() for other in CLASSES if other != name) - outside_hit
    if not (inside and outside_hit):
        return float("nan")
    return float((inside_hit / inside) / (outside_hit / outside))


def bootstrap(table: pd.DataFrame, name: str, draws: int = 2000, seed: int = 0) -> tuple[float, float]:
    """A percentile interval for the odds ratio over proteins resampled with replacement.

    Positions within a protein share its annotation density and its thresholds, so the interval that
    means anything at this scale is the one that varies the protein.
    """
    rng = np.random.default_rng(seed)
    values = np.empty(draws)
    for draw in range(draws):
        picked = rng.integers(0, len(table), len(table))
        values[draw] = odds(table.iloc[picked], name)
    finite = values[np.isfinite(values)]
    return float(np.percentile(finite, 2.5)), float(np.percentile(finite, 97.5))


def null_share(
    table: pd.DataFrame, name: str, draws: int = 2000, seed: int = 0
) -> tuple[float, float, float]:
    """The annotated share of a class, the share chance puts there, and a one-sided p-value.

    The null holds each protein's class sizes and its total annotation count and asks which positions
    carry the annotations, which is the within-protein permutation the paper uses. Under it the
    annotated count in a class is hypergeometric, so the draws are taken from that distribution instead
    of by shuffling eleven million labels two thousand times.
    """
    total = table[[("positions", c) for c in CLASSES]].sum(axis=1).to_numpy()
    hits = table[[("annotated", c) for c in CLASSES]].sum(axis=1).to_numpy()
    size = table[("positions", name)].to_numpy()
    observed = table[("annotated", name)].sum() / max(size.sum(), 1)
    keep = (total > 0) & (size > 0) & (hits > 0) & (hits < total)
    rng = np.random.default_rng(seed)
    drawn = rng.hypergeometric(
        np.repeat(hits[keep][None, :], draws, axis=0),
        np.repeat((total - hits)[keep][None, :], draws, axis=0),
        np.repeat(size[keep][None, :], draws, axis=0),
    )
    # The classes of a protein with no annotation, or with every position annotated, contribute their
    # positions to the denominator and a fixed count to the numerator under any shuffle.
    fixed = table.loc[~keep, ("annotated", name)].sum()
    null = (drawn.sum(axis=1) + fixed) / max(size.sum(), 1)
    side = (null >= observed).mean() if name in ("functional", "mixed") else (null <= observed).mean()
    return float(observed), float(null.mean()), float((side * draws + 1) / (draws + 1))


def report(label: str, table: pd.DataFrame, draws: int) -> list[dict]:
    rows = []
    for name in CLASSES:
        ratio = odds(table, name)
        low, high = bootstrap(table, name, draws)
        observed, chance, p = null_share(table, name, draws)
        rows.append(
            {
                "classes": label,
                "class": name,
                "proteins": int((table[("positions", name)] > 0).sum()),
                "positions": int(table[("positions", name)].sum()),
                "annotated": int(table[("annotated", name)].sum()),
                "annotated share": observed,
                "null share": chance,
                "odds ratio": ratio,
                "odds ratio low": low,
                "odds ratio high": high,
                "p": p,
            }
        )
        print(
            f"  {label:26s} {name:11s} {rows[-1]['positions']:>10,} positions  "
            f"{ratio:6.2f}x [{low:.2f}, {high:.2f}]  "
            f"share {observed:.5f} vs {chance:.5f}  p {p:.4f}"
        )
    return rows


def check(draws: int) -> None:
    """The fast null against the published permutation, on the site map it was published on."""
    positions = pd.read_parquet(SITES / "positions.parquet")
    annotated = non_metal_sites()
    table = counts(positions, annotated)
    published = pd.read_parquet(SITES / "enrichment_permutation.parquet")
    published = published[published.classes == "ours"].set_index("class")
    print(f"the published site map, {len(table)} proteins and {len(positions):,} positions")
    for name in ("functional", "structural"):
        observed, chance, p = null_share(table, name, draws)
        was = published.loc[name]
        print(
            f"  {name:11s} share {observed:.5f} (published {was['annotated share']:.5f})  "
            f"null {chance:.5f} (published {was['null share']:.5f})  "
            f"p {p:.4f} (published {was['p']:.4f})"
        )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--draws", type=int, default=2000)
    parser.add_argument("--check", action="store_true", help="only verify the null against the paper")
    parser.add_argument("--no-control", action="store_true", help="skip the burial and log-odds control")
    parser.add_argument(
        "--unrelated",
        action="store_true",
        help="also leave out every protein with a detectable homologue among the fitted sequences",
    )
    args = parser.parse_args()

    if args.check:
        check(args.draws)
        return

    excluded = used_in_fitting()
    target = "enrichment.parquet"
    if args.unrelated:
        # Contributing nothing to the fit is not the same as being unrelated to what was fitted: the
        # paralogues of a fitted receptor are in the held-out proteome. This removes every protein
        # MMseqs2 can align to a fitted sequence at E < 1e-3, and writes beside the main result
        # rather than over it, because it is a check on that result and not a replacement for it.
        hits = pd.read_parquet(RELATED)
        related = sorted(set(hits.loc[hits.evalue < 1e-3, "query"]) - set(excluded.uniprot_id))
        print(f"{len(related):,} further proteins left out for a homologue among the fitted sequences")
        excluded = pd.concat(
            [excluded, pd.DataFrame({"uniprot_id": related, "reason": "homologue of a fitted sequence"})],
            ignore_index=True,
        )
        target = "enrichment_unrelated.parquet"
    annotated = non_metal_sites()
    positions = atlas_positions(set(excluded.uniprot_id))
    carries = positions.uniprot_id.isin(set(annotated.uniprot_id))
    print(
        f"{positions.uniprot_id.nunique():,} proteins held out of every fitting step, "
        f"{len(positions):,} positions, of which "
        f"{positions.loc[carries, 'uniprot_id'].nunique():,} proteins carry an annotation "
        f"({excluded.uniprot_id.nunique()} proteins excluded)"
    )

    rows = report("ours", counts(positions, annotated), args.draws)
    if not args.no_control:
        control = trivial_classes(positions[["uniprot_id", "position"]])
        rows += report("burial and language model", counts(control, annotated), args.draws)

    OUT.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_parquet(OUT / target, index=False)
    if not args.unrelated:
        excluded.to_parquet(OUT / "held_out_proteins.parquet", index=False)
    print(f"wrote {OUT}/{target}")


if __name__ == "__main__":
    main()
