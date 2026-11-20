"""Command line for the design loop, so a Nextflow task runs the same code a notebook does.

Two subcommands:

  plan   read a site map, screen the intent, pick the fixed set, write ProteinMPNN's input
  audit  check generated sequences against the fixed set and say whether any of it was touched

The audit is not a formality. A fixed-position file that is read but silently ignored -- a wrong chain
id, a mismatched pdb name -- produces designs that look fine and have changed exactly the residues the
campaign meant to protect.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from qafi_core import design


def parse_span(text: str | None) -> tuple[int, int] | None:
    """``"9-67"`` as a pair of 1-based positions, or None for the whole chain."""
    if not text:
        return None
    first, _, last = text.partition("-")
    try:
        span = (int(first), int(last))
    except ValueError:
        raise SystemExit(f"--span wants two positions like 9-67, got {text!r}") from None
    if span[0] > span[1]:
        raise SystemExit(f"--span is back to front: {text!r}")
    return span


def _plan(args: argparse.Namespace) -> None:
    sites = pd.read_parquet(args.sites)
    sites = sites[sites.uniprot_id == args.protein]
    if sites.empty:
        raise SystemExit(f"no site map rows for {args.protein}")

    # Rule B needs pLDDT, which the site map does not carry, so it is joined here. Designing a span
    # AlphaFold is not confident about is what produced 15d's 12-histidine run.
    residues = pd.read_parquet(args.residues, filters=[("uniprot_id", "in", [args.protein])])
    sites = sites.merge(residues[["position", "plddt"]], on="position", how="left")
    if sites.plddt.isna().any():
        raise SystemExit(f"{int(sites.plddt.isna().sum())} positions of {args.protein} have no pLDDT")

    span = parse_span(args.span)
    outside: list[int] = []
    if span is not None:
        # Everything outside the span has to be fixed explicitly. ProteinMPNN designs every position it
        # is not told to hold, so leaving them out of the file would redesign the whole chain while the
        # plan said one domain. The residue table, not the site map, defines "every position": the site
        # map can be missing rows and those positions would then silently become designable.
        inside = set(residues.loc[residues.position.between(*span), "position"].astype(int))
        outside = sorted(set(residues.position.astype(int)) - inside)
        sites = sites[sites.position.between(*span)]
        if sites.empty:
            raise SystemExit(f"{args.protein} has no site map rows in {args.span}")
        if len(sites) != len(inside):
            raise SystemExit(
                f"the site map has {len(sites)} rows in {args.span} but the chain has {len(inside)}; "
                "a missing row would become a designable position"
            )
        print(f"designing {args.span} only: {len(sites)} positions, {len(outside)} fixed outside it")
    sites = sites.sort_values("position").reset_index(drop=True)

    # the jsonl key has to be the pdb file's name, not the accession: ProteinMPNN matches on it and
    # silently designs everything if it does not find the entry.
    pdb_name = args.pdb_name or f"AF-{args.protein}-F1-model_v6"
    record = design.campaign(
        sites[["position", "fold_cost", "func_cost"]],
        protein=pdb_name,
        plddt=sites.plddt.values,
        chain=args.chain,
        criterion=args.criterion,
        budget=args.budget,
        intent=args.intent,
        note=args.note,
        also_fixed=outside,
        generator={"proteinmpnn": args.generator},
        model={"site_map": args.site_map_version},
        out_dir=args.out,
    )
    record["span"] = args.span or "whole chain"
    Path(args.out, f"{pdb_name}_provenance.json").write_text(
        json.dumps(record, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(
        f"{pdb_name}: {record['n_designable']} designable, "
        f"{record['n_fixed_by_ranking']} fixed by {record['criterion']} out of {record['n_positions']} "
        f"ranked, {record['n_fixed_outside_span']} fixed outside the span "
        f"({record['n_fixed']} fixed in all), "
        f"median pLDDT {record['screening']['span']['median_plddt']}, sha {record['fixed_sha256']}"
    )


def read_fasta(path: str | Path) -> tuple[str, list[str]]:
    """ProteinMPNN's output: the first record is the input sequence, the rest are the designs."""
    seqs = [
        line.strip()
        for line in Path(path).read_text().splitlines()
        if line.strip() and not line.startswith(">")
    ]
    if len(seqs) < 2:
        raise SystemExit(f"{path} has no designs")
    return seqs[0], seqs[1:]


def audit(native: str, designs: list[str], fixed: list[int]) -> dict:
    """How much each design changed, and whether it touched a position the campaign fixed."""
    protected = set(fixed)
    rows = []
    for i, d in enumerate(designs, start=1):
        if len(d) != len(native):
            raise SystemExit(f"design {i} is {len(d)} long, the input is {len(native)}")
        changed = {p for p in range(1, len(native) + 1) if native[p - 1] != d[p - 1]}
        rows.append({"design": i, "mutations": len(changed), "violations": sorted(changed & protected)})
    return {
        "designs": len(designs),
        "length": len(native),
        "fixed": len(protected),
        "per_design": rows,
        "clean": all(not r["violations"] for r in rows),
    }


def _audit(args: argparse.Namespace) -> None:
    record = json.loads(Path(args.fixed).read_text())
    # the provenance records where the file was written; a workflow stages it somewhere else, so
    # the path is only a fallback for an interactive run.
    jsonl = args.jsonl or record["fixed_positions_jsonl"]
    fixed_file = json.loads(Path(jsonl).read_text())
    positions = next(iter(next(iter(fixed_file.values())).values()))
    native, designs = read_fasta(args.fasta)
    got = audit(native, designs, positions)
    got["protein"] = record["protein"]
    got["fixed_sha256"] = record["fixed_sha256"]
    Path(args.out).write_text(json.dumps(got, indent=2) + "\n", encoding="utf-8")
    print(
        f"{got['protein']}: {got['designs']} designs, "
        f"{'no position violated' if got['clean'] else 'VIOLATIONS'}"
    )
    if not got["clean"]:
        raise SystemExit(1)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("plan", help="pick the positions a redesign must not change")
    p.add_argument("--sites", required=True)
    p.add_argument("--residues", required=True, help="the residue table holding pLDDT, for rule B")
    p.add_argument("--protein", required=True)
    p.add_argument(
        "--span",
        default=None,
        help="design only these positions, like 9-67; the default is the whole chain",
    )
    p.add_argument("--chain", default="A")
    p.add_argument(
        "--pdb-name",
        dest="pdb_name",
        default=None,
        help="the key ProteinMPNN matches on; defaults to the AlphaFold file name",
    )
    p.add_argument("--criterion", default="func", choices=sorted(design.CRITERIA))
    p.add_argument("--budget", type=float, default=0.5)
    p.add_argument("--intent", default="stability_engineering")
    p.add_argument("--note", default="")
    p.add_argument("--generator", default="unknown")
    p.add_argument("--site-map-version", dest="site_map_version", default="14d")
    p.add_argument("--out", default=".")
    p.set_defaults(func=_plan)

    a = sub.add_parser("audit", help="check the designs against the fixed set")
    a.add_argument("--fasta", required=True)
    a.add_argument("--fixed", required=True, help="the provenance json written by plan")
    a.add_argument(
        "--jsonl", default=None, help="the fixed-positions file; needed when it is not where plan left it"
    )
    a.add_argument("--out", required=True)
    a.set_defaults(func=_audit)

    args = parser.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
