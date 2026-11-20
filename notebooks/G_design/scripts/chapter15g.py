"""15g: rule B as a gate, and the prediction 15f made about what that would fix.

15f found two things wrong with 15d's demonstration. The first was the target: 97% of its changes landed
on positions AlphaFold has no confidence about, and the sequences there decayed into repeats. The second
was that five aggregation rules picked three different winners, so there was no defensible way to say
which design was best.

15f then made a prediction: design only the confidently folded span, and the aggregation disagreement
should shrink, because it was being driven by hundreds of near-zero energies from the disordered region.
This script runs that experiment.

What changed in the code, not only in the notebook:

  * ``design.PLDDT_FLOOR`` and ``design.screen_span`` -- rule B, enforced
  * ``design.campaign`` now requires ``plddt``, so a caller cannot skip the gate
  * ``design.campaign`` takes ``also_fixed`` for the residues outside the designed span, because
    ProteinMPNN rewrites every position it is not told to hold
  * ``design_cli plan`` takes ``--residues`` and ``--span``

The energies are read from 15f's table rather than recomputed: it already covers every position of this
protein against all 19 alternatives, so a design is a join.

Writes: data/models/design_changes_15g.parquet -- one row per change per design, with both energies
"""

import itertools
import json
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

from qafi_core import design, design_cli

ROOT = Path.cwd()
MODELS = ROOT / "data/models"
OUT = ROOT / "results/design_15g/O00257"
MPNN = ROOT / "data/tools/proteinmpnn"
PDB = ROOT / "data/structures_test/AF-O00257-F1-model_v6.pdb"
TARGET, SPAN, PDB_NAME = "O00257", (9, 67), "AF-O00257-F1-model_v6"

# --- 1. what to design: the longest span AlphaFold is confident about -----------------------------
residues = pd.read_parquet(
    MODELS / "proteome_residues.parquet", filters=[("uniprot_id", "in", [TARGET])]
).sort_values("position")
spans = design.confident_spans(residues.position, residues.plddt)
print(f"{TARGET}: median pLDDT {residues.plddt.median():.1f} over {len(residues)} positions")
print(f"confident spans (pLDDT >= {design.PLDDT_FLOOR:.0f}, at least 20 long): {spans}")
if spans[0][:2] != SPAN:
    raise SystemExit(f"the longest confident span moved to {spans[0]}; this chapter is written for {SPAN}")

# The whole chain is what 15d designed, and rule B now refuses it. Showing the refusal is the point.
try:
    design.screen_span(residues.plddt)
except design.RefusedError as refusal:
    print(f"\nrule B on the whole chain: REFUSED -- {refusal}")
else:
    raise SystemExit("the whole chain passed rule B; the gate is not working")

# --- 2. plan, through the same CLI a Nextflow task runs -------------------------------------------
OUT.mkdir(parents=True, exist_ok=True)
print()
design_cli.main(
    [
        "plan",
        "--sites",
        str(ROOT / "data/sites/positions.parquet"),
        "--residues",
        str(MODELS / "proteome_residues.parquet"),
        "--protein",
        TARGET,
        "--span",
        f"{SPAN[0]}-{SPAN[1]}",
        "--criterion",
        "func",
        "--budget",
        "0.5",
        "--intent",
        "benchmark",
        "--note",
        "15g: rule B enforced, chromobox domain only",
        "--generator",
        "proteinmpnn v_48_020",
        "--out",
        str(OUT),
    ]
)
record = json.loads((OUT / f"{PDB_NAME}_provenance.json").read_text())

# --- 3. generate ----------------------------------------------------------------------------------
print("\nrunning ProteinMPNN ...")
subprocess.run(
    [
        sys.executable,
        str(MPNN / "protein_mpnn_run.py"),
        "--pdb_path",
        str(PDB),
        "--path_to_model_weights",
        str(MPNN / "vanilla_model_weights"),
        "--model_name",
        "v_48_020",
        "--out_folder",
        str(OUT),
        "--fixed_positions_jsonl",
        str(OUT / f"{PDB_NAME}_fixed.jsonl"),
        "--num_seq_per_target",
        "4",
        "--sampling_temp",
        "0.2",
        "--seed",
        "37",
    ],
    check=True,
    capture_output=True,
    text=True,
)
fasta = OUT / "seqs" / f"{PDB_NAME}.fa"
native, designs = design_cli.read_fasta(fasta)
print(f"{len(designs)} designs of length {len(native)}")

# --- 4. audit -------------------------------------------------------------------------------------
fixed = next(iter(next(iter(json.loads((OUT / f"{PDB_NAME}_fixed.jsonl").read_text()).values())).values()))
checked = design_cli.audit(native, designs, fixed)
if not checked["clean"]:
    raise SystemExit(f"a design touched a protected position: {checked['per_design']}")
print(f"audit: {checked['designs']} designs, {checked['fixed']} positions fixed, no violation")

# --- 5. score, by joining 15f's table -------------------------------------------------------------
sequence = pd.read_parquet(MODELS / "proteome_sequences.parquet").set_index("uniprot_id").sequence[TARGET]
if native != sequence:
    raise SystemExit("the first FASTA record is not the wild-type sequence")
every = pd.read_parquet(MODELS / "design_substitutions.parquet")

changes = pd.concat(
    [design.substitutions(sequence, s).assign(design=n) for n, s in enumerate(designs, start=1)],
    ignore_index=True,
).merge(every, on=["position", "wt_aa", "mut_aa"], how="left")
if changes.ours_fold.isna().any():
    raise SystemExit(f"{int(changes.ours_fold.isna().sum())} changes found no score")
outside = changes[~changes.position.between(*SPAN)]
if not outside.empty:
    raise SystemExit(f"{len(outside)} changes fell outside the designed span")
changes.to_parquet(MODELS / "design_changes_15g.parquet", index=False)

print(f"\n{len(changes)} changes, all inside {SPAN[0]}-{SPAN[1]}")
print(
    f"pLDDT of the changed positions: lowest {changes.plddt.min():.1f}, median {changes.plddt.median():.1f}"
)

# --- 6. the prediction: does the aggregation disagreement shrink? ---------------------------------
for column, name in [("ours_fold", "折叠能"), ("ours_func", "功能能")]:
    print(f"\n=== {name} ===")
    rows = []
    for n, g in changes.groupby("design"):
        row = {"设计": n, "改动数": len(g)}
        for how in design.AGGREGATIONS:
            row[how] = round(design.score_design(g[column], how), 3)
        rows.append(row)
    frame = pd.DataFrame(rows)
    print(frame.to_string(index=False))
    best = {how: int(frame.loc[frame[how].idxmax(), "设计"]) for how in design.AGGREGATIONS}
    print(f"  每种方式选的最好: {best}")
    print(f"  不同答案: {len(set(best.values()))} 个 {sorted(set(best.values()))}")


# --- 7. low-complexity sequence, against the wild type as the baseline ----------------------------
def runs(seq: str, least: int = 4):
    """Single-amino-acid repeats of at least ``least`` residues: where this starts, which, how long."""
    return [(m.start() + 1, m.group(1), len(m.group())) for m in re.finditer(rf"(.)\1{{{least - 1},}}", seq)]


def longest_run(seq: str) -> int:
    """The longest repeat of any length. ``runs`` filters at 4, which reports 1 where the answer is 2."""
    return max(len(list(group)) for _, group in itertools.groupby(seq))


print("\n=== 低复杂度：单氨基酸重复片段，野生型作基线 ===")
old = design_cli.read_fasta(ROOT / "results/design/O00257/seqs" / f"{PDB_NAME}.fa")[1]
first, last = SPAN
rows = [("野生型", sequence)]
rows += [(f"15d 整条链 {i}", s) for i, s in enumerate(old, start=1)]
rows += [(f"15g 仅域内 {i}", s) for i, s in enumerate(designs, start=1)]
print(f"{'':<14}{'整条链 ≥4 的片段数':>20}{'整条链 最长':>12}{'域内 最长':>11}")
for tag, s in rows:
    print(f"{tag:<14}{len(runs(s)):>20}{longest_run(s):>12}{longest_run(s[first - 1 : last]):>11}")

print(f"\nwrote {MODELS / 'design_changes_15g.parquet'}")
