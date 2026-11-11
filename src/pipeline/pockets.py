"""Stage 2 -- where on the target to bind, and with which kind of drug. **Real, as of chapter 04.**

In: ``targets`` (the top-ranked rows of stage 1).  Out: ``pockets``, one row per (target, pocket),
with the pocket's residues and a modality call.

Two questions in one stage, because they share their inputs:

  * *where*: a pocket is a concave patch on the surface that a small molecule can sit in. Found from
    the structure.
  * *what kind*: an occupancy **inhibitor** plugs a pocket, so it only works if the protein's job
    runs through that pocket. A **degrader** removes the protein entirely, so it also works on a
    protein that acts as a scaffold -- but it needs a surface a ligand can merely touch, not a
    functional site. A knockout screen cannot tell these apart: knocking out a gene deletes the
    protein, which is what a degrader does, not what an inhibitor does.

How this module answers them, and what each choice costs:

  *pocket detection* -- **geometry draws the boundary, ``func_cost`` ranks the result** (chapter 04
  section 11). A geometric detector decides whether a place is a cavity at all; the two energies 14c
  predicts for every position decide whether occupying that cavity would do anything. The two tools
  do the job each is able to do:

    1. P2Rank (``data/tools/p2rank/``, with the ``alphafold`` profile) or fpocket
       (``data/tools/fpocket/``) returns this structure's cavities, each with a residue list, a score
       and -- fpocket -- a volume. ``cavities`` maps the PDB residue numbers to UniProt positions and
       adds a ``buriedness``, so every pocket now has the geometry nothing used to measure.
    2. ``FUNC_STAT`` over a cavity's residues orders the candidates, and ``max_pockets`` are kept.

  What this replaced, and why: the pocket used to be built from the worst ``func_quantile`` of the
  protein's own ``func_cost``, joined into connected components of an 8 A contact graph. That finds
  **the functional core**, which in a single domain is one connected blob -- median 20 residues and up
  to 231, against the 10-20 of a real small-molecule site, and no volume, buriedness or concavity was
  ever computed. ``method="function"`` still runs it, because the comparison below is the evidence.

  Measured on the only answer key there is -- the 21 approved drugs of 14d section 4.4, whose pockets
  are the drug's contact residues in a co-crystal structure, scored by 14d's own
  ``sites.pocket_rank``:

    * geometry-first beats function-first on every pocket-level number: median percentile of the
      drug's residues 0.061 against 0.557, coverage of the real pocket 0.69 against 0.46, Jaccard
      0.19 against 0.07, median size 17.5 residues against 48 (paired Wilcoxon p = 0.0002, 0.03,
      0.0006). This is the only difference 21 proteins can resolve, and it is the fix.
    * **the combination does not beat geometry alone.** ``both`` and ``geometry`` tie at 0.061
      (p = 0.24), so ``func_cost`` contributes no measurable ranking accuracy over the detector's own
      score. Said plainly because it was the point of the exercise.
    * function-first *at its strongest* -- ``func_cost`` as a continuous per-residue score, which is
      the 0.14 / 0.28 that 14d published and which this module reproduces exactly -- is **not**
      separable from geometry-first either (0.188 against 0.061 on the paired subset, p = 0.90). It is
      also not a pocket: it has no boundary, so stage 3 cannot dock against it.
    * allosteric pockets stay the blind spot, for every method (median percentile 0.52 geometric,
      0.28 for continuous ``func_cost``): the detectors rank the active site first and the allosteric
      site is not in the top two.

  On stage 1's top 500 -- a harder and more honest population than 21 proteins picked for having a
  drug -- the size of the change is: median pocket 20 residues -> 8, largest 231 -> 50, pockets over
  50 residues 133 -> 0, and stage 3's docking box (``molecules.pocket_box``, which is the pocket's
  bounding box plus 6 A) 29 A -> 22 A on its longest side with the 30 A clamp hit by 30% of axes
  before and 1% after. The overshoot is stated with it: **8 is below the 10-20 of a real pocket**, so
  the failure mode moved from too big to somewhat too small rather than disappearing.

  That population also exposed what 21 proteins could not: **P2Rank finds no cavity at all in 203 of
  the 494** targets that have a structure, where fpocket finds one in every single one. Stage 1's
  ranking is full of small proteins and P2Rank drops clusters below its own probability threshold. So
  the default runs P2Rank and falls back to fpocket per protein (``GEOMETRY_FALLBACK``), which keeps
  all 494; the side table records which detector drew each pocket.

  *modality* -- **a question about the protein, not about the pocket.** "Plug one site" versus "remove
  the whole protein" is not a property of a handful of residues, so the call is made on **every mapped
  position of the protein** and then carried by all of its pockets.

  Until chapter 04 was revised this was computed on the pocket's residues, and that was circular:
  the residues were *selected* for being extreme in ``func_cost``, so the function axis was ahead
  before the comparison started. Measured: ``fold`` minus ``func`` within-protein percentile never
  reached the -0.10 the rule needed, so ``degrader`` was unreachable by construction (156 pockets:
  59 inhibitor, 0 degrader, 97 unknown).

  What replaces it, per protein and with no selection anywhere (``protein_modality``):

    1. on each axis, the **tail depth** = the mean cost of the protein's worst ``TAIL_FRACTION`` of
       positions. One number per axis per protein, over all positions.
    2. the two axes are not comparable in kcal/mol (the folding tail runs about 2.1, the functional
       tail about 0.9, because 14c's functional energy is held at zero unless the data demand
       otherwise), so each is turned into a **z-score against the other proteins of the same site
       map**. That removes the constant offset between the axes -- a property of the model, not of a
       protein -- and keeps what differs between proteins.
    3. ``z_fold - z_func`` above ``modality_margin`` means this protein's folding tail is unusually
       deep for a protein while its functional tail is not: hitting it unfolds the protein and the
       cell degrades it -> ``degrader``. Below ``-margin`` -> ``inhibitor``. Between -> ``unknown``.

  Because the z-scores are centred on the cohort, this answers *which of these targets is the more
  degrader-like*, not *is this protein absolutely a degrader*. The absolute offset between the two
  axes belongs to the model, so it is not claimed as biology.

  **This rule is an untested hypothesis.** Testing it needs a set of targets whose right modality is
  known, and this project has none. The rule is implemented, the call is recorded with the numbers
  behind it in ``modality_evidence``, and no accuracy is claimed anywhere.

``sequence`` stops here: stage 3 designs against the structure and the pocket residues, so carrying
the sequence further would be dead weight. Anything downstream that wants it re-joins on uniprot_id.

**Coverage, and how a target gets into reach** (chapter 04, section 9). Stage 2 needs two things per
protein: a structure and a site map. Neither used to follow stage 1's ranking, so stage 1's top 100
were all out of reach and ``select_targets(top_k=3)`` into this stage returned an empty table.
``download_structure`` and ``build_site_map`` are what make the coverage follow the ranking instead:

  * structures come from the AlphaFold database, one HTTP request per UniProt accession;
  * a site map is 14c's two energies for every substitution, averaged per position and labelled by
    ``qafi_core.sites.position_classes`` -- the same rule 14d used, so the new rows mean the same
    thing as ``data/sites/``.

The third input, and until section 10 the hard ceiling: the 1280-wide per-residue ESM-2 650M vector
the energy model reads. 07e cached it for the 457 proteins that have DMS labels, and chapter 04 first
declared anything else out of reach -- so stage 2 stopped at stage-1 rank 115. ``embed_proteins``
removes that ceiling by running ESM-2 650M here, one protein at a time, with the module 07e used
(``databricks/src/lakehouse/language_model.py``) and the same pinned Hugging Face commit, so a vector
computed today means what a cached one means. Measured, not estimated, on 484 proteins and 199,277
residues: **0.85 GB in the process plus 3.33 GB in GPU buffers**, and 1,026 residues a second.

Two consequences worth stating:

  * **no truncation.** ESM-2 reads at most 1,022 residues at a time, and ``language_model`` covers a
    longer protein with overlapping windows, each residue taking its vector from the window where it
    sits furthest from the ends. So every position of every protein gets a real vector -- the
    alternative (keep the first 1,022) would have left the rest of a long protein with no features.
  * **the new proteins are out of sample.** The two energy models were trained on 349 UniProt
    proteins, and every one of those is inside 07e's 457-protein cache (checked against
    ``energy_models_15f.pt``'s own protein table, not from memory). So a site map built on proteins
    outside that cache is a prediction on proteins the model never saw.
"""

from __future__ import annotations

import functools
import os
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from .contracts import POCKETS, TARGETS

STATUS = "REAL（几何工具定口袋边界 + func_cost 排序 + 蛋白层面两能量判 modality，见 04）"

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
OUT = DATA / "pockets"

EXTRA_SITES = OUT / "sites_extra.parquet"
"""The site map stage 2 builds for itself, so its coverage can follow stage 1's ranking. Written by
``build_site_map``; ``data/sites/`` stays read-only."""

SITE_MAPS = (DATA / "sites/sites.parquet", DATA / "sites/pocket_targets.parquet", EXTRA_SITES)
"""Every site map, most authoritative first: a protein in two of them keeps the first one's rows, so
14d's published numbers are never overwritten by a re-run here."""

FUNC_QUANTILE = 0.12
"""A position is a pocket candidate when its ``func_cost`` is in the worst 12% of *its own protein*.
Per protein, because proteins differ in how tolerant they are overall and the question is which
positions stand out within one protein -- the same convention ``qafi_core.sites.classify`` uses."""

CONTACT_CUTOFF = 8.0
"""Two residues are neighbours when their closest heavy atoms are within 8 A. Heavy = not hydrogen;
AlphaFold models have no hydrogens anyway. 8 A between closest atoms is roughly "the two side chains
touch or share a water", i.e. they can line the same cavity."""

MIN_RESIDUES = 3
"""Smaller components are dropped. Not a quality threshold, a sanity one: two residues are a contact,
not a pocket."""

METHODS = ("function", "geometry", "both", "both_rank")
"""The ways a pocket can be defined here, all implemented so they can be compared on the same answer
key (chapter 04 section 11):

  ``function``   the worst ``FUNC_QUANTILE`` of ``func_cost`` clustered at ``CONTACT_CUTOFF``. What
                 stage 2 did before. Defines its own boundary and never measures geometry.
  ``geometry``   a geometric detector's cavities, ranked by the detector's own score. Knows a cavity
                 when it sees one and cannot say which cavity matters.
  ``both``       the same cavities, **ranked by their residues' ``func_cost``** (``FUNC_STAT``).
                 Geometry draws the boundary, function picks which boundary is worth occupying. This
                 is the method the task specified, and it was specified before any result was seen.
  ``both_rank``  the same cavities, ranked by the **sum of two within-protein ranks**: the detector's
                 score and the cavity's ``func_cost``. Added *after* seeing that ``both`` throws the
                 detector's own ranking away and that P2Rank's ranking is good -- so it is a second
                 look, said out loud, not a pre-specified method.
"""

POCKET_METHOD = "both"
"""The default, and the reason for it, which is **not** that ``both`` won.

On the 21 approved-drug pockets, the only difference the answer key can resolve is geometry against
function: ``geometry`` and ``both`` beat ``function`` at paired Wilcoxon p = 0.0002 and p = 0.006,
median percentile 0.061 / 0.087 against 0.557. **Every comparison among the geometric variants is a
tie** -- ``both`` against ``geometry`` p = 0.24 on P2Rank and p = 0.72 on fpocket, P2Rank against
fpocket p = 0.63. So ranking cavities by ``func_cost`` shows **no measurable gain** over the
detector's own score, and 21 proteins cannot say it is worse either.

``both`` stays the default because it is the method that was specified before any of this was run.
Switching to whichever variant scored best on 21 proteins, when the differences are not significant,
would be fitting the default to the answer key. ``geometry`` and ``function`` stay reachable so the
comparison can be re-run, because a claim that cannot be re-run is not a claim."""

GEOMETRY_TOOL = "p2rank"
"""Which detector draws the boundary by default. Measured on the same 21 pockets, not chosen by
reputation: P2Rank's median percentile is 0.061 against fpocket's 0.087 and it puts the real pocket
first for 15 of 21 proteins against 11 -- a better median, though paired Wilcoxon p = 0.63 says 21
proteins cannot separate the two."""

GEOMETRY_FALLBACK = "fpocket"
"""The detector used for a protein the first one finds nothing in. Not a precaution -- a measured
need: on stage 1's top 500, **P2Rank returned no cavity at all for 203 of 494** proteins with a
structure, against 0 for fpocket. The answer key had hinted at it with one protein in 21 (TTR, 147
residues) and badly understated it, because stage 1's ranking is full of small proteins and P2Rank
drops clusters below its own probability threshold. Set to ``None`` to turn it off and lose those
targets. Each pocket records in the side table which detector drew it."""

GEOMETRY_SCORE = {"fpocket": "druggability", "p2rank": "tool_score"}
"""Which of a detector's own numbers means "this cavity is where a drug would bind".

fpocket reports two: ``Score``, how pocket-like the cavity is, and ``Druggability Score``, how like a
drug-binding pocket. The question here is the second one, so that is the column -- reading the tool's
own output rather than taking its first column. Measured on the 21-drug answer key the difference is
large (the real pocket ranks first in 11 of 21 by druggability against 6 of 21 by ``Score``), which
is worth saying because it means an earlier read of "pure geometry loses" was an artefact of asking
fpocket the wrong one of its two questions. P2Rank reports a single score."""

FUNC_STAT = "mean"
"""How a cavity's ``func_cost`` becomes one number: the **mean** over its residues.

Not the sum, which is what the old function-first path ranked by and is exactly the bug being fixed:
a sum rewards a big pocket for being big, so the 231-residue "pocket" won. Not the worst single
residue either -- that is one prediction, and one costly residue on the rim of an irrelevant dent
would promote it. The mean asks "are the residues lining this cavity functionally important on
average", which is the question."""

TAIL_FRACTION = 0.05
"""The modality call looks at each axis's **tail**: the mean cost of the protein's worst 5% of
positions. Not the mean over all positions, because a long protein is mostly tolerant on both axes and
the mean would be a length effect; not the single worst position, because that is one prediction."""

MODALITY_MARGIN = 0.5
"""How far apart the two axes' z-scores must be before the call is made, **in standard deviations of
the cohort**. Half a standard deviation, fixed before the result was looked at and not moved after."""

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}  # fmt: skip


# --- inputs ------------------------------------------------------------------------------------


SITE_COLUMNS = ["uniprot_id", "position", "fold_cost", "func_cost", "position_is"]


def read_site_maps(uniprot_ids=None) -> pd.DataFrame:
    """The two energies of these proteins' positions, read out of the site maps by predicate pushdown.

    Only the rows of the proteins asked for are read, so a stage-2 run on three targets never holds
    the whole map; ``uniprot_ids=None`` reads every protein, which is what the modality cohort needs.
    A ``source`` column says which map a row came from, and a protein in two maps keeps the first.
    """
    import pyarrow.dataset as pads

    want = None if uniprot_ids is None else sorted({str(u) for u in uniprot_ids})
    frames = []
    for path in SITE_MAPS:
        if not path.exists():
            continue
        where = None if want is None else pads.field("uniprot_id").isin(want)
        table = pads.dataset(path).to_table(filter=where, columns=SITE_COLUMNS)
        if table.num_rows:
            frames.append(table.to_pandas().assign(source=path.stem))
    if not frames:
        cols = [*SITE_COLUMNS, "source"]
        return pd.DataFrame({c: pd.Series([], dtype="float64" if "cost" in c else "object") for c in cols})
    out = pd.concat(frames, ignore_index=True)
    out["position"] = out["position"].astype("int64")
    out[["fold_cost", "func_cost"]] = out[["fold_cost", "func_cost"]].astype("float64")
    return out.drop_duplicates(["uniprot_id", "position"]).reset_index(drop=True)


def read_structure(path: str | Path) -> tuple[dict[int, str], dict[int, np.ndarray]]:
    """A PDB file as ``{residue number: amino acid}`` and ``{residue number: heavy-atom coordinates}``.

    Plain ATOM-record parsing on fixed columns: hydrogens and alternate locations other than the first
    are skipped, HETATM (ligands, waters) is ignored, and the residue number is taken as written in
    the file -- which is **not** assumed to be a UniProt position. ``check_numbering`` is what decides
    that.
    """
    aa: dict[int, str] = {}
    coords: dict[int, list[tuple[float, float, float]]] = {}
    with open(path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            if line[16] not in (" ", "A"):  # alternate location: keep the first only
                continue
            if line[76:78].strip() == "H" or line[12:16].strip().startswith("H"):
                continue
            number = int(line[22:26])
            aa.setdefault(number, THREE_TO_ONE.get(line[17:20].strip(), "X"))
            coords.setdefault(number, []).append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return aa, {n: np.asarray(v, dtype="float64") for n, v in coords.items()}


def check_numbering(aa: dict[int, str], sequence: str) -> dict:
    """Do the PDB's residue numbers mean UniProt positions? Checked residue by residue, not assumed.

    The contract says ``pocket_residues`` are 1-based UniProt positions, so this is the step that
    earns the right to pass PDB numbers through. Every residue in the file is compared with the amino
    acid the sequence has at that position; a number outside the sequence counts as a mismatch.

    Returns ``n_residues``, ``n_mismatch``, ``frac_mismatch`` and the first few offending positions.
    AlphaFold models of a full-length UniProt entry line up exactly; a PDB from the experimental
    world generally does not, and then the caller has to drop the protein or align it.
    """
    bad = [
        number
        for number, letter in sorted(aa.items())
        if not (1 <= number <= len(sequence)) or sequence[number - 1] != letter
    ]
    return {
        "n_residues": len(aa),
        "n_mismatch": len(bad),
        "frac_mismatch": len(bad) / max(len(aa), 1),
        "first_mismatches": bad[:5],
    }


# --- geometry: is there actually a cavity here ----------------------------------------------------

TOOLS = DATA / "tools"
P2RANK_HOME = TOOLS / "p2rank/p2rank_2.5.1"
P2RANK_PROFILE = "alphafold"
"""P2Rank ships ``config/alphafold.groovy`` for AlphaFold, cryo-EM and NMR models: the same features
as the default profile minus ``bfactor``, because in an AlphaFold model the B-factor column holds
pLDDT, not a crystallographic B-factor. Every structure stage 2 has is an AlphaFold model, so this
profile -- not the default -- is the correct one, and it is the tool's own recommendation."""

FPOCKET_BIN = TOOLS / "fpocket/env/bin/fpocket"
"""fpocket 4.2.3 from conda-forge, installed into its own prefix under ``data/tools/fpocket/`` so it
shares nothing with ``.venv`` or the two conda environments the project already has."""

JAVA_RANGE = (17, 23)
"""P2Rank 2.5.1's README states "Java 17 to 23". This machine has openjdk 17 and 25 from Homebrew,
both keg-only, so neither is on ``PATH`` and ``/usr/bin/java`` is the stub that answers "Unable to
locate a Java Runtime". ``java_home`` picks the one in range rather than the newest."""

GEOMETRY_CACHE = OUT / "geometry"
"""One parquet per (tool, protein): the detector's cavities for that structure. The file is the resume
marker, written to ``.tmp`` and renamed, so a protein that has a file is a protein that is done."""

POCKET_GEOMETRY = OUT / "pocket_geometry.parquet"
"""The side table: volume, buriedness and the detector's score for every pocket stage 2 emits.
**Deliberately not in the POCKETS contract** -- the contract's six columns are the stage boundary and
geometry is diagnostics, so it is joined on (uniprot_id, pocket_id) when the notebook wants it."""

CAVITY_COLUMNS = [
    "uniprot_id", "tool", "cavity", "tool_rank", "tool_score", "tool_probability",
    "volume", "n_spheres", "druggability", "n_residues", "n_unmapped", "residues",
]  # fmt: skip


def java_home(lo: int = JAVA_RANGE[0], hi: int = JAVA_RANGE[1]) -> Path:
    """A JDK whose major version P2Rank accepts. Raises with what was found if there is none.

    Searched rather than configured: Homebrew's JDKs are keg-only (``/opt/homebrew/opt/openjdk@N``),
    ``/usr/libexec/java_home`` knows about system and Oracle installs, and ``JAVA_HOME`` wins if the
    caller set one. The version is read from ``release``/``java -version``, never from the directory
    name alone.
    """
    import re
    import subprocess

    candidates: list[Path] = []
    if os.environ.get("JAVA_HOME"):
        candidates.append(Path(os.environ["JAVA_HOME"]))
    candidates += sorted(Path("/opt/homebrew/opt").glob("openjdk@*"))
    candidates += sorted(Path("/usr/local/opt").glob("openjdk@*"))
    candidates += sorted(Path("/Library/Java/JavaVirtualMachines").glob("*/Contents/Home"))
    found = []
    for home in candidates:
        binary = home / "bin/java"
        if not binary.exists():
            continue
        try:
            spoken = subprocess.run([str(binary), "-version"], capture_output=True, text=True, timeout=60)
        except (OSError, subprocess.SubprocessError):
            continue
        match = re.search(r'version "(\d+)', spoken.stdout + spoken.stderr)
        if not match:
            continue
        major = int(match.group(1))
        found.append((major, home))
        if lo <= major <= hi:
            return home
    raise RuntimeError(
        f"没有 Java {lo}–{hi}（P2Rank 2.5.1 的要求）。找到的: "
        + ("、".join(f"{v} @ {h}" for v, h in found) or "一个都没有")
        + "。装法: brew install openjdk@17"
    )


def tool_status() -> pd.DataFrame:
    """What the two detectors are and whether they run **here**, asked of the binaries themselves."""
    import re
    import subprocess

    rows = []
    try:
        home = java_home()
        spoken = subprocess.run(
            [str(home / "bin/java"), "-version"], capture_output=True, text=True, timeout=60
        )
        version = re.search(r'version "([\d.]+)', spoken.stdout + spoken.stderr)
        rows.append({"工具": "Java (JRE)", "版本": version.group(1) if version else "?",
                     "位置": str(home), "跑得了吗": "✓"})  # fmt: skip
    except RuntimeError as exc:
        rows.append({"工具": "Java (JRE)", "版本": "—", "位置": "—", "跑得了吗": f"✗ {exc}"})
        home = None
    ok, said = "✗ 需要 Java", "—"
    if home is not None and (P2RANK_HOME / "prank").exists():
        # ``prank -version`` is the self-report; ``prank predict -h`` is not a command and exits 1
        spoken = subprocess.run(
            [str(P2RANK_HOME / "prank"), "-version"],
            capture_output=True, text=True, cwd=P2RANK_HOME, timeout=300,
            env={"JAVA_HOME": str(home), "PATH": f"{home}/bin:/usr/bin:/bin"},
        )  # fmt: skip
        version = re.search(r"P2Rank ([\d.]+)", spoken.stdout + spoken.stderr)
        said = version.group(1) if version else "?"
        ok = "✓" if version else f"✗ 退出码 {spoken.returncode}"
    rows.append({"工具": "P2Rank", "版本": said, "位置": str(P2RANK_HOME), "跑得了吗": ok})
    if FPOCKET_BIN.exists():
        spoken = subprocess.run([str(FPOCKET_BIN)], capture_output=True, text=True, timeout=300)
        banner = re.search(r"fpocket ([\d.]+)", re.sub(r"\x1b\[[\d;]*m", "", spoken.stdout + spoken.stderr))
        meta = (FPOCKET_BIN.parents[1] / "conda-meta").glob("fpocket-*.json")
        package = next((p.name.split("-")[1] for p in meta), "?")
        # the conda package says 4.2.3 and the binary own banner says 4.0 -- both reported, not reconciled
        said = banner.group(1) if banner else "?"
        rows.append({"工具": "fpocket", "版本": f"{package}（自报 {said}）",
                     "位置": str(FPOCKET_BIN.parents[1]), "跑得了吗": "✓" if banner else "✗"})  # fmt: skip
    else:
        rows.append({"工具": "fpocket", "版本": "—", "位置": "—", "跑得了吗": "✗ 没装"})
    return pd.DataFrame(rows)


def _parse_p2rank(csv: Path, uniprot_id: str) -> pd.DataFrame:
    """One ``*_predictions.csv`` as cavity rows. ``residue_ids`` is ``chain_number``, chain A only.

    P2Rank reports no volume: it scores and clusters points on the solvent-accessible surface, so what
    it gives is ``sas_points`` (how many surface points the cluster holds) and ``surf_atoms``. That is
    recorded as ``n_spheres`` and the volume column stays empty -- an absent measurement, not a zero.
    """
    table = pd.read_csv(csv, skipinitialspace=True)
    table.columns = [c.strip() for c in table.columns]
    rows = []
    for row in table.itertuples(index=False):
        numbers = sorted(
            {int(token.split("_", 1)[1]) for token in str(row.residue_ids).split() if token.startswith("A_")}
        )
        rows.append(
            {
                "uniprot_id": uniprot_id,
                "tool": "p2rank",
                "cavity": str(row.name).strip(),
                "tool_rank": int(row.rank),
                "tool_score": float(row.score),
                "tool_probability": float(row.probability),
                "volume": float("nan"),
                "n_spheres": float(row.sas_points),
                "druggability": float("nan"),
                "pdb_residues": numbers,
            }
        )
    return pd.DataFrame(rows)


def _parse_fpocket(out_dir: Path, uniprot_id: str) -> pd.DataFrame:
    """One ``*_out/`` directory as cavity rows: the descriptors from ``_info.txt``, residues from the
    per-pocket ``pocketN_atm.pdb`` (the atoms the pocket's Voronoi vertices touch).

    fpocket's own two numbers are kept as given: ``Score`` (how pocket-like) and ``Druggability
    Score`` (how likely a drug-binding pocket), plus ``Volume`` in cubic Angstrom, which is the thing
    the old function-first path never measured.
    """
    import re

    info = next(out_dir.glob("*_info.txt"), None)
    if info is None:
        return pd.DataFrame()
    rows = []
    for block in re.split(r"\n(?=Pocket \d+ :)", info.read_text().strip()):
        head = re.match(r"Pocket (\d+) :", block)
        if not head:
            continue
        number = int(head.group(1))
        fields = dict(re.findall(r"^\t([^:\n]+?)\s*:?\s*\t(-?[\d.]+)$", block, re.M))
        atoms = out_dir / "pockets" / f"pocket{number}_atm.pdb"
        if not atoms.exists():
            continue
        numbers = sorted(
            {int(line[22:26]) for line in atoms.read_text().splitlines() if line.startswith("ATOM")}
        )
        rows.append(
            {
                "uniprot_id": uniprot_id,
                "tool": "fpocket",
                "cavity": f"pocket{number}",
                "tool_rank": number,  # fpocket's _info.txt is already ordered by its own score
                "tool_score": float(fields.get("Score", "nan")),
                "tool_probability": float("nan"),
                "volume": float(fields.get("Volume", "nan")),
                "n_spheres": float(fields.get("Number of Alpha Spheres", "nan")),
                "druggability": float(fields.get("Druggability Score", "nan")),
                "pdb_residues": numbers,
            }
        )
    return pd.DataFrame(rows)


def run_p2rank(paths, *, threads: int = 4, profile: str = P2RANK_PROFILE, timeout: float = 3600.0):
    """P2Rank on several structures in **one** JVM. Returns cavity rows with PDB residue numbers.

    One JVM for the whole batch because starting it costs about a second, which is more than the
    prediction; P2Rank's own dataset file (one path per line) is how that is asked for. Visualizations
    are off -- they are PyMOL scripts plus a copy of every input, and nothing here reads them.
    """
    import subprocess
    import tempfile

    paths = [Path(p) for p in paths]
    if not paths:
        return pd.DataFrame(), ""
    home = java_home()
    with tempfile.TemporaryDirectory(prefix="p2rank-") as work:
        work = Path(work)
        listing = work / "run.ds"
        listing.write_text("\n".join(str(p.resolve()) for p in paths) + "\n")
        spoken = subprocess.run(
            [str(P2RANK_HOME / "prank"), "predict", "-c", profile, "-visualizations", "0",
             "-threads", str(threads), "-o", str(work / "out"), str(listing)],
            capture_output=True, text=True, cwd=P2RANK_HOME, timeout=timeout,
            env={"JAVA_HOME": str(home), "PATH": f"{home}/bin:/usr/bin:/bin"},
        )  # fmt: skip
        if spoken.returncode != 0:
            said = (spoken.stdout + spoken.stderr)[-2000:]
            raise RuntimeError(f"P2Rank 退出码 {spoken.returncode}:\n{said}")
        frames = []
        for path in paths:
            csv = work / "out" / f"{path.name}_predictions.csv"
            if csv.exists():
                frames.append(_parse_p2rank(csv, _accession(path)))
        tail = "\n".join(spoken.stdout.strip().splitlines()[-3:])
    return (pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()), tail


def run_fpocket(path, *, timeout: float = 1800.0) -> pd.DataFrame:
    """fpocket on one structure. Returns cavity rows with PDB residue numbers.

    The structure is copied into a temporary directory first, because fpocket writes its ``_out/``
    beside the input file and ``data/structures/`` is not a scratch directory.
    """
    import subprocess
    import tempfile

    path = Path(path)
    with tempfile.TemporaryDirectory(prefix="fpocket-") as work:
        work = Path(work)
        local = work / path.name
        local.write_bytes(path.read_bytes())
        spoken = subprocess.run(
            [str(FPOCKET_BIN), "-f", str(local)], capture_output=True, text=True, timeout=timeout
        )
        out_dir = work / f"{local.stem}_out"
        if not out_dir.exists():
            said = (spoken.stdout + spoken.stderr)[-1000:]
            raise RuntimeError(f"fpocket 没出结果（退出码 {spoken.returncode}）:\n{said}")
        return _parse_fpocket(out_dir, _accession(path))


def _accession(path: Path) -> str:
    """The UniProt accession in an AlphaFold file name, e.g. ``AF-P01116-F1-model_v6.pdb`` -> P01116."""
    import re

    match = re.search(r"AF-([A-Z0-9]+)-F\d", Path(path).name)
    return match.group(1) if match else Path(path).stem


def residue_contacts(coords: dict[int, np.ndarray], *, cutoff: float = CONTACT_CUTOFF) -> dict[int, int]:
    """For every residue of one structure: how many **other residues** have a heavy atom within
    ``cutoff`` of one of its heavy atoms. The contact number, residue by residue.

    This is the degree of each node in exactly the graph ``contact_components`` builds, so the two
    read the same structure the same way, and it is the same quantity ``contacts_8`` means in the
    residue feature table.

    Computed once per structure rather than once per cavity: a protein has tens of cavities, and one
    KD-tree plus one sparse matrix serves all of them. Counting is left to ``coo_matrix`` -> ``csr``
    rather than a Python loop, because a 1,500-residue chain produces a few million atom pairs and the
    loop made a 500-target run take minutes.
    """
    from scipy.sparse import coo_matrix
    from scipy.spatial import cKDTree

    numbers = sorted(coords)
    if not numbers:
        return {}
    owner = np.concatenate([np.full(len(coords[n]), i) for i, n in enumerate(numbers)])
    atoms = np.concatenate([coords[n] for n in numbers])
    pairs = np.asarray(cKDTree(atoms).query_pairs(cutoff, output_type="ndarray")).reshape(-1, 2)
    a, b = owner[pairs[:, 0]], owner[pairs[:, 1]]
    keep = a != b  # two atoms of the same residue are not a contact
    a, b = a[keep], b[keep]
    n = len(numbers)
    graph = coo_matrix((np.ones(len(a) * 2, dtype="int8"), (np.r_[a, b], np.r_[b, a])), shape=(n, n))
    degree = graph.tocsr().getnnz(axis=1)  # distinct neighbours, duplicates collapsed by tocsr
    return {number: int(degree[i]) for i, number in enumerate(numbers)}


def buriedness(residues, contacts: dict[int, int]) -> float:
    """How enclosed a cavity is: the mean contact number of its residues.

    Neither detector reports buriedness, and it is what separates a real cavity from a flat patch: a
    residue lining a pocket has protein on most sides, a residue on an exposed loop does not.
    """
    inside = [contacts[int(p)] for p in residues if int(p) in contacts]
    return float(np.mean(inside)) if inside else float("nan")


def _empty_cavities() -> pd.DataFrame:
    """An empty cavity table with the right columns, so a run that finds nothing still joins."""
    text = ("uniprot_id", "tool", "cavity", "residues")
    names = [*CAVITY_COLUMNS, "buriedness"]
    return pd.DataFrame({c: pd.Series([], dtype="object" if c in text else "float64") for c in names})


def cavities(
    uniprot_id: str,
    structure_path: str | Path,
    sequence: str,
    *,
    tool: str = GEOMETRY_TOOL,
    cache: Path | None = GEOMETRY_CACHE,
    batch: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """One protein's geometric cavities, residues mapped to **UniProt positions**.

    The detector answers in PDB residue numbers, and the contract wants UniProt positions, so every
    number is checked against the sequence before it is kept: a number outside the sequence, or one
    whose amino acid does not match, is dropped and counted in ``n_unmapped``. For an AlphaFold
    full-length model the two numberings are the same and nothing is dropped -- which is a fact to
    verify per protein, not to assume, and ``check_numbering`` is the same gate the function-first
    path uses.

    Cached per (tool, protein) under ``cache``. ``batch`` lets a caller that already ran the detector
    over many structures at once (``run_p2rank``) hand the rows in instead of re-running.
    """
    if tool not in ("fpocket", "p2rank"):
        raise ValueError(f"未知的几何工具 {tool!r}（只有 fpocket / p2rank）")
    cached = None if cache is None else Path(cache) / tool / f"{uniprot_id}.parquet"
    if cached is not None and cached.exists():
        return pd.read_parquet(cached)

    if batch is not None:
        # an empty batch has no columns to select on: P2Rank finding nothing anywhere is a real answer
        raw = batch[batch["uniprot_id"] == uniprot_id].copy() if len(batch) else batch
    elif tool == "fpocket":
        raw = run_fpocket(structure_path)
    else:
        raw, _ = run_p2rank([structure_path])

    aa, coords = read_structure(structure_path)
    contacts = residue_contacts(coords) if len(raw) else {}
    rows = []
    for row in raw.to_dict("records") if len(raw) else []:
        numbers = [int(n) for n in row.pop("pdb_residues")]
        kept = [n for n in numbers if 1 <= n <= len(sequence) and aa.get(n) == sequence[n - 1]]
        row["residues"] = kept
        row["n_residues"] = len(kept)
        row["n_unmapped"] = len(numbers) - len(kept)
        row["buriedness"] = buriedness(kept, contacts)
        rows.append(row)
    out = pd.DataFrame(rows, columns=[*CAVITY_COLUMNS, "buriedness"]) if rows else _empty_cavities()
    if cached is not None:
        cached.parent.mkdir(parents=True, exist_ok=True)
        tmp = cached.with_suffix(".parquet.tmp")
        out.to_parquet(tmp, index=False)
        os.replace(tmp, cached)
    return out


def cavity_table(
    targets_df: pd.DataFrame,
    *,
    tool: str = GEOMETRY_TOOL,
    cache: Path | None = GEOMETRY_CACHE,
    verbose: bool = False,
) -> pd.DataFrame:
    """``cavities`` over a table of targets, in as few tool invocations as the tool allows.

    P2Rank pays about a second of JVM start-up per call, so the proteins that are not cached go in one
    batch; fpocket is a C program that starts instantly and takes one file at a time anyway. Either
    way a protein whose cache file exists costs a parquet read.
    """
    have = TARGETS.validate(targets_df) if set(TARGETS.names) <= set(targets_df.columns) else targets_df
    usable = []
    for row in have.itertuples(index=False):
        text = "" if row.structure_path is None else str(row.structure_path)
        if text not in ("", "None", "nan", "<NA>") and Path(text).exists():
            usable.append((row.uniprot_id, text, row.sequence))

    batch = None
    if tool == "p2rank":
        missing = [
            path
            for u, path, _ in usable
            if cache is None or not (Path(cache) / tool / f"{u}.parquet").exists()
        ]
        if missing:
            if verbose:
                print(f"   P2Rank: {len(missing)} 个结构一个 JVM 跑完", flush=True)
            batch, tail = run_p2rank(missing)
            if verbose and tail:
                print(f"   {tail}", flush=True)

    frames = [
        cavities(u, path, sequence, tool=tool, cache=cache, batch=batch) for u, path, sequence in usable
    ]
    frames = [f for f in frames if len(f)]
    return pd.concat(frames, ignore_index=True) if frames else _empty_cavities()


# --- the pocket itself ---------------------------------------------------------------------------


def contact_components(
    positions: list[int], coords: dict[int, np.ndarray], *, cutoff: float = CONTACT_CUTOFF
) -> list[list[int]]:
    """Group ``positions`` into clusters that touch in space: one connected component = one pocket.

    **Connected component**: start from any residue, keep adding every residue within ``cutoff`` of
    one already in the group, stop when nothing more can be added. Two residues are linked when their
    closest heavy atoms are within ``cutoff``, so the clustering is on side chains, not on
    centroids -- a long side chain reaching into a cavity is a pocket residue, its backbone is not.

    Returns the components largest first; residues with no contacts come back as groups of one and are
    filtered by the caller.
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree

    positions = [p for p in positions if p in coords]
    if not positions:
        return []
    owner = np.concatenate([np.full(len(coords[p]), i) for i, p in enumerate(positions)])
    atoms = np.concatenate([coords[p] for p in positions])
    pairs = np.asarray(cKDTree(atoms).query_pairs(cutoff, output_type="ndarray")).reshape(-1, 2)
    a, b = owner[pairs[:, 0]], owner[pairs[:, 1]]
    keep = a != b  # two atoms of the same residue are not an edge
    a, b = a[keep], b[keep]
    n = len(positions)
    graph = coo_matrix((np.ones(len(a) * 2), (np.r_[a, b], np.r_[b, a])), shape=(n, n))
    _, label = connected_components(graph, directed=False)
    groups = [sorted(np.asarray(positions)[label == k].tolist()) for k in range(label.max() + 1)]
    return sorted(groups, key=len, reverse=True)


def tail_depth(cost: pd.Series | np.ndarray, *, tail: float = TAIL_FRACTION) -> float:
    """Mean cost of the worst ``tail`` share of the positions given, in kcal/mol, positive = costlier.

    The site maps store the two energies as stabilities (more negative = costlier), so the sign is
    flipped here once and everything downstream reads "bigger = worse".
    """
    worst = np.sort(-np.asarray(cost, dtype="float64"))[::-1]
    return float(worst[: max(1, int(round(tail * len(worst))))].mean())


def protein_tails(sites: pd.DataFrame, *, tail: float = TAIL_FRACTION) -> pd.DataFrame:
    """One row per (source, protein): how deep each axis's tail is. No position is selected or dropped."""
    rows = [
        {
            "source": source,
            "uniprot_id": uniprot_id,
            "n_positions": len(group),
            "tail_fold": tail_depth(group["fold_cost"], tail=tail),
            "tail_func": tail_depth(group["func_cost"], tail=tail),
        }
        for (source, uniprot_id), group in sites.groupby(["source", "uniprot_id"], sort=False)
    ]
    return pd.DataFrame(rows)


@functools.lru_cache(maxsize=1)
def modality_reference(*, tail: float = TAIL_FRACTION) -> pd.DataFrame:
    """The cohort each protein's two tail depths are measured against: mean and sd per site map.

    Per site map rather than over all of them together, because the maps were produced by two runs of
    14c's model (``data/sites/`` by 14d, ``sites_extra`` by the cached 15f weights). On the proteins
    they share, the two agree at Pearson 0.91 on folding and 0.87 on function but the functional axis
    is offset by about 0.1 kcal/mol -- small, and still a model difference that has no business
    turning into a modality call. Cached: the reference is a property of the maps, not of a run.
    """
    sites = read_site_maps(None)
    tails = protein_tails(sites, tail=tail)
    ref = tails.groupby("source").agg(
        n_proteins=("uniprot_id", "size"),
        fold_mean=("tail_fold", "mean"),
        fold_sd=("tail_fold", "std"),
        func_mean=("tail_func", "mean"),
        func_sd=("tail_func", "std"),
    )
    return ref


def protein_modality(
    mine: pd.DataFrame,
    reference: pd.DataFrame | None = None,
    *,
    margin: float = MODALITY_MARGIN,
    tail: float = TAIL_FRACTION,
) -> dict:
    """Inhibitor or degrader for ONE protein, from both energies over **all** of its mapped positions.

    **Untested hypothesis, implemented as stated.** ``mine`` is every position of one protein that the
    site map covers -- nothing is selected, which is the whole point: the previous version of this
    function was handed the pocket's residues, and those had been picked for being extreme in
    ``func_cost``, so the function axis won before the comparison began.

    Each axis's tail depth is compared with the same axis in the other proteins of the same site map
    (a z-score), because the two axes' kcal/mol are not comparable with each other but each is
    comparable with itself across proteins.

      ``z_fold - z_func >  margin``  ->  folding tail unusually deep  ->  ``degrader``
      ``z_fold - z_func < -margin``  ->  functional tail unusually deep -> ``inhibitor``
      within ``margin``              ->  ``unknown``

    Returns the call, the sentence for ``modality_evidence``, and the numbers behind both.
    """
    reference = modality_reference(tail=tail) if reference is None else reference
    # ``read_site_maps`` returns the maps in SITE_MAPS order, so the first row's source is the most
    # authoritative map this protein appears in -- the same precedence its rows were deduplicated by.
    source = str(mine["source"].iloc[0])
    ref = reference.loc[source]
    fold, func = tail_depth(mine["fold_cost"], tail=tail), tail_depth(mine["func_cost"], tail=tail)
    z_fold = (fold - float(ref.fold_mean)) / float(ref.fold_sd)
    z_func = (func - float(ref.func_mean)) / float(ref.func_sd)
    delta = z_fold - z_func
    if delta > margin:
        call, why = "degrader", "折叠轴在同批蛋白里异常深 → 蛋白折不起来被降解 ≈ 整个蛋白弄掉"
    elif delta < -margin:
        call, why = "inhibitor", "功能轴在同批蛋白里异常深 → 蛋白还折得起来但不干活 ≈ 堵住一个口袋"
    else:
        call, why = "unknown", f"两轴 z 差 {abs(delta):.2f} < 阈值 {margin} → 分不出来"
    evidence = (
        f"蛋白层面（全部 {len(mine)} 个位置，没有筛选）：最差 {tail:.0%} 的平均代价 "
        f"fold {fold:.2f} / func {func:.2f} kcal/mol；对照 {source} 的 {int(ref.n_proteins)} 个蛋白，"
        f"z_fold {z_fold:+.2f} vs z_func {z_func:+.2f}（差 {delta:+.2f}，阈值 {margin}）；{why}；"
        f"**未验证的假设**"
    )
    return {
        "modality": call,
        "modality_evidence": evidence,
        "tail_fold": fold,
        "tail_func": func,
        "z_fold": z_fold,
        "z_func": z_func,
        "modality_delta": delta,
        "modality_source": source,
    }


def pocket_modality_old(pocket: pd.DataFrame, *, margin: float = 0.10) -> str:
    """The call chapter 04 made before the fix, kept only so the notebook can show the two side by side.

    Mean within-protein percentile of the pocket's residues on each axis (0 = this protein's costliest
    position), ``fold_pct - func_pct`` above ``margin`` -> inhibitor, below ``-margin`` -> degrader.
    Circular, because the residues were chosen for being extreme in ``func_cost``. Not used by the
    pipeline.
    """
    delta = float(pocket["fold_pct"].mean()) - float(pocket["func_pct"].mean())
    return "inhibitor" if delta > margin else "degrader" if delta < -margin else "unknown"


def protein_pockets(
    uniprot_id: str,
    sequence: str,
    structure_path: str | None,
    sites: pd.DataFrame,
    *,
    max_pockets: int = 2,
    method: str = POCKET_METHOD,
    tool: str = GEOMETRY_TOOL,
    geometry_score: str | None = None,
    func_quantile: float = FUNC_QUANTILE,
    contact_cutoff: float = CONTACT_CUTOFF,
    min_residues: int = MIN_RESIDUES,
    modality_margin: float = MODALITY_MARGIN,
    reference: pd.DataFrame | None = None,
    cavity_rows: pd.DataFrame | None = None,
    geometry_cache: Path | None = GEOMETRY_CACHE,
) -> tuple[list[dict], dict]:
    """One protein: its pockets and a report of what happened. The report is the point of the signature.

    Every way a protein can fail here -- no structure file, no site map, PDB numbering that does not
    mean UniProt positions, no cavity left after the filters -- is a row in the report, not a silent
    drop. The returned pockets carry more columns than the contract needs; ``find_pockets`` keeps the
    contract's.

    ``method`` picks which of ``METHODS`` defines the pocket. They all run the same modality call and
    the same numbering gate, and differ only in where the boundary comes from and what orders the
    candidates -- which is what makes the comparison in 04 section 11 a controlled one.
    """
    if method not in METHODS:
        raise ValueError(f"method 只能是 {METHODS}，给的是 {method!r}")
    report = {
        "uniprot_id": uniprot_id,
        "status": "ok",
        "method": method,
        "tool": "—",
        "n_positions_mapped": 0,
        "n_residues_pdb": 0,
        "n_mismatch": 0,
        "n_selected": 0,
        "n_components": 0,
        "n_pockets": 0,
    }
    # "no structure" arrives in several shapes, so it is normalised to text before anything touches it:
    # the contract declares structure_path as a nullable str and coerces with astype("str"), which under
    # pandas 3 keeps a missing value as NaN (a float, and a truthy one) and under pandas 2 turns it into
    # the string "None". Both have been seen; Path() accepts neither.
    text = "" if structure_path is None else str(structure_path)
    path = None if text in ("", "None", "nan", "<NA>") else Path(text)
    if path is None or not path.exists():
        report["status"] = "没有结构文件"
        return [], report

    mine = sites[sites["uniprot_id"] == uniprot_id]
    report["n_positions_mapped"] = len(mine)
    if len(mine) < 2:
        report["status"] = "位点图谱里没有这个蛋白"
        return [], report

    aa, coords = read_structure(path)
    numbering = check_numbering(aa, sequence)
    report["n_residues_pdb"] = numbering["n_residues"]
    report["n_mismatch"] = numbering["n_mismatch"]
    if numbering["n_mismatch"]:
        report["status"] = (
            f"PDB 残基号对不上 UniProt 位置（{numbering['n_mismatch']}/{numbering['n_residues']}，"
            f"例如 {numbering['first_mismatches']}）"
        )
        return [], report

    # the modality call: this protein against the other proteins of its site map, every position of it,
    # before anything is selected. One call per protein, carried by all of its pockets.
    modality = protein_modality(mine, reference, margin=modality_margin)
    report["modality"] = modality["modality"]
    report["modality_delta"] = modality["modality_delta"]

    # percentiles over every mapped position of this protein, computed before any selection. Only a
    # diagnostic now: they are what the circular pocket-level rule used (``pocket_modality_old``).
    mine = mine.copy()
    mine["fold_pct"] = mine["fold_cost"].rank(pct=True)
    mine["func_pct"] = mine["func_cost"].rank(pct=True)
    mine = mine[mine["position"].isin(set(coords))].set_index("position", drop=False)

    cut = mine["func_cost"].quantile(func_quantile)
    column = "—"  # which of the detector's numbers ordered the cavities; the old path uses none
    if method == "function":
        # the old path: function picks the residues AND draws the boundary. Nothing measures geometry.
        selected = mine[mine["func_cost"] <= cut]
        report["n_selected"] = len(selected)
        if not len(selected):
            report["status"] = "没有位置入选"
            return [], report
        groups = contact_components(list(selected["position"]), coords, cutoff=contact_cutoff)
        report["n_components"] = len(groups)
        groups = [g for g in groups if len(g) >= min_residues]
        # most negative total func_cost first -- which is also why the biggest component wins
        ranked = [(g, {}) for g in sorted(groups, key=lambda g: float(selected.loc[g, "func_cost"].sum()))]
    else:
        # geometry draws the boundary. The detector's cavities are candidates; what orders them is the
        # only difference between ``geometry`` and ``both``.
        found = (
            cavities(uniprot_id, path, sequence, tool=tool, cache=geometry_cache)
            if cavity_rows is None
            else cavity_rows[cavity_rows["uniprot_id"] == uniprot_id]
        )
        report["n_components"] = len(found)
        keep, scored = [], []
        for row in found.to_dict("records"):
            inside = [int(p) for p in row["residues"] if int(p) in mine.index]
            if len(inside) < min_residues:
                continue
            keep.append(inside)
            scored.append(row)
        report["n_selected"] = sum(len(g) for g in keep)
        # which detector actually drew these cavities -- not necessarily ``tool``, because a protein
        # the first detector found nothing in is covered by ``GEOMETRY_FALLBACK``, and the two do not
        # answer "is this a drug pocket" with the same column
        drew = str(scored[0]["tool"]) if scored else tool
        report["tool"] = drew
        column = geometry_score or GEOMETRY_SCORE.get(drew, "tool_score")
        geometric = np.array([-float(r[column]) for r in scored])  # smaller = better
        functional = np.array([float(mine.loc[g, "func_cost"].mean()) for g in keep])  # FUNC_STAT
        if method == "geometry":
            order = np.argsort(geometric, kind="stable")
        elif method == "both":
            order = np.argsort(functional, kind="stable")
        else:  # both_rank: the sum of the two within-protein ranks, so neither signal is thrown away
            order = np.argsort(
                pd.Series(geometric).rank().to_numpy() + pd.Series(functional).rank().to_numpy(),
                kind="stable",
            )
        ranked = [(keep[i], scored[i]) for i in order]

    out = []
    # the function-first path has no cavity rows, so its buriedness is computed here -- once for the
    # structure, not once per pocket, so the two paths report the same number at the same cost
    contacts = residue_contacts(coords) if method == "function" and ranked else {}
    for i, (group, geometry) in enumerate(ranked[:max_pockets]):
        patch = mine.loc[group]
        out.append(
            {
                "uniprot_id": uniprot_id,
                "structure_path": str(structure_path),
                "pocket_id": f"P{i + 1}",
                "pocket_residues": [int(p) for p in group],
                **modality,
                "n_residues": len(group),
                "fold_pct": float(patch["fold_pct"].mean()),
                "func_pct": float(patch["func_pct"].mean()),
                "modality_old": pocket_modality_old(patch),
                "mean_fold_cost": float(patch["fold_cost"].mean()),
                "mean_func_cost": float(patch["func_cost"].mean()),
                "sum_func_cost": float(patch["func_cost"].sum()),
                "frac_worst_func": float((patch["func_cost"] <= cut).mean()),
                "method": method,
                "tool": geometry.get("tool", "—"),
                "cavity": geometry.get("cavity", "—"),
                "tool_rank": float(geometry.get("tool_rank", float("nan"))),
                "tool_score": float(geometry.get("tool_score", float("nan"))),
                "geometry_score": column,
                "druggability": float(geometry.get("druggability", float("nan"))),
                "volume": float(geometry.get("volume", float("nan"))),
                "buriedness": float(
                    geometry["buriedness"] if "buriedness" in geometry else buriedness(group, contacts)
                ),
                "n_unmapped": float(geometry.get("n_unmapped", float("nan"))),
            }
        )
    report["n_pockets"] = len(out)
    if not out:
        report["status"] = (
            f"有 {report['n_components']} 个簇，但都小于 {min_residues} 个残基"
            if method == "function"
            else f"{tool} 给出 {report['n_components']} 个腔，映射到位点图谱后都不足 {min_residues} 个残基"
        )
    return out, report


def scan_targets(
    targets_df: pd.DataFrame,
    *,
    method: str = POCKET_METHOD,
    tool: str = GEOMETRY_TOOL,
    fallback_tool: str | None = GEOMETRY_FALLBACK,
    geometry_cache: Path | None = GEOMETRY_CACHE,
    verbose: bool = False,
    **kwargs,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """``find_pockets`` without the contract: every pocket with its diagnostics, plus the per-target report.

    Chapter 04 plots from this; the pipeline calls ``find_pockets``, which is this with the contract's
    columns kept. Splitting them keeps the diagnostics out of the stage boundary, where the contract
    would reject them, without having to recompute anything to see them.

    The detector is run **once for the whole table** when the method needs geometry, because P2Rank
    pays its JVM start-up per call; the rows are then handed to each protein.
    """
    targets = TARGETS.validate(targets_df)
    sites = read_site_maps(targets["uniprot_id"])
    reference = modality_reference()  # once per run, and cached across runs: it is a property of the maps
    cavity_rows = None
    if method != "function":
        cavity_rows = cavity_table(targets, tool=tool, cache=geometry_cache, verbose=verbose)
        if fallback_tool and fallback_tool != tool:
            blank = targets[~targets["uniprot_id"].isin(set(cavity_rows["uniprot_id"]))]
            if len(blank):
                if verbose:
                    print(f"   {tool} 在 {len(blank)} 个蛋白上没找到腔，改用 {fallback_tool}", flush=True)
                rescued = cavity_table(blank, tool=fallback_tool, cache=geometry_cache, verbose=verbose)
                cavity_rows = pd.concat([cavity_rows, rescued], ignore_index=True)
    pockets, reports = [], []
    for row in targets.itertuples(index=False):
        found, report = protein_pockets(
            row.uniprot_id, row.sequence, row.structure_path, sites, reference=reference,
            method=method, tool=tool, cavity_rows=cavity_rows, geometry_cache=geometry_cache, **kwargs,
        )  # fmt: skip
        pockets.extend(found)
        reports.append(report)
    detail = pd.DataFrame(pockets) if pockets else pd.DataFrame(columns=[*POCKETS.names, "n_residues"])
    return detail, pd.DataFrame(reports)


GEOMETRY_COLUMNS = [
    "uniprot_id", "pocket_id", "method", "tool", "cavity", "tool_rank", "tool_score",
    "druggability", "volume", "buriedness", "n_residues", "n_unmapped",
    "mean_func_cost", "mean_fold_cost", "frac_worst_func",
]  # fmt: skip


def write_geometry(detail: pd.DataFrame, out: Path | None = POCKET_GEOMETRY) -> pd.DataFrame:
    """The side table for the pockets in ``detail``: volume, buriedness, the detector's score.

    A separate file on purpose. ``POCKETS`` is the stage boundary and has six columns; pushing geometry
    into it would make stage 3 depend on which detector stage 2 happened to use, which is exactly what
    a contract is for. Joined on (uniprot_id, pocket_id) by anything that wants it.
    """
    have = [c for c in GEOMETRY_COLUMNS if c in detail.columns]
    side = detail[have].copy() if len(detail) else pd.DataFrame(columns=GEOMETRY_COLUMNS)
    if out is not None and len(side):
        out = Path(out)
        out.parent.mkdir(parents=True, exist_ok=True)
        side.to_parquet(out, index=False)
    return side


def find_pockets(
    targets_df: pd.DataFrame,
    *,
    max_pockets: int = 2,
    seed: int = 0,
    geometry_out: Path | None = POCKET_GEOMETRY,
    **kwargs,
) -> pd.DataFrame:
    """Find each target's pockets and call a modality. Real, within the limits in the module docstring.

    A target is dropped, with a warning naming the reason, when it has no structure file, when the two
    site maps do not cover it, when the structure's residue numbers do not mean UniProt positions, or
    when the detector leaves no cavity of at least ``min_residues`` mapped positions. Dropping is the
    honest answer: a pocket cannot be invented from a sequence, and a pocket row with no structure
    hands stage 3 something it cannot dock against.

    The geometry of what came out is written to ``geometry_out`` as a side table, never into the
    ``POCKETS`` contract.

    ``seed`` is accepted and unused -- nothing here is random. It stays in the signature because
    ``run_pipeline`` passes it to all three stages.
    """
    detail, report = scan_targets(targets_df, max_pockets=max_pockets, **kwargs)
    write_geometry(detail, geometry_out)
    lost = report[report["status"] != "ok"]
    if len(lost):
        # grouped by reason with a few examples, not one clause per target: a gate of 500 targets used
        # to produce a 500-clause warning, which hid the reason it was meant to show.
        why = "；".join(
            f"{status}: {len(group)} 个（如 {', '.join(group['uniprot_id'].head(3))}）"
            for status, group in lost.groupby("status")
        )
        warnings.warn(f"② 丢掉 {len(lost)}/{len(report)} 个靶点 —— {why}", stacklevel=2)
    if not len(detail):
        return POCKETS.empty()
    return POCKETS.validate(detail[list(POCKETS.names)])


# --- the answer key: 21 approved drugs with a co-crystal pocket ----------------------------------

SITE_MAP_NOTEBOOK = ROOT / "notebooks/F_science/14d_site_map.ipynb"
"""14d section 4.4 fixed a list of 28 (target, approved drug) pairs **before looking at any result**,
and 21 of them have a co-crystal structure in BioLiP, whose drug-contact residues are the pocket. That
is the only answer key stage 2 has for "is this where a drug actually binds", so it is what the three
methods are compared on. The list is read out of the notebook rather than retyped, so the benchmark
provably uses 14d's list and not a remembered one."""

BIOLIP_FILE = DATA / "sites/biolip/BioLiP.txt.gz"
DRUG_POCKETS = OUT / "drug_pockets.parquet"
METHOD_BENCHMARK = OUT / "method_benchmark.parquet"


def drug_list() -> dict[str, tuple[str, str, str]]:
    """14d section 4.4's pre-registered ``{gene: (uniprot_id, drug, pocket kind)}``, read from 14d."""
    import ast
    import json

    cells = json.loads(SITE_MAP_NOTEBOOK.read_text())["cells"]
    source = next(
        s for s in ("".join(c["source"]) for c in cells if c["cell_type"] == "code") if "DRUGS = {" in s
    )
    block = source[source.index("DRUGS = {") :]
    return ast.literal_eval(block[: block.index("\n}") + 2].split("=", 1)[1])


def drug_pockets(sequences: dict[str, str], *, out: Path | None = DRUG_POCKETS, rebuild: bool = False):
    """The answer key: one row per drug with a co-crystal, its pocket as **UniProt positions**.

    Rebuilt with the same three ``qafi_core.sites`` calls 14d used -- ``biolip_sites`` to turn BioLiP's
    chain numbering into protein positions, ``ligand_names`` to find the drug's PDB chemical code by
    name (never by guessing a code), ``drug_pocket`` to take the best-resolved structure's contact
    residues. Metal ligands are dropped before matching, as there. Cached, because it costs one RCSB
    query; the drugs with no co-crystal are returned as a list rather than quietly replaced.
    """
    from qafi_core import sites as core_sites

    drugs = drug_list()
    if out is not None and Path(out).exists() and not rebuild:
        answers = pd.read_parquet(out)
        missing = sorted(set(drugs) - set(answers["gene"]))
        return answers, missing

    contacts = core_sites.biolip_sites(
        core_sites.read_biolip(BIOLIP_FILE, [u for u, _, _ in drugs.values()]), sequences
    )
    contacts = contacts[~contacts.metal]
    names = core_sites.ligand_names(contacts.ligand.unique())
    rows, missing = [], []
    for gene, (uniprot_id, drug, kind) in drugs.items():
        here = names[names.ligand.isin(contacts.loc[contacts.uniprot_id == uniprot_id, "ligand"])]
        hit = here[here.drugbank.eq(drug) | here.name.str.contains(drug) | here.synonyms.str.contains(drug)]
        if hit.empty:
            missing.append(gene)
            continue
        pdb, pocket = core_sites.drug_pocket(contacts, uniprot_id, set(hit.ligand))
        rows.append(
            {
                "gene": gene, "uniprot_id": uniprot_id, "drug": drug, "kind": kind, "pdb": pdb,
                "ligands": ",".join(sorted(hit.ligand)), "pocket_residues": pocket, "n_pocket": len(pocket),
            }
        )  # fmt: skip
    answers = pd.DataFrame(rows)
    if out is not None and len(answers):
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        answers.to_parquet(out, index=False)
    return answers, missing


def residue_ranking(pockets_found: list[dict], positions: pd.DataFrame, *, column: str | None = None):
    """A score for **every** mapped position of one protein, from what a method returned.

    This is what makes the three methods comparable on 14d's own metric. ``pocket_rank`` asks where a
    known pocket's residues sit in a ranking of the protein's positions, so each method has to produce
    one number per position:

      * with ``column``, the column itself -- used for the function-only method, whose score *is*
        ``func_cost``, so its number here is the one 14d published and nothing is re-derived;
      * otherwise, each position gets the rank of the best pocket it belongs to (1 = this method's
        first pocket), and a position in no pocket gets one worse than the last pocket. Ties inside a
        pocket are intentional: a method that returns a 231-residue pocket really does say nothing
        about which of those 231 residues matters, and the median percentile should show that.
    """
    protein = positions.copy()
    if column is not None:
        return protein.assign(score=protein[column])
    score = np.full(len(protein), float(len(pockets_found) + 1))
    for i, pocket in enumerate(pockets_found):
        inside = protein["position"].isin({int(p) for p in pocket["pocket_residues"]}).to_numpy()
        score = np.where(inside, np.minimum(score, float(i + 1)), score)
    return protein.assign(score=score)


def overlap(found: list[dict], truth) -> dict:
    """How well a method's pockets cover a known pocket, pocket by pocket.

    Two numbers, because they answer two questions. ``cover`` is the share of the drug's residues the
    method's best pocket contains -- did it find the site. ``jaccard`` divides by the union as well --
    did it find the site *and stop there*, which is the half the old 231-residue pockets failed.
    ``hit_rank`` is the position of the first pocket covering at least a quarter of the drug's
    residues, so a method is not credited for putting the right site second.
    """
    truth = {int(p) for p in truth}
    best_cover, best_jaccard, hit_rank = 0.0, 0.0, float("nan")
    for i, pocket in enumerate(found, 1):
        mine = {int(p) for p in pocket["pocket_residues"]}
        cover = len(mine & truth) / max(len(truth), 1)
        jaccard = len(mine & truth) / max(len(mine | truth), 1)
        if cover > best_cover:
            best_cover = cover
        if jaccard > best_jaccard:
            best_jaccard = jaccard
        if cover >= 0.25 and np.isnan(hit_rank):  # the first pocket that covers a quarter
            hit_rank = float(i)
    return {"cover": best_cover, "jaccard": best_jaccard, "hit_rank": hit_rank}


def benchmark_methods(
    answers: pd.DataFrame,
    sequences: dict[str, str],
    structures: dict[str, str],
    *,
    methods=METHODS,
    tool: str = GEOMETRY_TOOL,
    max_pockets: int = 2,
    out: Path | None = METHOD_BENCHMARK,
    **kwargs,
) -> pd.DataFrame:
    """Run every method on every answer-key protein and score it 14d's way. One row per (drug, method).

    ``median percentile`` is ``qafi_core.sites.pocket_rank``'s, unchanged: 0 means the drug's residues
    are the protein's most sensitive positions by the method's own ranking, 1 the least, and it is read
    off the same site map 14d used. The pocket-level numbers come from ``overlap``.
    """
    from qafi_core import sites as core_sites

    sites = read_site_maps(answers["uniprot_id"])
    reference = modality_reference()
    rows = []
    for row in answers.itertuples(index=False):
        mapped = sites[sites.uniprot_id == row.uniprot_id]
        truth = [int(p) for p in row.pocket_residues if p in set(mapped.position)]
        for method in methods:
            started = time.time()
            found, report = protein_pockets(
                row.uniprot_id, sequences[row.uniprot_id], structures.get(row.uniprot_id), sites,
                method=method, tool=tool, max_pockets=max_pockets, reference=reference, **kwargs,
            )  # fmt: skip
            spent = time.time() - started
            size = float(np.mean([p["n_residues"] for p in found])) if found else float("nan")
            # every method is scored the same coarse way -- the rank of the pocket a residue is in --
            # so the three are comparable. ``function`` additionally gets the ranking 14d published:
            # ``func_cost`` straight, with no pockets at all, which is the strongest a function-only
            # score can be and reproduces 14d's 0.14 / 0.28 as the baseline to beat.
            scorings = [("pockets", None)] + ([("连续分数", "func_cost")] if method == "function" else [])
            for label, column in scorings:
                ranking = residue_ranking(found, mapped, column=column)
                where = (
                    core_sites.pocket_rank(ranking, row.uniprot_id, truth, column="score")
                    if truth and (len(found) or column)
                    else {"median percentile": float("nan"), "p": float("nan")}
                )
                rows.append(
                    {
                        "gene": row.gene, "uniprot_id": row.uniprot_id, "drug": row.drug, "kind": row.kind,
                        "method": method, "scored_as": label, "status": report["status"],
                        "n_candidates": report["n_components"], "n_pockets": len(found),
                        "pocket_size": size,
                        "truth_size": len(truth),
                        "median_pct": where["median percentile"], "p": where["p"],
                        **overlap(found, truth),
                        "seconds": spent,
                    }
                )  # fmt: skip
    table = pd.DataFrame(rows)
    if out is not None and len(table):
        Path(out).parent.mkdir(parents=True, exist_ok=True)
        table.to_parquet(out, index=False)
    return table


# --- making a target reachable: a structure and a site map, for proteins stage 1 ranks high --------

STRUCTURES = DATA / "structures"
"""Where ``download_structure`` puts what it fetches. A separate directory from ``structures_test/``,
which is the 100 files an earlier chapter happened to have."""

AFDB_FILE = "https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v{version}.pdb"
"""AlphaFold DB serves one PDB per UniProt accession at a fixed path. Confirmed against the database's
own API (``/api/prediction/{acc}`` returns this as ``pdbUrl``), which is also how ``version`` was read
rather than remembered. **A User-Agent header is required**: without one the file answers 403."""

AFDB_VERSION = 6
AFDB_AGENT = "Mozilla/5.0 (qafi-ml-platform; stage 2 structure fetch)"

REVISION = "08e4846e537177426273712802403f7ba8261b6c"
"""The pinned Hugging Face commit of ESM-2 650M. Both vector caches below are named after it, and
``embed_proteins`` refuses to write into a directory whose name is not the revision
``lakehouse.language_model`` is actually loading -- otherwise two caches built from two checkpoints
would sit side by side under one name and the energy model could not tell them apart."""

EMBEDDINGS = DATA / f"esm2-650m/{REVISION}-labelled/embeddings"
"""Per-residue ESM-2 650M vectors (1280 wide), cached by notebook 07e for the 457 proteins that have
DMS labels, as ten part files of float32. Was the hard limit on stage 2's coverage; still the first
place ``embedding_index`` looks, so 07e's numbers are never shadowed by a later run."""

EMBEDDINGS_EXTRA = DATA / f"esm2-650m/{REVISION}-stage2/embeddings"
"""The same vectors for proteins 07e never read, written by ``embed_proteins``: **one parquet file per
protein**, named after it, float16.

One file per protein is the resume marker. The file is written to ``.tmp`` and renamed, so a protein
that has a file is a protein that is finished -- an interrupted run leaves no half-written shard to be
mistaken for a done one, which is what went wrong when 35M vectors were built in parts. float16 is how
14d stored these same vectors and ``energy.energies`` casts to float32 per block anyway, so the result
is identical and the disk is halved."""

EMBED_REPORT = OUT / "embed_report.parquet"
"""What ``embed_proteins`` measured per protein: residues, windows, seconds, file size and the
process's peak resident memory. Appended across runs, so the numbers survive a notebook re-run that
only hits the cache."""

RESIDUE_FEATURES = DATA / "models/proteome_residues.parquet"
"""The nine scalar features the energy model needs, already computed for 20,652 proteins (11.5M
residues): rsa, plddt, contacts, half-sphere exposure from AlphaFold, and ESM-2's log-probabilities.
So the features are **not** a bottleneck -- no structure has to be downloaded and no model run for
them -- and the structure is downloaded only for the contact graph."""

ENERGY_MODELS = DATA / "models/energy_models_15f.pt"
"""14c's trained two-energy model, three seeds, cached. ``qafi_core.energy.load`` refuses a cache
trained under other settings, and accepts this one."""

SITE_QUANTILE = 0.25
"""The worst share of a protein's positions that counts as sensitive on an axis, when labelling
``position_is``. 0.25 is what 14d used, so the rows this module writes mean the same as 14d's."""


AFDB_RETRIES = 4
AFDB_BACKOFF = 10.0
"""**AlphaFold DB rate-limits a run of this size.** Asking for 500 structures as fast as the loop can
ask got 99 files and then ``HTTP 429 Too Many Requests`` for 368 of them -- measured, not foreseen. So a
429 (or a 5xx) is waited out and retried: ``Retry-After`` if the server sends one, else
``AFDB_BACKOFF`` doubling per attempt. A 404 is not retried, because it is an answer."""


def download_structure(
    uniprot_id: str,
    *,
    out_dir: Path = STRUCTURES,
    version: int = AFDB_VERSION,
    timeout: float = 60.0,
    overwrite: bool = False,
    retries: int = AFDB_RETRIES,
    backoff: float = AFDB_BACKOFF,
) -> dict:
    """Fetch one protein's AlphaFold model into ``out_dir``. Returns a row saying what happened.

    No exception on a miss: AlphaFold DB has no entry for a sequence longer than 2,700 residues, and a
    stage-1 ranking contains those, so "not in AlphaFold DB" is an answer this has to be able to give.
    A rate-limited or failed request is retried (see ``AFDB_RETRIES``); the row says which attempt won.
    """
    import urllib.error
    import urllib.request

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    dest = out_dir / f"AF-{uniprot_id}-F1-model_v{version}.pdb"
    row = {"uniprot_id": uniprot_id, "path": str(dest), "kb": 0.0, "tries": 0, "status": "ok"}
    if dest.exists() and not overwrite:
        row["kb"] = dest.stat().st_size / 1e3
        row["status"] = "已有"
        return row
    url = AFDB_FILE.format(acc=uniprot_id, version=version)
    request = urllib.request.Request(url, headers={"User-Agent": AFDB_AGENT})
    for attempt in range(retries + 1):
        row["tries"] = attempt + 1
        try:
            with urllib.request.urlopen(request, timeout=timeout) as response:
                body = response.read()
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                row["status"] = "AlphaFold DB 里没有（HTTP 404）"
                return row
            row["status"] = f"HTTP {exc.code}"
            retry_after = exc.headers.get("Retry-After") if exc.headers else None
            wait = float(retry_after) if (retry_after or "").strip().isdigit() else backoff * 2**attempt
        except (urllib.error.URLError, TimeoutError) as exc:
            row["status"] = f"下载失败：{exc}"
            wait = backoff * 2**attempt
        else:
            dest.write_bytes(body)
            row["kb"] = len(body) / 1e3
            row["status"] = "ok"
            return row
        if attempt < retries:
            time.sleep(wait)
    return row


def download_structures(uniprot_ids, *, pause: float = 0.2, verbose: bool = False, **kwargs) -> pd.DataFrame:
    """``download_structure`` over a list, one request at a time, ``pause`` seconds apart. One row each.

    Serial and paced on purpose: the database is a shared service and the whole run is a few minutes
    either way. ``pause`` is skipped for a protein that is already on disk, so a re-run costs nothing.
    """
    rows = []
    for i, uniprot_id in enumerate(dict.fromkeys(str(u) for u in uniprot_ids), 1):
        row = download_structure(uniprot_id, **kwargs)
        rows.append(row)
        if row["status"] != "已有" and pause:
            time.sleep(pause)
        if verbose and i % 50 == 0:
            done = sum(r["status"] in ("ok", "已有") for r in rows)
            print(f"   结构 {i} 个请求完毕，拿到 {done} 个", flush=True)
    return pd.DataFrame(rows)


LANGUAGE_MODEL_SRC = ROOT / "databricks/src"
"""``lakehouse.language_model`` lives with the Databricks jobs (it is what the cluster runs) and is on
pytest's path, not on the package's. It is imported from there rather than copied, because the point is
that a vector computed now comes out of the same code as a cached one."""


def language_model():
    """The module 07e used to make the cached vectors, with its revision checked against this module's.

    Checked rather than assumed: ``EMBEDDINGS_EXTRA`` is named after a checkpoint, and two caches under
    one name is the one mistake that cannot be noticed later.
    """
    import sys

    if str(LANGUAGE_MODEL_SRC) not in sys.path:
        sys.path.insert(0, str(LANGUAGE_MODEL_SRC))
    from lakehouse import language_model as lm

    if lm.REVISION != REVISION:
        raise RuntimeError(f"语言模型版本不一致：lakehouse 用 {lm.REVISION}，缓存目录是 {REVISION}")
    return lm


def embed_proteins(
    proteins: pd.DataFrame,
    *,
    out_dir: Path = EMBEDDINGS_EXTRA,
    report_path: Path | None = EMBED_REPORT,
    tokens_per_batch: int = 2048,
    max_residues: int | None = None,
    every: int = 10,
    verbose: bool = True,
) -> pd.DataFrame:
    """Run ESM-2 650M on ``proteins`` (uniprot_id, sequence) and cache every residue's 1280-wide vector.

    This is the input stage 2 used to declare impossible here. One protein per forward batch, written to
    its own file and dropped from memory before the next one starts, so what is held is the weights
    (2.5 GB in the full precision 07e pinned, and halving it would change the vectors) plus one
    protein's activations -- **4.2 GB in all, whether the call is for 10 proteins or 500**. That is the
    point of the batch of one: the ceiling is a property of the code, not of how much was asked for.

    Resumable: a protein whose file exists is skipped, and a ``.tmp`` left by an interrupted run is
    deleted rather than read. Long proteins are **not truncated** -- ``read_proteins`` covers them with
    overlapping 1,022-residue windows -- so ``max_residues`` exists only as a safety valve and is off.

    Two memory numbers per protein, because on a Mac one of them lies: ``peak_rss_gb`` is the process
    high-water mark, and the weights are **not in it** -- they sit in GPU buffers of the same physical
    memory, which ``mps_gb`` reports from the driver. The sum is what the machine actually gives up.

    Returns one row per protein asked for: residues, windows, seconds, kb, peak_rss_gb, mps_gb, status.
    """
    import gc
    import resource

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    if out_dir.name != "embeddings" or out_dir.parent.name != f"{REVISION}-stage2":
        raise ValueError(f"{out_dir} 不是本模块的向量目录（应为 …/{REVISION}-stage2/embeddings）")
    for orphan in out_dir.glob("*.parquet.tmp"):
        orphan.unlink()

    want = proteins.drop_duplicates("uniprot_id")[["uniprot_id", "sequence"]].reset_index(drop=True)
    peak = lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9  # macOS: bytes  # noqa: E731
    nan = float("nan")
    rows, todo = [], []
    for row in want.itertuples(index=False):
        dest = out_dir / f"{row.uniprot_id}.parquet"
        residues = len(row.sequence)
        if dest.exists():
            rows.append(
                {"uniprot_id": row.uniprot_id, "residues": residues, "windows": 0, "seconds": 0.0,
                 "kb": dest.stat().st_size / 1e3, "peak_rss_gb": nan, "mps_gb": nan, "status": "已有"}
            )  # fmt: skip
        elif max_residues is not None and residues > max_residues:
            rows.append(
                {"uniprot_id": row.uniprot_id, "residues": residues, "windows": 0, "seconds": 0.0,
                 "kb": 0.0, "peak_rss_gb": nan, "mps_gb": nan,
                 "status": f"超过 {max_residues} 个残基，跳过"}
            )  # fmt: skip
        else:
            todo.append(row)

    if todo:
        lm = language_model()
        if verbose:
            residues = sum(len(r.sequence) for r in todo)
            print(f"加载 ESM-2 650M（{len(todo)} 个蛋白要算，{residues:,} 个残基）", flush=True)
        model, tokenizer = lm.load()
        on_gpu = str(next(model.parameters()).device).startswith("mps")

        def gpu_gb() -> float:
            if not on_gpu:
                return 0.0
            import torch

            return torch.mps.driver_allocated_memory() / 1e9

        if verbose:
            print(f"   权重就位，进程 {peak():.2f} GB + GPU {gpu_gb():.2f} GB", flush=True)
        started = time.time()
        try:
            for i, row in enumerate(todo, 1):
                t0 = time.time()
                spans = lm.windows(len(row.sequence))
                ((_, vectors),) = lm.read_proteins(
                    [row.sequence], model, tokenizer, embeddings=True, tokens_per_batch=tokens_per_batch
                )
                frame = pd.DataFrame(
                    {
                        "uniprot_id": row.uniprot_id,
                        "position": np.arange(1, len(row.sequence) + 1, dtype="int32"),
                        "embedding": list(vectors.astype("float16")),
                    }
                )
                dest = out_dir / f"{row.uniprot_id}.parquet"
                tmp = dest.with_suffix(".parquet.tmp")
                frame.to_parquet(tmp, index=False)
                os.replace(tmp, dest)
                del vectors, frame
                lm.free_memory()
                rows.append(
                    {"uniprot_id": row.uniprot_id, "residues": len(row.sequence), "windows": len(spans),
                     "seconds": time.time() - t0, "kb": dest.stat().st_size / 1e3,
                     "peak_rss_gb": peak(), "mps_gb": gpu_gb(), "status": "ok"}
                )  # fmt: skip
                if verbose and (i % every == 0 or i == len(todo)):
                    done = sum(r["residues"] for r in rows if r["status"] == "ok")
                    rate = done / (time.time() - started)
                    left = sum(len(r.sequence) for r in todo) - done
                    print(
                        f"   {i}/{len(todo)} 个蛋白，{rate:.0f} 残基/秒，"
                        f"内存 进程峰值 {peak():.2f} + GPU {gpu_gb():.2f} GB，"
                        f"还剩约 {left / rate / 60:.1f} 分钟",
                        flush=True,
                    )
        finally:
            del model, tokenizer
            gc.collect()
            lm.free_memory()
        embedding_index.cache_clear()  # the cache just grew

    report = pd.DataFrame(rows)
    if report_path is not None and len(report):
        report_path = Path(report_path)
        report_path.parent.mkdir(parents=True, exist_ok=True)
        if report_path.exists():
            old = pd.read_parquet(report_path)
            fresh = report[report.status == "ok"]
            kept = old[~old.uniprot_id.isin(set(fresh.uniprot_id))]
            pd.concat([kept, fresh], ignore_index=True).to_parquet(report_path, index=False)
        else:
            report.to_parquet(report_path, index=False)
    return report


@functools.lru_cache(maxsize=1)
def embedding_index() -> pd.Series:
    """uniprot_id -> the parquet file holding its per-residue ESM-2 650M vectors.

    Both caches, 07e's part files first: a protein in both keeps 07e's, so a re-run here can never
    shadow the numbers 14d's site map was built on. The part files are opened for one column; the
    per-protein files are named after their protein, so indexing them reads nothing at all.
    """
    frames = [
        pd.read_parquet(path, columns=["uniprot_id"]).assign(part=str(path))
        for path in sorted(EMBEDDINGS.glob("part-*.parquet"))
    ]
    mine = sorted(EMBEDDINGS_EXTRA.glob("*.parquet")) if EMBEDDINGS_EXTRA.exists() else []
    if mine:
        frames.append(pd.DataFrame({"uniprot_id": [p.stem for p in mine], "part": [str(p) for p in mine]}))
    if not frames:
        return pd.Series(dtype="object", name="part")
    everything = pd.concat(frames, ignore_index=True)
    return everything.drop_duplicates("uniprot_id").set_index("uniprot_id").part


def read_vectors(part: str | Path, uniprot_ids, *, batch: int = 2048) -> tuple[pd.DataFrame, np.ndarray]:
    """The per-residue ESM-2 650M vectors of some proteins out of one part file: (index, matrix).

    Three things here are about memory, not speed. Reading in batches, because each part is a single
    row group and ``read_parquet(filters=...)`` decodes all 40,684 x 1280 floats at once and holds
    them as a pandas column of 40,684 little arrays -- about 1.8 GB. Counting the wanted rows first
    and filling a pre-allocated matrix, so the batches are never all held at once. And **float16**,
    which is how 14d stored these same vectors; ``qafi_core.energy.energies`` casts to float32 per
    block anyway, so the result is identical and the matrix is half the size.
    """
    import pyarrow.parquet as pq

    want = set(uniprot_ids)
    reader = pq.ParquetFile(part)
    empty = pd.DataFrame({"uniprot_id": [], "position": []}), np.zeros((0, 0), dtype="float16")
    keys = reader.read(columns=["uniprot_id", "position"]).to_pandas()
    total = int(keys.uniprot_id.isin(want).sum())
    if not total:
        return empty
    del keys

    kept, matrix, filled = [], None, 0
    for arrow in reader.iter_batches(batch_size=batch, columns=["uniprot_id", "position", "embedding"]):
        piece = arrow.to_pandas()
        piece = piece[piece.uniprot_id.isin(want)]
        if not len(piece):
            continue
        block = np.stack(piece.embedding.to_numpy()).astype("float16")
        if matrix is None:
            matrix = np.empty((total, block.shape[1]), dtype="float16")
        matrix[filled : filled + len(block)] = block
        filled += len(block)
        kept.append(piece[["uniprot_id", "position"]])
    return (pd.concat(kept, ignore_index=True), matrix) if kept else empty


def collect_vectors(paths, uniprot_ids) -> tuple[pd.DataFrame, np.ndarray]:
    """``read_vectors`` over several files at once: one index and one matrix, in the files' order.

    Needed because the two caches have different shapes -- 07e's part files hold about 46 proteins each,
    ``embed_proteins`` writes one file per protein -- and the energies are computed per batch of
    proteins, not per file. The index's row order is the matrix's row order, which is what ``vec_row``
    then means.
    """
    empty = pd.DataFrame({"uniprot_id": [], "position": []}), np.zeros((0, 0), dtype="float16")
    keys, blocks = [], []
    for path in paths:
        where, matrix = read_vectors(path, uniprot_ids)
        if len(where):
            keys.append(where)
            blocks.append(matrix)
    if not keys:
        return empty
    return pd.concat(keys, ignore_index=True), np.concatenate(blocks)


FEATURE_COLUMNS = [
    "uniprot_id", "position", "aa", "logprobs", "esm_wt_logprob", "esm_entropy",
    "plddt", "rsa", "contacts_8", "contacts_12", "hse_up", "hse_down",
]  # fmt: skip
"""The columns ``substitution_table`` needs out of ``RESIDUE_FEATURES``; the file has two more."""


def residue_features(uniprot_ids, *, batch: int = 8192) -> pd.DataFrame:
    """The nine scalar features of these proteins' residues, streamed out of ``RESIDUE_FEATURES``.

    ``read_parquet(filters=...)`` on this 1.4 GB file decodes every row group a wanted protein falls
    in -- 20 groups x 122,880 rows for 40 proteins, about 800 MB of arrow buffers for 41,000 rows
    kept. Scanning in batches and keeping the matching ones halves that.
    """
    import pyarrow.dataset as pads

    ids = sorted({str(u) for u in uniprot_ids})
    scanner = pads.dataset(RESIDUE_FEATURES).to_batches(
        filter=pads.field("uniprot_id").isin(ids),
        columns=FEATURE_COLUMNS,
        batch_size=batch,
        use_threads=False,
    )
    kept = [arrow.to_pandas() for arrow in scanner if arrow.num_rows]
    return pd.concat(kept, ignore_index=True) if kept else pd.DataFrame(columns=FEATURE_COLUMNS)


def substitution_table(residues: pd.DataFrame) -> pd.DataFrame:
    """Every substitution of every position of some proteins, with the nine features the model reads.

    ``residues`` is one row per residue with the columns of ``RESIDUE_FEATURES`` plus ``vec_row``, the
    row of the vector matrix that residue's vector sits in -- so the matrix never has to be reordered
    to match. ``esm_delta`` is computed from the stored 20 log-probabilities, in the documented order
    ACDEFGHIKLMNPQRSTVWY, which is ``qafi_core.stability.add_features``'s definition without needing
    the language model again.
    """
    from qafi_core import energy

    code = {a: i for i, a in enumerate(energy.AMINO_ACIDS)}
    n = len(energy.AMINO_ACIDS)
    here = np.repeat(np.arange(len(residues)), n)  # into ``residues`` itself, for the log-probabilities
    out = pd.DataFrame(
        {
            "uniprot_id": np.repeat(residues["uniprot_id"].to_numpy(), n),
            "position": np.repeat(residues["position"].to_numpy(), n),
            "wt_aa": np.repeat(residues["aa"].to_numpy(), n),
            "mut_aa": np.tile(list(energy.AMINO_ACIDS), len(residues)),
            "row": np.repeat(residues["vec_row"].to_numpy(), n),
        }
    )
    for column in ["rsa", "plddt", "contacts_8", "contacts_12", "hse_up", "hse_down"]:
        out[column] = np.repeat(residues[column].to_numpy(), n)
    out["esm_wt"] = np.repeat(residues["esm_wt_logprob"].to_numpy(), n)
    out["esm_entropy"] = np.repeat(residues["esm_entropy"].to_numpy(), n)
    logprobs = np.stack(residues["logprobs"].to_numpy())
    out["esm_delta"] = (
        logprobs[here, out.mut_aa.map(code).to_numpy()] - logprobs[here, out.wt_aa.map(code).to_numpy()]
    )
    return out[out.wt_aa != out.mut_aa].dropna(subset=energy.FEATURES).reset_index(drop=True)


def append_site_map(site_map: pd.DataFrame, out: Path | None = EXTRA_SITES) -> None:
    """Add these positions to ``out``, replacing whatever rows those proteins had. Idempotent."""
    if out is None or not len(site_map):
        return
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists():
        old = pd.read_parquet(out)
        keep = old[~old.uniprot_id.isin(set(site_map.uniprot_id))]
        site_map = pd.concat([keep, site_map], ignore_index=True)
    site_map.to_parquet(out, index=False)
    modality_reference.cache_clear()  # the cohort just changed


def _batch_keys(parts: pd.Series, size: int) -> np.ndarray:
    """Which proteins are computed together: one key per protein, grouped by vector file.

    07e's part files hold about 46 proteins each, so the file is the batch -- reading it once is the
    point of ``read_vectors``. ``embed_proteins`` writes one file per protein, and a batch of one would
    re-scan the 1.4 GB feature table per protein (about 20 s each), so those are grouped ``size`` at a
    time: the whole cost of a batch is one scan and one small matrix.
    """
    mine = parts.astype(str).str.startswith(str(EMBEDDINGS_EXTRA)).to_numpy()
    order = np.cumsum(mine) - 1
    return np.where(mine, [f"stage2-{i // size:04d}" for i in order], parts.astype(str).to_numpy())


def build_site_map(
    uniprot_ids,
    *,
    out: Path | None = EXTRA_SITES,
    quantile: float = SITE_QUANTILE,
    chunk: int = 20_000,
    batch_proteins: int = 24,
    verbose: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """14c's two energies for every position of these proteins, as a site map. Returns (map, report).

    This is what lets stage 2's coverage follow stage 1's ranking instead of a folder of 100 files.
    Nothing is trained and no language model is loaded: the vectors come from ``EMBEDDINGS``, the nine
    features from ``RESIDUE_FEATURES``, and the weights from ``ENERGY_MODELS``.

    Memory is the constraint, not time. Two things are read in pieces rather than whole: one batch of
    proteins' vectors at a time through ``collect_vectors`` (itself batched), and the substitutions in
    blocks of ``chunk``, because the model reads one 1280-wide vector **per substitution**, i.e. 19
    copies of each residue's vector -- 20,000 rows is 100 MB, 200,000 would be a gigabyte per block per
    model. Measured on the 345 proteins of chapter 04: about half a minute, and 1.6-2.2 GB resident at
    the peak -- a process high-water mark, so it includes what the batches before it left behind.

    **Each batch is appended to ``out`` as soon as it is computed**, so an interrupted run keeps what it
    finished and a re-run asks for the proteins that are still missing. A protein with no cached vectors
    is skipped with that as its reason; ``embed_proteins`` is what makes the vectors in the first place.
    """
    from qafi_core import energy, stability
    from qafi_core import sites as core_sites

    models = energy.load(ENERGY_MODELS)
    if not models:
        raise RuntimeError(f"{ENERGY_MODELS} 不在，或者训练设置和 energy.SETTINGS 不一致")
    device = stability.device()
    for model, _, _ in models:
        model.to(device)  # the cache loads on the CPU; energies() puts its tensors on the fast device

    index = embedding_index()
    want = list(dict.fromkeys(str(u) for u in uniprot_ids))
    report = pd.DataFrame({"uniprot_id": want})
    report["status"] = np.where(report.uniprot_id.isin(index.index), "ok", "没有 650M 残基嵌入缓存")
    todo = report.loc[report.status == "ok", "uniprot_id"].tolist()

    maps = []
    plan = pd.DataFrame({"uniprot_id": todo, "part": index.reindex(todo).values})
    plan["batch"] = _batch_keys(plan["part"], batch_proteins)
    for batch, members in plan.groupby("batch", sort=True):
        ids = sorted(members.uniprot_id)
        where, vectors = collect_vectors(sorted(set(members.part)), ids)
        where["vec_row"] = np.arange(len(where))
        features = residue_features(ids)
        residues = (
            features.merge(where, on=["uniprot_id", "position"])
            .sort_values(["uniprot_id", "position"], kind="stable")
            .reset_index(drop=True)
        )
        rows = substitution_table(residues)
        fold, func = [], []
        for start in range(0, len(rows), chunk):
            piece = rows.iloc[start : start + chunk]
            f, g = zip(
                *(energy.energies(m, s, piece, vectors, energy.FEATURES) for m, s, _ in models),
                strict=True,
            )
            fold.append(np.mean(f, axis=0))
            func.append(np.mean(g, axis=0))
        rows["ddg_fold"], rows["ddg_func"] = np.concatenate(fold), np.concatenate(func)
        by_position = (
            rows.groupby(["uniprot_id", "position"])[["ddg_fold", "ddg_func"]]
            .mean()
            .reset_index()
            .rename(columns={"ddg_fold": "fold_cost", "ddg_func": "func_cost"})
        )
        # the same labelling rule 14d used, per protein, so position_is means what it means there
        by_position["position_is"] = np.concatenate(
            [
                core_sites.position_classes(g.fold_cost, g.func_cost, quantile)
                for _, g in by_position.groupby("uniprot_id", sort=False)
            ]
        )
        maps.append(by_position)
        append_site_map(by_position, out)  # per batch, so an interrupted run keeps what it finished
        del residues, vectors, rows, where
        if verbose:
            import resource

            peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9
            print(
                f"   {Path(batch).name}: {len(ids)} 个蛋白、{len(by_position):,} 个位置，"
                f"进程峰值 {peak:.2f} GB",
                flush=True,
            )

    site_map = pd.concat(maps, ignore_index=True) if maps else pd.DataFrame(columns=SITE_COLUMNS)
    return site_map, report
