"""Stage 3 -- which molecule to try against this pocket.

In: ``pockets`` (one row per pocket, with the structure path).  Out: ``molecules``, the candidates,
each with a docking score and the three numbers that decide whether a chemist can work with it.

What the columns mean, once:

  * **SMILES** -- a molecule written as a line of text, so ``CCO`` is ethanol.
  * **docking score** -- a physics-flavoured estimate of how tightly the molecule sits in the pocket,
    in kcal/mol, more negative = tighter. It is a cheap stand-in for an affinity measurement, and a
    weak one: good docking scores are routinely wrong.
  * **QED** -- how much the molecule resembles known oral drugs, 0-1, higher better.
  * **SA score** -- how hard it looks to synthesise, 1-10, lower better. A molecule nobody can make
    is not a candidate.
  * **logP** -- oil/water partition; too low and it never crosses a membrane, too high and it sticks
    to everything.

Three tools do the work, and each one lives in its own place (see ``tool_status``):

  1. **RDKit** (in this project's own environment) -- every number that is a function of the molecule
     alone: QED, SA score, logP, and the three extra properties Lipinski needs;
  2. **AutoDock Vina 1.2.5** + **Open Babel** (a separate conda environment, called as binaries) --
     the docking score, in a box computed from the pocket's own residues;
  3. **PMDM** (a pocket-conditioned diffusion model, its own conda environment, weights in
     ``data/tools/pmdm/``) -- the molecules themselves, generated for one pocket at a time.

Nothing here is a model this project trained. Stage 3 is an integration stage: its job is to turn
a pocket into molecules with honest numbers attached, using other people's tools, and to say which
tool produced what. The contract has no column for that, so where a molecule came from is written
into ``molecule_id`` -- ``...-g1`` for generated, ``...-l1`` for screened out of a public library --
and ``design_molecules`` keeps the choice in ``df.attrs["source"]``.

**Limit to state up front**: ``smiles`` is one molecule, so this stage can only ever propose an
occupancy inhibitor. A degrader is a two-ended molecule (one end on the target, one on an E3 ligase)
and one SMILES column cannot describe the job it has to do, let alone score it by docking into the
target's pocket. Pockets whose modality is ``degrader`` are therefore handled as "an inhibitor
anyway, flagged", never as a degrader design.
"""

from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.parse
import urllib.request
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

from .contracts import MOLECULES, POCKETS

STATUS = "REAL（PMDM 生成 + Vina 对接 + RDKit 成药性，见 05）"

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
OUT = DATA / "molecules"
"""Everything this stage writes: receptors, pocket files, generated molecules, caches."""

TOOLS = DATA / "tools"

# --- where the other two tools live --------------------------------------------------------------
# RDKit is imported in this process. Vina/Open Babel and PMDM are not importable here: they need
# their own environments (vina has no osx-arm64 wheel; PMDM needs torch-geometric + torch-cluster).
# So they are called as processes, and their paths are configurable, never guessed at import time.

VINA = Path(os.environ.get("QAFI_VINA", "/opt/anaconda3/envs/qafi_smallmol/bin/vina"))
OBABEL = Path(os.environ.get("QAFI_OBABEL", "/opt/anaconda3/envs/qafi_smallmol/bin/obabel"))
PMDM_PYTHON = Path(os.environ.get("QAFI_PMDM_PYTHON", "/opt/anaconda3/envs/qafi_pmdm/bin/python"))
PMDM_REPO = Path(os.environ.get("QAFI_PMDM_REPO", TOOLS / "pmdm/repo"))
PMDM_CKPT = Path(os.environ.get("QAFI_PMDM_CKPT", TOOLS / "pmdm/500.pt"))

# --- parameters, all of them named here ----------------------------------------------------------

BOX_PADDING = 6.0
"""Å added to the pocket's bounding box on every side, so a ligand can lie across the whole pocket."""

BOX_MIN = 16.0
BOX_MAX = 30.0
"""The docking box is clamped to this range per axis: smaller than 16 Å and nothing fits, larger than
30 Å and the search is no longer about this pocket."""

POCKET_MAX_RESIDUES = 50
"""The pocket file handed to the generative model is capped at this many residues (the ones nearest
the pocket). Sampling cost grows with the protein atoms the model reads on every denoising step, and
the training pockets are a few dozen residues, so the cap is both a budget and a match."""

POCKET_SHELL = 8.0
"""Å. The pocket file handed to the generative model is the pocket's own residues **plus** every
residue with a heavy atom this close to one of them. PMDM was trained on CrossDocked pockets, which
are the residues within 10 Å of a bound ligand -- a few dozen of them. Our pockets are 3-20 residues,
so without the shell the model is conditioned on a fragment of a pocket and mostly returns fragments
of molecules."""

EXHAUSTIVENESS = 8
"""Vina's search effort. 8 is Vina's own default."""

GEN_ATOMS = 22
"""Heavy atoms per generated molecule. PMDM's own default is 29; 22 is nearer the size of a molecule
that fits a small pocket, and the model does not choose this for itself."""

GEN_STEPS = 300
"""Denoising steps per sample. PMDM's own schedule is 1000 and ``skip = 1000 // n_steps`` subsamples
it (DDIM), so 300 is a third of the cost and a worse molecule. One pocket at 1000 steps takes 15-20
minutes on this machine, so 300 is what makes seven pockets a lunch break instead of two days. It is
a cost decision and it is the first thing to put back."""

GEN_BATCH = 6
"""Samples per forward batch, and therefore per pocket (one batch). Memory is weights + one batch of
activations, so it does not grow with the number of pockets."""

OVERSAMPLE = 2
"""How many molecules to generate per molecule kept. Generative models emit invalid and duplicated
molecules, so the ratio has to be budgeted for rather than discovered."""

LIPINSKI = {"mw": 500.0, "logp": 5.0, "hbd": 5, "hba": 10}
"""Lipinski's rule of five, as the thresholds themselves: molecular weight <= 500 Da, logP <= 5,
hydrogen-bond donors <= 5, acceptors <= 10. ``lipinski_pass`` here means **all four**, which is
stricter than the usual "no more than one violation"."""

PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
"""PubChem's REST interface. Two things come from it and neither is ever written from memory: the
SMILES of a named marketed drug, and the public library the screening fallback uses."""


def tool_status() -> pd.DataFrame:
    """One row per tool: is it here, which version, and what breaks without it."""
    rows = []

    try:
        import rdkit

        rdkit_v, rdkit_ok = rdkit.__version__, True
    except ImportError:
        rdkit_v, rdkit_ok = "", False
    rows.append(
        {
            "工具": "RDKit",
            "装在哪": "项目环境 .venv（uv pip install rdkit）",
            "有没有": rdkit_ok,
            "版本": rdkit_v,
            "缺了会怎样": "qed / sa_score / logp / lipinski_pass 四列全没有",
        }
    )

    for name, path, what in [
        ("AutoDock Vina", VINA, "dock_score 没有"),
        ("Open Babel", OBABEL, "受体和配体转不成 pdbqt，对接跑不了"),
    ]:
        version = ""
        if path.exists():
            flag = "--version" if name.startswith("AutoDock") else "-V"
            try:
                version = subprocess.run(
                    [str(path), flag], capture_output=True, text=True, timeout=60
                ).stdout.splitlines()[0][:40]
            except (OSError, subprocess.SubprocessError, IndexError):
                version = "装了但答不出版本"
        rows.append(
            {"工具": name, "装在哪": str(path), "有没有": path.exists(), "版本": version, "缺了会怎样": what}
        )

    ok = PMDM_PYTHON.exists() and PMDM_REPO.exists() and PMDM_CKPT.exists()
    repo = PMDM_REPO.relative_to(ROOT) if PMDM_REPO.is_relative_to(ROOT) else PMDM_REPO
    weights = ""
    if PMDM_CKPT.exists():
        weights = f"权重 {PMDM_CKPT.name}（{PMDM_CKPT.stat().st_size / 1e6:.0f} MB）"
    rows.append(
        {
            "工具": "PMDM（口袋条件扩散模型）",
            "装在哪": f"{PMDM_PYTHON}，代码 {repo}",
            "有没有": ok,
            "版本": weights,
            "缺了会怎样": "生成拿不到，只能退回虚拟筛选",
        }
    )
    return pd.DataFrame(rows)


# --- 1. the molecule on its own: RDKit -----------------------------------------------------------


_SASCORER = None


def _sascorer():
    """RDKit's SA score lives in Contrib, which is not on the import path. Loaded once, by file."""
    global _SASCORER
    if _SASCORER is not None:
        return _SASCORER
    from rdkit.Chem import RDConfig

    path = Path(RDConfig.RDContribDir) / "SA_Score"
    if str(path) not in sys.path:
        sys.path.append(str(path))
    import sascorer

    _SASCORER = sascorer
    return _SASCORER


def largest_fragment(smiles: str) -> str | None:
    """The biggest connected piece of ``smiles``, canonicalised; ``None`` if RDKit cannot read it.

    A SMILES with a ``.`` in it is two or more molecules -- a salt, or, from a generative model, a
    sample that never came together. The contract's ``smiles`` is one molecule, so one piece has to
    be chosen; taking the largest by heavy-atom count is what the generative-model papers do. How
    often this had to happen is reported, because it is a quality measure, not a detail.
    """
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if not frags:
        return None
    best = max(frags, key=lambda m: m.GetNumHeavyAtoms())
    return Chem.MolToSmiles(best)


def descriptors(smiles: str) -> dict | None:
    """The four contract columns plus the three properties Lipinski needs, all from the molecule.

    ``None`` means RDKit could not read the SMILES, which for a generated molecule is a real and
    frequent answer. Nothing here is random and nothing is read off a table: every number is a
    function of this one string, which is the whole reason the stub's columns could not be trusted.
    """
    from rdkit import Chem
    from rdkit.Chem import QED, Crippen, Descriptors, Lipinski

    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumHeavyAtoms() == 0:
        return None
    try:
        qed = float(QED.qed(mol))
        sa = float(_sascorer().calculateScore(mol))
    except Exception:  # a molecule RDKit parses but QED/SA cannot score
        return None
    mw = float(Descriptors.MolWt(mol))
    logp = float(Crippen.MolLogP(mol))
    hbd = int(Lipinski.NumHDonors(mol))
    hba = int(Lipinski.NumHAcceptors(mol))
    return {
        "smiles": Chem.MolToSmiles(mol),
        "qed": round(qed, 4),
        "sa_score": round(sa, 3),
        "logp": round(logp, 3),
        "mw": round(mw, 2),
        "hbd": hbd,
        "hba": hba,
        "heavy_atoms": mol.GetNumHeavyAtoms(),
        "lipinski_pass": bool(
            mw <= LIPINSKI["mw"]
            and logp <= LIPINSKI["logp"]
            and hbd <= LIPINSKI["hbd"]
            and hba <= LIPINSKI["hba"]
        ),
    }


def profile(smiles_list) -> pd.DataFrame:
    """``descriptors`` over many SMILES, with a row per input and ``None`` kept as a failed row."""
    rows = []
    for s in smiles_list:
        d = descriptors(s) or {}
        rows.append({"input_smiles": s, "parsed": bool(d), **d})
    return pd.DataFrame(rows)


# --- 2. where to dock: the box, from the pocket's own residues ------------------------------------


def _read_structure(path: str | os.PathLike):
    from .pockets import read_structure

    return read_structure(path)


def pocket_box(
    structure_path: str | os.PathLike,
    residues,
    *,
    padding: float = BOX_PADDING,
    lo: float = BOX_MIN,
    hi: float = BOX_MAX,
) -> dict:
    """Centre and side lengths of the docking box, from the heavy atoms of the pocket's residues.

    The pocket arrives as UniProt positions (the ``pockets`` contract), the structure file has the
    coordinates, so the box is the pocket's own bounding box plus ``padding``, clamped to
    ``[lo, hi]`` per axis. Nothing about the box is a free parameter beyond those three numbers.
    """
    _, coords = _read_structure(structure_path)
    have = [int(r) for r in residues if int(r) in coords]
    if not have:
        raise ValueError(f"none of the {len(list(residues))} pocket residues are in {structure_path}")
    xyz = np.vstack([coords[r] for r in have])
    centre = xyz.mean(axis=0)
    size = np.clip((xyz.max(0) - xyz.min(0)) + padding, lo, hi)
    return {
        "center": tuple(round(float(v), 3) for v in centre),
        "size": tuple(round(float(v), 1) for v in size),
        "n_residues_found": len(have),
        "n_residues_missing": len(list(residues)) - len(have),
        "n_atoms": int(len(xyz)),
    }


def write_pocket_pdb(
    structure_path: str | os.PathLike,
    residues,
    out_path: str | os.PathLike,
    *,
    shell: float = POCKET_SHELL,
    max_residues: int = POCKET_MAX_RESIDUES,
) -> dict:
    """Write a PDB holding only the pocket: its residues plus every residue within ``shell`` Å.

    This is what the generative model is conditioned on, and the one thing the previous attempt at
    this stage got stuck on: ``pdb_to_pocket_data`` in PMDM takes *every* atom of the file it is
    given (its own bounding-box filter is commented out in the repo), so handing it a whole protein
    conditions the model on the whole protein. Cutting the pocket out of the file is the filter.

    ``max_residues`` caps the file at the residues nearest the pocket, because the sampling cost is
    set by how many protein atoms the model has to look at on every one of its denoising steps. The
    cap is a cost decision, stated here rather than discovered as a slow run.
    """
    _, coords = _read_structure(structure_path)
    core = [int(r) for r in residues if int(r) in coords]
    if not core:
        raise ValueError(f"none of the pocket residues are in {structure_path}")
    anchor = np.vstack([coords[r] for r in core])
    keep = set(core)
    if shell > 0:
        near = []
        for number, xyz in coords.items():
            if number in keep:
                continue
            d = float(np.min(np.linalg.norm(xyz[:, None, :] - anchor[None, :, :], axis=-1)))
            if d <= shell:
                near.append((d, number))
        room = max(max_residues - len(keep), 0)
        keep.update(number for _, number in sorted(near)[:room])
    n_lines = 0
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(structure_path) as fh, open(out_path, "w") as w:
        for line in fh:
            if not line.startswith("ATOM") or len(line) < 27:
                continue
            try:
                number = int(line[22:26])
            except ValueError:
                continue
            if number in keep:
                w.write(line)
                n_lines += 1
        w.write("END\n")
    return {"path": str(out_path), "n_core": len(core), "n_residues": len(keep), "n_atoms": n_lines}


# --- 3. docking: Open Babel prepares, Vina scores ------------------------------------------------


def receptor_pdbqt(structure_path: str | os.PathLike, *, out_dir: Path | None = None, force: bool = False):
    """The whole protein as a rigid Vina receptor (``.pdbqt``), cached one file per structure.

    Open Babel adds hydrogens at pH 7.4 and Gasteiger charges and writes the rigid-receptor file
    (``-xr``). It is the slow step of a docking run (tens of seconds for a whole protein), and it
    does not depend on the pocket, so it is cached per protein and shared by that protein's pockets.
    The box, not the receptor file, is what makes a run about one pocket.
    """
    structure_path = Path(structure_path)
    out_dir = Path(out_dir or OUT / "receptors")
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / (structure_path.stem + ".pdbqt")
    if out.exists() and out.stat().st_size > 0 and not force:
        return {"path": str(out), "status": "已有", "seconds": 0.0, "kb": out.stat().st_size / 1e3}
    if not OBABEL.exists():
        return {"path": None, "status": f"没有 Open Babel（{OBABEL}）", "seconds": 0.0, "kb": 0.0}
    t0 = time.time()
    run = subprocess.run(
        [str(OBABEL), str(structure_path), "-O", str(out), "-xr", "-p", "7.4"],
        capture_output=True,
        text=True,
        timeout=900,
    )
    ok = out.exists() and out.stat().st_size > 0
    return {
        "path": str(out) if ok else None,
        "status": "ok" if ok else f"obabel 失败: {run.stderr.strip()[:120]}",
        "seconds": round(time.time() - t0, 1),
        "kb": round(out.stat().st_size / 1e3, 1) if ok else 0.0,
    }


def ligand_pdbqt(smiles: str, out_path: str | os.PathLike, *, seed: int = 0) -> dict:
    """SMILES -> one 3D conformer (RDKit ETKDG + MMFF) -> ``.pdbqt`` (Open Babel).

    RDKit does the geometry because it is in this process and its embedding is the better one; Open
    Babel only rewrites the file in the format Vina reads, with the torsion tree Vina needs.
    """
    from rdkit import Chem
    from rdkit.Chem import AllChem

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"path": None, "status": "RDKit 读不出这个 SMILES"}
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = int(seed) + 1
    if AllChem.EmbedMolecule(mol, params) != 0:
        if AllChem.EmbedMolecule(mol, useRandomCoords=True, randomSeed=int(seed) + 1) != 0:
            return {"path": None, "status": "生不出 3D 构象"}
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=400)
    except Exception:
        pass  # no MMFF parameters for this molecule: the raw embedding still docks
    sdf = out_path.with_suffix(".sdf")
    with Chem.SDWriter(str(sdf)) as w:
        w.write(mol)
    if not OBABEL.exists():
        return {"path": None, "status": f"没有 Open Babel（{OBABEL}）"}
    run = subprocess.run(
        [str(OBABEL), str(sdf), "-O", str(out_path)], capture_output=True, text=True, timeout=300
    )
    ok = out_path.exists() and out_path.stat().st_size > 0
    status = "ok" if ok else f"obabel: {run.stderr.strip()[:120]}"
    return {"path": str(out_path) if ok else None, "status": status}


def dock(
    smiles: str,
    receptor: str | os.PathLike,
    box: dict,
    *,
    seed: int = 0,
    exhaustiveness: int = EXHAUSTIVENESS,
    cpu: int = 4,
    work_dir: Path | None = None,
) -> dict:
    """Dock one molecule into one box and return Vina's best affinity, in kcal/mol.

    Docking, in one sentence: Vina tries a few thousand placements of the molecule inside the box,
    scores each with an empirical energy function and keeps the best one; the number it reports is
    that pose's score, more negative = tighter. The score is **not** a measured affinity and the
    error bars are large (a couple of kcal/mol), which is why this stage reports it next to QED and
    SA score instead of on its own.
    """
    if not VINA.exists():
        return {"dock_score": None, "status": f"没有 Vina（{VINA}）", "seconds": 0.0}
    tmp = Path(work_dir) if work_dir else Path(tempfile.mkdtemp(prefix="qafi-dock-"))
    tmp.mkdir(parents=True, exist_ok=True)
    try:
        lig = ligand_pdbqt(smiles, tmp / "ligand.pdbqt", seed=seed)
        if lig["path"] is None:
            return {"dock_score": None, "status": lig["status"], "seconds": 0.0}
        cx, cy, cz = box["center"]
        sx, sy, sz = box["size"]
        t0 = time.time()
        run = subprocess.run(
            [
                str(VINA),
                "--receptor",
                str(receptor),
                "--ligand",
                lig["path"],
                "--out",
                str(tmp / "out.pdbqt"),
                "--center_x",
                f"{cx}",
                "--center_y",
                f"{cy}",
                "--center_z",
                f"{cz}",
                "--size_x",
                f"{sx}",
                "--size_y",
                f"{sy}",
                "--size_z",
                f"{sz}",
                "--exhaustiveness",
                str(exhaustiveness),
                "--seed",
                str(seed),
                "--cpu",
                str(cpu),
            ],  # fmt: skip
            capture_output=True,
            text=True,
            timeout=1800,
        )
        seconds = round(time.time() - t0, 1)
        if run.returncode != 0:
            why = f"vina rc={run.returncode}: {run.stderr.strip()[:160]}"
            return {"dock_score": None, "status": why, "seconds": seconds}
        score = _best_affinity(run.stdout)
        if score is None:
            return {"dock_score": None, "status": "vina 没给出分数", "seconds": seconds}
        return {"dock_score": score, "status": "ok", "seconds": seconds, "n_poses": run.stdout.count("\n")}
    finally:
        if work_dir is None:
            shutil.rmtree(tmp, ignore_errors=True)


def dock_many(
    smiles_list,
    *,
    uniprot_id: str,
    pocket_id: str,
    receptor: str | os.PathLike,
    box: dict,
    seed: int = 0,
    exhaustiveness: int = EXHAUSTIVENESS,
    labels=None,
    verbose: bool = False,
) -> pd.DataFrame:
    """Dock a list of molecules into one pocket, reading and writing the docking cache.

    The cache key is (pocket, canonical SMILES), so re-running a notebook costs nothing and the
    seconds reported stay the seconds of the run that actually did the work.
    """
    cache = _dock_cached()
    mine = cache[(cache.uniprot_id == uniprot_id) & (cache.pocket_id == pocket_id)].set_index("smiles")
    rows, fresh = [], []
    for i, smiles in enumerate(smiles_list):
        label = labels[i] if labels is not None else f"m{i + 1}"
        if smiles in mine.index:
            hit = mine.loc[smiles]
            rows.append(
                {
                    "label": label,
                    "smiles": smiles,
                    "dock_score": float(hit.dock_score),
                    "seconds": float(hit.seconds),
                    "status": "缓存",
                }
            )
            continue
        got = dock(smiles, receptor, box, seed=seed, exhaustiveness=exhaustiveness)
        score = got["dock_score"]
        rows.append(
            {
                "label": label,
                "smiles": smiles,
                "dock_score": score if score is not None else np.nan,
                "seconds": got["seconds"],
                "status": got["status"],
            }
        )
        fresh.append(
            {
                "uniprot_id": uniprot_id,
                "pocket_id": pocket_id,
                "smiles": smiles,
                "dock_score": score if score is not None else np.nan,
                "seconds": got["seconds"],
                "status": got["status"],
            }
        )
        if verbose:
            print(f"   {label}: {score} kcal/mol（{got['seconds']}s）", flush=True)
    if fresh:
        _dock_cached(pd.DataFrame(fresh))
    return pd.DataFrame(rows)


def _best_affinity(stdout: str) -> float | None:
    """Vina prints a table of poses; mode 1 is the best one. Parsed, not assumed to be the last line."""
    for line in stdout.splitlines():
        parts = line.split()
        if len(parts) >= 4 and parts[0] == "1":
            try:
                return round(float(parts[1]), 3)
            except ValueError:
                return None
    return None


# --- 4. the molecules themselves: PMDM, a pocket-conditioned diffusion model ----------------------

_PMDM_DRIVER = r'''
"""Generated by pipeline.molecules -- PMDM sampling, driven from outside the repo.

Written to disk instead of imported because PMDM needs its own interpreter: torch-geometric,
torch-cluster and torch-scatter built for its torch, none of which belong in this project's
environment. Why not the repo's own ``sample_for_pdb.py``:

  * it reads ``args.savedir``, which its own argparse never defines -> AttributeError;
  * its ``torch.load`` has no ``weights_only=False``, which torch >= 2.6 needs for this checkpoint;
  * the repo predates numpy 1.24 (``np.long``), RDKit's drop of ``rdkit.six``, and PyG's move of
    ``radius_graph`` to pyg-lib, which has no osx-arm64 build.

Four shims below deal with those. The model, the transforms and the reconstruction are the repo's.
"""

import argparse
import json
import pickle
import resource
import sys
import time
import types
import warnings


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True)
    ap.add_argument("--ckpt", required=True)
    ap.add_argument("--pocket_pdb", required=True)
    ap.add_argument("--out_json", required=True)
    ap.add_argument("--num_samples", type=int, default=8)
    ap.add_argument("--batch_size", type=int, default=4)
    ap.add_argument("--num_atom", type=int, default=22)
    ap.add_argument("--n_steps", type=int, default=0)      # 0 = the checkpoint's own schedule
    ap.add_argument("--device", default="cpu")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    sys.path.insert(0, args.repo)
    import numpy as np
    np.long = np.int64                                      # removed in numpy 1.24

    import torch
    import torch_cluster
    import torch_geometric.nn as tgnn
    tgnn.radius_graph = torch_cluster.radius_graph          # PyG 2.8 routes these through pyg-lib
    tgnn.radius = torch_cluster.radius
    tgnn.knn_graph = torch_cluster.knn_graph

    from torch_geometric.inspector import Inspector
    if not hasattr(Inspector, "distribute"):                # renamed to collect_param_data
        Inspector.distribute = Inspector.collect_param_data

    tv = types.ModuleType("torchvision")                    # one unused import in utils/chem.py
    tvt = types.ModuleType("torchvision.transforms")
    tvf = types.ModuleType("torchvision.transforms.functional")
    tvf.to_tensor = lambda *a, **k: (_ for _ in ()).throw(RuntimeError("stub"))
    tvt.functional, tv.transforms = tvf, tvt
    sys.modules.setdefault("torchvision", tv)
    sys.modules.setdefault("torchvision.transforms", tvt)
    sys.modules.setdefault("torchvision.transforms.functional", tvf)

    six = types.ModuleType("rdkit.six")                     # dropped from RDKit years ago
    six.iteritems = lambda d: iter(d.items())
    moves = types.ModuleType("rdkit.six.moves")
    moves.cPickle = pickle
    six.moves, six.__path__ = moves, []
    sys.modules.setdefault("rdkit.six", six)
    sys.modules.setdefault("rdkit.six.moves", moves)

    from Bio import BiopythonWarning
    from Bio.PDB.PDBParser import PDBParser
    from Bio.PDB.Selection import unfold_entities
    from easydict import EasyDict
    from rdkit import Chem, RDLogger
    from torch_geometric.data import Batch

    from configs.dataset_config import get_dataset_info
    from models.epsnet import get_model
    from utils.data import ProteinLigandData
    from utils.misc import seed_all
    from utils.protein_ligand import ATOM_FAMILIES, PDBProtein
    from utils.reconstruct import MolReconsError, reconstruct_from_generated
    from utils.reconstruct_mdm import mol2smiles
    from utils.sample import construct_dataset_pocket
    from utils.transforms import (Compose, CountNodesPerGraph, FeaturizeLigandAtom,
                                  FeaturizeProteinAtom, GetAdj, LigandCountNeighbors)

    RDLogger.DisableLog("rdApp.*")
    warnings.simplefilter("ignore", BiopythonWarning)
    elements = torch.LongTensor([1, 6, 7, 8, 9, 15, 16, 17])   # crossdock ligand atom types

    # the pocket file as a protein dict (the repo's pdb_to_pocket_data, minus its dead box filter)
    ptable = Chem.GetPeriodicTable()
    structure = PDBParser().get_structure(None, args.pocket_pdb)[0]
    d = EasyDict({"element": [], "pos": [], "is_backbone": [], "atom_to_aa_type": []})
    for atom in unfold_entities(structure, "A"):
        name = atom.get_parent().get_resname()
        name = "MET" if name == "MSE" else name
        if name not in PDBProtein.AA_NAME_NUMBER:
            continue
        symbol = atom.element.capitalize()
        if symbol == "H":
            continue
        x, y, z = atom.get_coord()
        d["element"].append(ptable.GetAtomicNumber(symbol))
        d["pos"].append(torch.FloatTensor([x, y, z]))
        d["is_backbone"].append(atom.get_name() in ["N", "CA", "C", "O"])
        d["atom_to_aa_type"].append(PDBProtein.AA_NAME_NUMBER[name])
    n_protein_atoms = len(d["element"])
    d["element"] = torch.LongTensor(d["element"])
    d["pos"] = torch.stack(d["pos"], dim=0)
    d["is_backbone"] = torch.BoolTensor(d["is_backbone"])
    d["atom_to_aa_type"] = torch.LongTensor(d["atom_to_aa_type"])

    data = ProteinLigandData.from_protein_ligand_dicts(
        protein_dict=d,
        ligand_dict={"element": torch.empty([0], dtype=torch.long),
                     "pos": torch.empty([0, 3], dtype=torch.float),
                     "atom_feature": torch.empty([0, 8], dtype=torch.float),
                     "bond_index": torch.empty([2, 0], dtype=torch.long),
                     "bond_type": torch.empty([0], dtype=torch.long)})

    ckpt = torch.load(args.ckpt, map_location="cpu", weights_only=False)
    config = ckpt["config"]
    seed_all(args.seed)
    dataset_info = get_dataset_info("crossdock_pocket", False)
    data = Compose([LigandCountNeighbors(),
                    FeaturizeProteinAtom(config.dataset.name, pocket=True),
                    FeaturizeLigandAtom(config.dataset.name, pocket=True),
                    CountNodesPerGraph(),
                    GetAdj(only_prot=True)])(data)

    device = torch.device(args.device)
    model = get_model(config.model).to(device)
    model.load_state_dict(ckpt["model"])
    model.eval()
    n_steps = args.n_steps or config.model.num_diffusion_timesteps

    data_list, _ = construct_dataset_pocket(
        args.num_samples, args.batch_size, dataset_info, args.num_atom, args.num_atom, None, None,
        data.protein_atom_feature.float(), data.protein_atom_feature_full.float(),
        data.protein_pos, data.protein_bond_index)

    def unbatch(src, batch):
        return src.split(torch.bincount(batch).tolist(), dim=0)

    samples, t0 = [], time.time()
    for datas in data_list:
        batch = Batch.from_data_list(
            datas, follow_batch=["ligand_atom_feature", "protein_atom_feature_full"]).to(device)
        with torch.no_grad():
            pos_gen, _, atom_type, _ = model.langevin_dynamics_sample(
                ligand_atom_type=batch.ligand_atom_feature.float(),
                ligand_pos_init=batch.ligand_pos,
                ligand_bond_index=batch.ligand_bond_index,
                ligand_bond_type=batch.ligand_bond_type,
                ligand_num_node=batch.ligand_num_node,
                ligand_batch=batch.ligand_atom_feature_batch,
                protein_atom_type=batch.protein_atom_feature,
                protein_atom_feature_full=batch.protein_atom_feature_full,
                protein_pos=batch.protein_pos,
                protein_bond_index=batch.protein_bond_index,
                protein_backbone_mask=None,
                protein_batch=batch.protein_atom_feature_full_batch,
                num_graphs=batch.num_graphs,
                extend_order=False, n_steps=n_steps, step_lr=1e-6,
                w_global_pos=1.0, w_global_node=1.0, w_local_pos=1.0, w_local_node=1.0,
                global_start_sigma=float("inf"), sampling_type="generalized", eta=1.0, context=None)
        for pos, at in zip(unbatch(pos_gen, batch.ligand_atom_feature_batch),
                           unbatch(atom_type, batch.ligand_atom_feature_batch)):
            try:
                pos, at = pos.detach().cpu(), at.detach().cpu()
                element = torch.tensor([elements[i] for i in torch.argmax(at[:, :8], dim=1)])
                indicators = torch.zeros([pos.size(0), len(ATOM_FAMILIES)], dtype=torch.long)
                for i, n in enumerate(torch.argmax(at[:, 8:], dim=1)):
                    indicators[i, n] = 1
                smiles = mol2smiles(reconstruct_from_generated(pos, element, indicators))
                if smiles is None:
                    raise MolReconsError()
                samples.append({"smiles": smiles, "n_atoms": int(pos.size(0)),
                                "fragmented": "." in smiles})
            except Exception as exc:
                samples.append({"smiles": None, "error": type(exc).__name__})

    out = {"pocket_pdb": args.pocket_pdb, "protein_atoms": n_protein_atoms, "n_steps": n_steps,
           "num_atom": args.num_atom, "device": args.device, "seed": args.seed,
           "num_samples": args.num_samples, "batch_size": args.batch_size,
           "seconds": round(time.time() - t0, 1),
           "peak_rss_gb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9, 2),
           "tried": len(samples), "built": sum(s["smiles"] is not None for s in samples),
           "samples": samples}
    with open(args.out_json, "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "samples"}))


if __name__ == "__main__":
    main()
'''

GEN_DIR = OUT / "generated"
DRIVER = OUT / "pmdm_sample.py"


def _write_driver() -> Path:
    """Put the driver on disk next to its outputs, so a failed run can be re-run by hand."""
    DRIVER.parent.mkdir(parents=True, exist_ok=True)
    if not DRIVER.exists() or DRIVER.read_text() != _PMDM_DRIVER:
        DRIVER.write_text(_PMDM_DRIVER)
    return DRIVER


def generate_pmdm(
    uniprot_id: str,
    pocket_id: str,
    structure_path: str | os.PathLike,
    residues,
    *,
    n: int = 5,
    seed: int = 0,
    num_atom: int = GEN_ATOMS,
    batch_size: int = GEN_BATCH,
    n_steps: int = GEN_STEPS,
    shell: float = POCKET_SHELL,
    max_residues: int = POCKET_MAX_RESIDUES,
    device: str = "cpu",
    force: bool = False,
    verbose: bool = True,
) -> dict:
    """Generate molecules **for this pocket** with PMDM, and cache the result as one JSON file.

    A diffusion model, in one sentence: it starts from a cloud of random atoms and takes a thousand
    small denoising steps, each one conditioned on the pocket's atoms, until the cloud is a molecule
    sitting in that pocket. Generated, not retrieved: the molecule is not in any catalogue.

    The file in ``data/molecules/generated/`` *is* the cache -- a pocket that has one is skipped, so
    re-running a notebook costs nothing and the measured times stay the times of the real run.
    """
    GEN_DIR.mkdir(parents=True, exist_ok=True)
    want = int(math.ceil(n * OVERSAMPLE / batch_size)) * batch_size
    steps = n_steps or 1000
    tag = f"{uniprot_id}_{pocket_id}_n{want}_a{num_atom}_t{steps}_s{seed}"
    out_json = GEN_DIR / f"{tag}.json"
    if out_json.exists() and not force:
        payload = json.loads(out_json.read_text())
        payload["status"] = "已有"
        return payload

    missing = [p for p in (PMDM_PYTHON, PMDM_REPO, PMDM_CKPT) if not p.exists()]
    if missing:
        return {"status": f"PMDM 不全: {[str(p) for p in missing]}", "samples": []}

    pocket_pdb = write_pocket_pdb(
        structure_path,
        residues,
        OUT / "pockets" / f"{uniprot_id}_{pocket_id}.pdb",
        shell=shell,
        max_residues=max_residues,
    )
    cmd = [
        str(PMDM_PYTHON), "-I", str(_write_driver()),
        "--repo", str(PMDM_REPO), "--ckpt", str(PMDM_CKPT),
        "--pocket_pdb", pocket_pdb["path"], "--out_json", str(out_json),
        "--num_samples", str(want), "--batch_size", str(min(batch_size, want)),
        "--num_atom", str(num_atom), "--n_steps", str(n_steps),
        "--device", device, "--seed", str(seed),
    ]  # fmt: skip
    if verbose:
        print(
            f"PMDM 生成 {uniprot_id} {pocket_id}：口袋 {pocket_pdb['n_residues']} 残基 / "
            f"{pocket_pdb['n_atoms']} 原子，要 {want} 个样本 …",
            flush=True,
        )
    t0 = time.time()
    run = subprocess.run(cmd, capture_output=True, text=True, cwd=str(ROOT), timeout=7200)
    wall = round(time.time() - t0, 1)
    if not out_json.exists():
        tail = (run.stderr or run.stdout).strip().splitlines()[-3:]
        return {"status": f"PMDM 失败（{wall}s）: {' | '.join(tail)[:300]}", "samples": [], "wall": wall}
    payload = json.loads(out_json.read_text())
    payload.update(status="ok", wall=wall, pocket=pocket_pdb)
    if verbose:
        print(
            f"   {payload['built']}/{payload['tried']} 个重建出分子，{payload['seconds']}s，"
            f"进程峰值 {payload['peak_rss_gb']} GB",
            flush=True,
        )
    return payload


def generation_report(payloads: dict[tuple[str, str], dict]) -> pd.DataFrame:
    """The measured cost and yield of every generation run, for the notebook's timing table."""
    rows = []
    for (uniprot_id, pocket_id), p in payloads.items():
        samples = p.get("samples", [])
        built = [s for s in samples if s.get("smiles")]
        rows.append(
            {
                "uniprot_id": uniprot_id,
                "pocket_id": pocket_id,
                "状态": p.get("status", ""),
                "口袋原子": p.get("protein_atoms"),
                "采样数": p.get("tried"),
                "重建出分子": len(built),
                "其中带 . 的": sum(bool(s.get("fragmented")) for s in built),
                "扩散步数": p.get("n_steps"),
                "秒": p.get("seconds"),
                "进程峰值GB": p.get("peak_rss_gb"),
            }
        )
    return pd.DataFrame(rows)


# --- 5. the fallback: a public library, screened by docking --------------------------------------

LIBRARY = OUT / "library.parquet"


def _pubchem(url: str, *, timeout: int = 120) -> str:
    request = urllib.request.Request(url, headers={"User-Agent": "qafi-ml-platform (stage 3)"})
    with urllib.request.urlopen(request, timeout=timeout) as fh:
        return fh.read().decode()


def marketed_drugs(names) -> pd.DataFrame:
    """SMILES of named drugs, asked of PubChem now -- no SMILES in this repo is written from memory.

    PubChem renamed this property: ``CanonicalSMILES`` is gone, the field is ``SMILES``. Checked
    against the live service rather than remembered, which is the point of fetching it at all.
    """
    rows = []
    for name in names:
        try:
            text = _pubchem(f"{PUBCHEM}/compound/name/{urllib.parse.quote(str(name))}/property/SMILES/TXT")
            smiles = text.strip().splitlines()[0].strip()
            rows.append({"name": name, "smiles": smiles, "status": "ok"})
        except Exception as exc:  # noqa: BLE001 -- a name PubChem does not know is an answer
            rows.append({"name": name, "smiles": None, "status": f"{type(exc).__name__}: {exc}"})
    return pd.DataFrame(rows)


def drug_library(*, n: int = 300, seed: int = 0, cache: Path = LIBRARY, force: bool = False) -> pd.DataFrame:
    """A public small-molecule library: the DrugBank-sourced compounds in PubChem, ``n`` of them.

    Two requests, both to PubChem and both checked live: the CIDs that DrugBank contributed
    (``substance/sourceall/DrugBank/cids``), then those CIDs' SMILES. This is the library the
    screening fallback searches; it is drug-like on purpose, because a fallback that screens random
    chemistry would make the comparison with the generative model meaningless.
    """
    if cache.exists() and not force:
        got = pd.read_parquet(cache)
        if len(got) >= n:
            return got.head(n)
    listing = _pubchem(f"{PUBCHEM}/substance/sourceall/DrugBank/cids/TXT?cids_type=standardized")
    cids = [int(c) for c in listing.split()]
    rng = np.random.default_rng(seed)
    pick = sorted(rng.choice(np.asarray(cids), size=min(n * 2, len(cids)), replace=False).tolist())
    rows = []
    for start in range(0, len(pick), 100):
        chunk = pick[start : start + 100]
        body = "cid=" + ",".join(str(c) for c in chunk)
        request = urllib.request.Request(
            f"{PUBCHEM}/compound/cid/property/SMILES,MolecularWeight,Title/CSV",
            data=body.encode(),
            headers={
                "User-Agent": "qafi-ml-platform (stage 3)",
                "Content-Type": "application/x-www-form-urlencoded",
            },
        )
        with urllib.request.urlopen(request, timeout=180) as fh:
            rows.append(pd.read_csv(fh))
        time.sleep(0.25)  # PubChem asks for no more than five requests a second
    names = {"SMILES": "smiles", "CID": "cid", "Title": "name"}
    out = pd.concat(rows, ignore_index=True).rename(columns=names)
    out = out.dropna(subset=["smiles"]).drop_duplicates("smiles").reset_index(drop=True)
    out["source"] = "pubchem/DrugBank"
    cache.parent.mkdir(parents=True, exist_ok=True)
    out.to_parquet(cache, index=False)
    return out.head(n)


# --- 6. the stage ---------------------------------------------------------------------------------

DOCK_CACHE = OUT / "dock_cache.parquet"


def _dock_cached(frame: pd.DataFrame | None = None) -> pd.DataFrame:
    """Every (pocket, molecule) that has been docked, so a re-run is a join and not an hour."""
    columns = {
        "uniprot_id": "str",
        "pocket_id": "str",
        "smiles": "str",
        "dock_score": "float64",
        "seconds": "float64",
        "status": "str",
    }
    if frame is not None:
        frame = frame[list(columns)].copy()
        if DOCK_CACHE.exists():
            frame = pd.concat([pd.read_parquet(DOCK_CACHE), frame], ignore_index=True)
        frame = frame.drop_duplicates(["uniprot_id", "pocket_id", "smiles"], keep="last")
        DOCK_CACHE.parent.mkdir(parents=True, exist_ok=True)
        frame.to_parquet(DOCK_CACHE, index=False)
        return frame
    if DOCK_CACHE.exists():
        return pd.read_parquet(DOCK_CACHE)
    return pd.DataFrame({c: pd.Series([], dtype=t) for c, t in columns.items()})


def candidates_for_pocket(
    row,
    *,
    n: int,
    seed: int,
    source: str,
    library: pd.DataFrame | None,
    gen_kwargs: dict,
    verbose: bool,
) -> tuple[pd.DataFrame, dict]:
    """The molecules to try against one pocket, before docking: generated, or taken from a library."""
    if source == "pmdm":
        payload = generate_pmdm(
            row.uniprot_id, row.pocket_id, row.structure_path, row.pocket_residues,
            n=n, seed=seed, verbose=verbose, **gen_kwargs,
        )  # fmt: skip
        got = []
        for i, s in enumerate(payload.get("samples", [])):
            if not s.get("smiles"):
                continue
            kept = largest_fragment(s["smiles"])
            if kept is None:
                continue
            got.append(
                {
                    "smiles": kept,
                    "raw_smiles": s["smiles"],
                    "fragmented": bool(s.get("fragmented")),
                    "tag": f"g{i + 1}",
                }
            )
        columns = ["smiles", "raw_smiles", "fragmented", "tag"]
        frame = pd.DataFrame(got).drop_duplicates("smiles") if got else pd.DataFrame(columns=columns)
        return frame, payload
    if library is None or not len(library):
        return pd.DataFrame(columns=["smiles", "tag"]), {"status": "没有库"}
    frame = library.reset_index(drop=True).assign(tag=lambda d: [f"l{i + 1}" for i in range(len(d))])
    return frame[["smiles", "tag"]], {"status": f"库里 {len(frame)} 个分子"}


def design_molecules(
    pockets_df: pd.DataFrame,
    *,
    n_per_pocket: int = 2,
    seed: int = 0,
    source: str = "pmdm",
    library: pd.DataFrame | None = None,
    dock_molecules: bool = True,
    exhaustiveness: int = EXHAUSTIVENESS,
    gen_kwargs: dict | None = None,
    verbose: bool = True,
) -> pd.DataFrame:
    """pocket -> candidate molecules, each docked and profiled. The real stage, not a stub.

    Per pocket: generate (``source="pmdm"``) or take a public library (``source="library"``),
    dock every candidate into a box computed from that pocket's residues, compute QED / SA score /
    logP / Lipinski from the molecule itself, and keep the ``n_per_pocket`` best by docking score.

    A row only exists if every number on it is real, which costs rows: a molecule RDKit cannot read,
    one Vina scores at or above 0 kcal/mol, or one whose logP falls outside the contract's range is
    dropped rather than patched. ``design_report`` says how many went where.

    ``degrader`` pockets are still designed against as inhibitors, with a warning: one SMILES column
    cannot express a two-ended molecule (see this module's docstring).
    """
    pockets = POCKETS.validate(pockets_df)
    report, rows, docked_now = [], [], []
    gen_kwargs = dict(gen_kwargs or {})

    if len(pockets) and source == "library" and library is None:
        library = drug_library()

    degraders = pockets["modality"].eq("degrader").sum()
    if degraders and verbose:
        warnings.warn(
            f"{degraders} 个口袋 ② 判的是 degrader，③ 仍然只能当抑制剂设计（smiles 一列描述不了双功能分子）",
            stacklevel=2,
        )

    cache = _dock_cached()
    for row in pockets.itertuples(index=False):
        note = {"uniprot_id": row.uniprot_id, "pocket_id": row.pocket_id, "modality": row.modality}
        path = str(row.structure_path or "")
        if path in ("", "None", "nan", "<NA>") or not Path(path).exists():
            note["status"] = "没有结构文件"
            report.append(note)
            continue
        try:
            box = pocket_box(row.structure_path, row.pocket_residues)
        except ValueError as exc:
            note["status"] = f"口袋残基不在结构里: {exc}"
            report.append(note)
            continue
        note["盒子"] = "×".join(f"{v:.0f}" for v in box["size"])

        found, payload = candidates_for_pocket(
            row,
            n=n_per_pocket,
            seed=seed,
            source=source,
            library=library,
            gen_kwargs=gen_kwargs,
            verbose=verbose,
        )
        note["来源状态"] = payload.get("status", "")
        note["候选分子"] = len(found)
        if not len(found):
            note["status"] = "没有候选分子"
            report.append(note)
            continue

        receptor = (
            receptor_pdbqt(row.structure_path) if dock_molecules else {"path": None, "status": "未对接"}
        )
        if dock_molecules and receptor["path"] is None:
            note["status"] = receptor["status"]
            report.append(note)
            continue

        scored = []
        out_of_range = 0
        for cand in found.itertuples(index=False):
            d = descriptors(cand.smiles)
            if d is None:
                continue
            # the contract's own ranges, checked here so a bad molecule is a dropped row and not a
            # validation error three lines later
            if not (-10 <= d["logp"] <= 10 and 1 <= d["sa_score"] <= 10 and 0 <= d["qed"] <= 1):
                out_of_range += 1
                continue
            if not dock_molecules:
                score, status, seconds = 0.0, "未对接", 0.0
            else:
                hit = cache[
                    (cache.uniprot_id == row.uniprot_id)
                    & (cache.pocket_id == row.pocket_id)
                    & (cache.smiles == d["smiles"])
                ]
                if len(hit):
                    score, status, seconds = hit.dock_score.iloc[0], "缓存", 0.0
                else:
                    got = dock(d["smiles"], receptor["path"], box, seed=seed, exhaustiveness=exhaustiveness)
                    score, status, seconds = got["dock_score"], got["status"], got["seconds"]
                    docked_now.append(
                        {
                            "uniprot_id": row.uniprot_id,
                            "pocket_id": row.pocket_id,
                            "smiles": d["smiles"],
                            "dock_score": score if score is not None else np.nan,
                            "seconds": seconds,
                            "status": status,
                        }
                    )
                if score is None or not np.isfinite(score):
                    continue
                if score > 0:  # the contract says dock_score <= 0, and a positive score is a clash
                    continue
            scored.append({**d, "dock_score": float(score), "tag": cand.tag, "dock_seconds": seconds})

        note["过了 RDKit + 对接"] = len(scored)
        note["指标超契约范围"] = out_of_range
        if not scored:
            note["status"] = "候选分子全部没过"
            report.append(note)
            continue

        frame = pd.DataFrame(scored).sort_values("dock_score", kind="stable").head(n_per_pocket)
        for i, mol in enumerate(frame.itertuples(index=False), start=1):
            rows.append(
                {
                    "uniprot_id": row.uniprot_id,
                    "pocket_id": row.pocket_id,
                    "molecule_id": f"{row.uniprot_id}-{row.pocket_id}-{'g' if source == 'pmdm' else 'l'}{i}",
                    "smiles": mol.smiles,
                    "dock_score": round(float(mol.dock_score), 3),
                    "qed": mol.qed,
                    "sa_score": mol.sa_score,
                    "logp": mol.logp,
                    "lipinski_pass": bool(mol.lipinski_pass),
                }
            )
        note["status"] = "ok"
        note["留下"] = len(frame)
        note["最好的对接分"] = float(frame.dock_score.min())
        report.append(note)

    if docked_now:
        _dock_cached(pd.DataFrame(docked_now))

    out = MOLECULES.empty() if not rows else MOLECULES.validate(pd.DataFrame(rows))
    # the report cannot live in ``attrs``: pandas writes attrs into the parquet metadata as JSON, and
    # a DataFrame there makes ``to_parquet`` fail. So attrs carries a key and the frame stays here.
    token = f"{source}-{len(rows)}-{time.time():.6f}"
    REPORTS[token] = pd.DataFrame(report)
    out.attrs["report_id"] = token
    out.attrs["source"] = source
    return out


REPORTS: dict[str, pd.DataFrame] = {}
"""The per-pocket log of every ``design_molecules`` call in this process, by ``attrs['report_id']``."""


def design_report(molecules_df: pd.DataFrame) -> pd.DataFrame:
    """The per-pocket log of the ``design_molecules`` call that produced this table."""
    return REPORTS.get(molecules_df.attrs.get("report_id", ""), pd.DataFrame())
