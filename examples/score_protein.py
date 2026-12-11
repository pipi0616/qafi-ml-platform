"""Both energies for every substitution of one protein, from the published model.

With no arguments this scores KRAS from the files in ``examples/kras`` and writes
``examples/kras/two_energies.csv``, which should match ``expected_two_energies.csv`` beside it:

    uv run python examples/score_protein.py

It takes a few seconds and downloads nothing, because the three inputs are all in that folder:

* ``P01116.fasta`` -- the sequence;
* ``residues.csv`` -- one row per residue with the six structure features the model reads (pLDDT,
  relative solvent accessibility, contact counts within 8 and 12 angstroms, half-sphere exposure up and
  down), computed from the protein's AlphaFold model;
* ``language_model.npz`` -- what ESM-2 650M returns for the sequence: the log-probability of each of
  the twenty amino acids at every position, and the last layer's vector for every residue.

For a protein of your own, give it the sequence and the AlphaFold model, and leave the language model
to be run here:

    uv run python examples/score_protein.py --sequence mine.fasta --structure AF-XXXX-F1-model_v4.pdb \\
        --out mine.csv

That computes the residue features from the structure file and runs ESM-2 650M at the revision the
paper pins, which is downloaded from Hugging Face the first time, about 2.6 GB.

The output has one row per substitution: the position, the wild-type and substituted residue, the
folding energy and the functional energy in kcal/mol (more negative is more damaging), and the language
model's own log-odds for comparison. The energies order substitutions within a protein; the Results
explain why their absolute scale needs a few measured variants before it is read as kcal/mol.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))
sys.path.insert(0, str(HERE.parent / "databricks" / "src"))

from qafi_core import energy, sites  # noqa: E402

FEATURES = ["position", "aa", "plddt", "rsa", "contacts_8", "contacts_12", "hse_up", "hse_down"]
OUTPUT = ["position", "wt_aa", "mut_aa", "ddg_fold", "ddg_func", "esm_delta"]


def read_fasta(path: Path) -> tuple[str, str]:
    lines = [line.strip() for line in path.read_text().splitlines() if line.strip()]
    if not lines or not lines[0].startswith(">"):
        raise SystemExit(f"{path} is not a FASTA file")
    return lines[0][1:].split()[0], "".join(lines[1:])


def residues_from_structure(path: Path, sequence: str) -> pd.DataFrame:
    """The structure features of every residue, from one AlphaFold model file."""
    from lakehouse import structure

    table, status = structure.protein_features([(1, path.read_text())], sequence)
    if status != "ok":
        raise SystemExit(f"{path}: {status}")
    return table[FEATURES]


def run_language_model(sequence: str) -> tuple[np.ndarray, np.ndarray]:
    """ESM-2 650M at the pinned revision: log-probabilities and residue vectors for one sequence."""
    from lakehouse import language_model

    network, tokenizer = language_model.load()
    return language_model.read_proteins([sequence], network, tokenizer, embeddings=True)[0]


def main() -> None:
    kras = HERE / "kras"
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--sequence", type=Path, default=kras / "P01116.fasta")
    parser.add_argument("--residues", type=Path, help="a table of residue features, instead of --structure")
    parser.add_argument("--structure", type=Path, help="an AlphaFold model file to compute them from")
    parser.add_argument("--language-model", type=Path, help="stored ESM-2 outputs, instead of running it")
    parser.add_argument("--weights", type=Path, default=HERE / "weights" / "two_energy_model.pt")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()

    name, sequence = read_fasta(args.sequence)
    default = args.sequence == kras / "P01116.fasta" and not args.structure and not args.residues
    if default:
        args.residues = kras / "residues.csv"
        args.language_model = args.language_model or kras / "language_model.npz"
        args.out = args.out or kras / "two_energies.csv"
    if args.out is None:
        raise SystemExit("say where to write the result with --out")

    if args.residues:
        residues = pd.read_csv(args.residues)
    elif args.structure:
        residues = residues_from_structure(args.structure, sequence)
    else:
        raise SystemExit("give either --residues or --structure")
    if len(residues) != len(sequence) or "".join(residues.aa) != sequence:
        raise SystemExit("the residue table does not describe this sequence, residue for residue")

    if args.language_model:
        stored = np.load(args.language_model)
        outputs = (stored["logprobs"], stored["vectors"])
    else:
        outputs = run_language_model(sequence)
    if len(outputs[0]) != len(sequence):
        raise SystemExit("the language-model outputs are for a sequence of another length")

    models = energy.load(args.weights)
    if not models:
        raise SystemExit(f"{args.weights} is missing or was trained under other settings")

    scored = sites.score(models, residues.assign(uniprot_id=name), {name: sequence}, lambda _: [outputs])
    scored[OUTPUT].round(4).to_csv(args.out, index=False)
    print(f"{name}: {len(sequence)} residues, {len(scored):,} substitutions scored by {len(models)} models")
    print(f"wrote {args.out}")

    expected = kras / "expected_two_energies.csv"
    if args.sequence == kras / "P01116.fasta" and args.weights == HERE / "weights" / "two_energy_model.pt":
        known = pd.read_csv(expected)
        columns = ["ddg_fold", "ddg_func"]
        worst = float(np.abs(scored[columns].to_numpy() - known[columns].to_numpy()).max())
        verdict = "matches" if worst < 1e-3 else "DIFFERS FROM"
        print(f"{verdict} {expected.name} (largest difference {worst:.1e} kcal/mol)")
        if worst >= 1e-3:
            raise SystemExit(1)


if __name__ == "__main__":
    main()
