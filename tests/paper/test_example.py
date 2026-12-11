"""The worked example has to produce what it says it produces.

A journal that asks for sample input and output with deposited code is asking for something a reader can
run, and an example nobody runs is the first thing in a repository to stop working. This runs it: the
stored inputs for KRAS through the published weights, compared with the expected output beside them.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).parents[2]
KRAS = ROOT / "examples" / "kras"


def test_the_example_reproduces_its_expected_output(tmp_path):
    out = tmp_path / "two_energies.csv"
    run = subprocess.run(
        [
            sys.executable, str(ROOT / "examples" / "score_protein.py"),
            "--residues", str(KRAS / "residues.csv"),
            "--language-model", str(KRAS / "language_model.npz"),
            "--out", str(out),
        ],
        capture_output=True, text=True, cwd=ROOT,
    )  # fmt: skip
    assert run.returncode == 0, run.stdout + run.stderr
    assert "matches expected_two_energies.csv" in run.stdout, run.stdout
    scored, expected = pd.read_csv(out), pd.read_csv(KRAS / "expected_two_energies.csv")
    assert list(scored.columns) == list(expected.columns) and len(scored) == len(expected) == 189 * 19
    worst = np.abs(
        scored[["ddg_fold", "ddg_func"]].to_numpy() - expected[["ddg_fold", "ddg_func"]].to_numpy()
    ).max()
    assert worst < 1e-3


def test_the_expected_output_is_the_paper_s_own_kras(tmp_path):
    """The example's numbers are not a second set: they are the ones the manuscript's KRAS results use.

    Skipped where the paper's artefacts are not on disk, which is any clone of the main branch.
    """
    table = ROOT / "data" / "mavedb_paired" / "kras_predictions_9.parquet"
    if not table.exists():
        import pytest

        pytest.skip("the paper's artefacts are in the archived release, not on this branch")
    paper = pd.read_parquet(table)[["position", "wt_aa", "mut_aa", "predicted_fold", "predicted_func"]]
    paper = paper.drop_duplicates(["position", "wt_aa", "mut_aa"])
    both = pd.read_csv(KRAS / "expected_two_energies.csv").merge(paper, on=["position", "wt_aa", "mut_aa"])
    assert len(both) > 3000
    assert np.abs(both.ddg_fold - both.predicted_fold).max() < 1e-3
    assert np.abs(both.ddg_func - both.predicted_func).max() < 1e-3
