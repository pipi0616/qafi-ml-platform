"""The archive has to hold what the availability statement says it holds.

The list of archived files is measured by ``paper/artefacts.py``, which traces what a build opens and
leaves out public inputs. Two things went wrong with it once, and each is held here. The rule for what
counts as a public input was a whole directory, half of which was this repository's own output, so six
files a figure opens were in no archive. And the script behind one figure re-read an annotation file
that has no versions on every run, while the statement said the archive fixed it.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).parents[2]
sys.path.insert(0, str(ROOT / "paper"))

import artefacts  # noqa: E402


def listed() -> list[str]:
    return (ROOT / "paper" / "artefacts.txt").read_text().split()


def test_what_the_pipeline_computed_is_archived_and_the_deposit_is_not():
    ours = "data/dms/results/abundance/fitness/psd95_pdz3_abundance/fitness_doubles.txt"
    deposited = "data/dms/GSE184042_fitness_PSD95-PDZ3_Abundance_supp.txt.gz"
    assert not ours.startswith(artefacts.INPUTS)
    assert deposited.startswith(artefacts.INPUTS)
    assert ours in listed() and deposited not in listed()


def test_the_list_holds_no_public_input_and_nothing_the_build_writes():
    assert not [name for name in listed() if name.startswith(artefacts.INPUTS + artefacts.OUTPUTS)]


def test_the_manuscript_quotes_the_size_of_this_list():
    registry = json.loads((ROOT / "paper" / "results.json").read_text())
    assert registry["archive_files"]["value"] == len(listed())


def test_the_site_map_is_drawn_without_either_annotation_file(monkeypatch):
    """Drawing reads the stored tables; only the derivation may open Swiss-Prot or BioLiP.

    Skipped where the paper's artefacts are not on disk, which is any clone of the main branch.
    """
    if not (ROOT / "data" / "sites" / "enrichment_uniprot.parquet").exists():
        pytest.skip("the paper's artefacts are in the archived release, not on this branch")
    monkeypatch.chdir(ROOT)
    script = ROOT / "paper" / "figures" / "fig_site_map.py"
    spec = importlib.util.spec_from_file_location("fig_site_map", script)
    figure = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(figure)

    def refuse(*args, **kwargs):
        raise AssertionError("drawing the figure opened an annotation file")

    monkeypatch.setattr(figure.sites, "read_biolip", refuse)
    monkeypatch.setattr(figure.sites, "known_sites_from_flatfile", refuse)
    uniprot, biolip, pockets = figure.stored()
    assert {"proteins", "sites", "site_proteins", "in_map", "metal_in_map"} <= set(uniprot.attrs)
    assert {"proteins", "contacts", "agree", "tested", "p"} <= set(biolip.attrs)
    assert {"percentile", "p", "p_spatial", "listed in advance"} <= set(pockets.columns)
