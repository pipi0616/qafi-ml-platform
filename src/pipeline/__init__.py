"""A drug-discovery pipeline in three stages, as a skeleton: contracts first, stubs behind them.

    ① targets.score_targets      proteins -> which ones are worth attacking
    ② pockets.find_pockets       a target  -> where to bind + inhibitor or degrader
    ③ molecules.design_molecules a pocket  -> candidate molecules, docked and profiled

    run.run_pipeline             all three, joined into one product table

All three stages are real: ① chapter 03, ② chapter 04, ③ chapter 05 (RDKit + AutoDock Vina + PMDM).
What has been real from the start is ``contracts``, which fixes every stage boundary, and ``run``,
which wires them together: filling in a stage changed nothing but that stage, because its output
table did not change. ``STAGES`` below carries each stage's current status.
"""

from . import contracts, molecules, pockets, run, targets
from .contracts import DESIGNS, MODALITIES, MOLECULES, POCKETS, PROTEINS, TARGETS, contracts_table
from .molecules import design_molecules
from .pockets import find_pockets
from .run import PipelineResult, attach_structures, final_table, run_pipeline
from .targets import score_targets, select_targets

__all__ = [
    "DESIGNS",
    "MODALITIES",
    "MOLECULES",
    "POCKETS",
    "PROTEINS",
    "TARGETS",
    "PipelineResult",
    "attach_structures",
    "contracts",
    "contracts_table",
    "design_molecules",
    "final_table",
    "find_pockets",
    "molecules",
    "pockets",
    "run",
    "run_pipeline",
    "score_targets",
    "select_targets",
    "targets",
]

STAGES = {
    "① targets": targets,
    "② pockets": pockets,
    "③ molecules": molecules,
}
"""The three stages, for a status report: each module carries ``STATUS``."""
