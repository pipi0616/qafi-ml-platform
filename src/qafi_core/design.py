"""The design loop (chapter 15d): the generator proposes, the two energies decide what it may touch.

Chapter 15c measured which ranking finds the positions a redesign must leave alone. This packages that
answer into something runnable: given a protein's site map and a budget, it produces the fixed-position
file ProteinMPNN reads, and records what was decided and why.

The order of events matters and is fixed here so a campaign cannot be assembled a different way by
accident:

  1. ``screen`` -- refuse targets outside the benign scope before anything is computed.
  2. ``rank_positions`` -- order positions by a stated criterion, highest cost first.
  3. ``fixed_positions`` -- take the budget off the top; those are the ones the generator may not change.
  4. ``to_proteinmpnn`` -- write that set in the format ``--fixed_positions_jsonl`` expects.
  5. ``provenance`` -- the record that travels with every candidate.

Then, once the generator has written sequences (chapter 15f):

  6. ``substitutions`` -- read a design back as the list of changes it made to the wild type.
  7. ``AGGREGATIONS`` / ``score_design`` -- turn those changes' energies into one number per design.

Nothing here calls ProteinMPNN or the energy model; both are passed in by the caller, so the loop can be
tested without a GPU and reused from a notebook or a Nextflow task alike.
"""

from __future__ import annotations

import hashlib
import json
from datetime import UTC, datetime
from pathlib import Path

import pandas as pd

# How a position may be ordered. "func" is 15c's answer; the others are what the literature uses and
# what 15c compared against, kept so a campaign can be re-run with the baseline ranking on purpose.
CRITERIA = {
    "func": "func_cost",  # our functional energy (15c: beats conservation, p = 6.3e-11)
    "fold": "fold_cost",  # our folding energy
    "both": None,  # fold_cost + func_cost, computed
}

# Design is refused outside this scope. The gate is deliberately a allow-list of intents rather than a
# block-list of targets: a campaign states what it is for, and anything unstated does not run.
ALLOWED_INTENTS = frozenset(
    {
        "stability_engineering",  # make a therapeutic or industrial enzyme more robust
        "expression_improvement",  # make it easier to produce
        "benchmark",  # reproduce a published comparison
    }
)

# Rule B, from 15a: a span AlphaFold is not confident about has no structure for an inverse-folding model
# to read, so designing it produces low-complexity sequence rather than a design. 15a set the floor and
# applied it to the assays it scored; 15d then designed a whole 560-residue chain of median pLDDT 47 and
# got a 12-histidine run out of it, which is why the rule is enforced here instead of only documented.
PLDDT_FLOOR = 70.0


class RefusedError(RuntimeError):
    """Raised when a campaign is outside the scope this module will design for."""


def screen(intent: str, note: str = "") -> dict:
    """Check a campaign's stated intent before any computation; raise unless it is in scope.

    Returns the record to attach to the campaign. ``note`` is free text for the audit trail.
    """
    if intent not in ALLOWED_INTENTS:
        raise RefusedError(
            f"intent {intent!r} is not in the allowed scope {sorted(ALLOWED_INTENTS)}; "
            "this module designs for benign protein engineering only"
        )
    return {"intent": intent, "note": note, "screened_at": datetime.now(UTC).isoformat()}


def screen_span(plddt, floor: float = PLDDT_FLOOR) -> dict:
    """Rule B: refuse a span AlphaFold has no confidence in, before anything is generated.

    ``plddt`` is one value per position of the span being designed. The median is the statistic 15a
    chose, so a short confident stretch cannot carry a long disordered one.

    Returns the record to attach to the campaign; raises ``RefusedError`` below the floor.
    """
    import numpy as np

    values = np.asarray(plddt, dtype=float)
    if values.size == 0:
        raise RefusedError("the span has no positions, so there is nothing to design")
    median = float(np.median(values))
    if median < floor:
        raise RefusedError(
            f"the span's median pLDDT is {median:.1f}, below the floor of {floor:.0f}; "
            "AlphaFold has no confident structure here, so inverse folding would write "
            "low-complexity sequence rather than a design (15a rule B)"
        )
    return {
        "n_positions": int(values.size),
        "median_plddt": round(median, 1),
        "floor": floor,
        "share_below_floor": round(float((values < floor).mean()), 3),
    }


def confident_spans(positions, plddt, floor: float = PLDDT_FLOOR, minimum: int = 20):
    """The runs of consecutive positions at or above the floor, longest first.

    What to design when a protein is mostly disordered: 15d's target has 560 positions and exactly one
    domain worth designing. ``minimum`` drops runs too short to be a fold.
    """
    import numpy as np

    positions = np.asarray(positions)
    good = np.asarray(plddt, dtype=float) >= floor
    spans, start = [], None
    for i, ok in enumerate([*good, False]):
        if ok and start is None:
            start = i
        elif not ok and start is not None:
            if i - start >= minimum:
                spans.append((int(positions[start]), int(positions[i - 1]), i - start))
            start = None
    return sorted(spans, key=lambda s: -s[2])


def rank_positions(sites: pd.DataFrame, by: str = "func") -> pd.DataFrame:
    """Order a protein's positions, the ones a redesign should protect first.

    ``sites`` is the site map of one protein: position, fold_cost, func_cost. The energies are positive
    when favourable, so a costly position has a low value and is ranked first by negating it.
    """
    if by not in CRITERIA:
        raise ValueError(f"unknown criterion {by!r}; use one of {sorted(CRITERIA)}")
    if sites.position.duplicated().any():
        raise ValueError("sites has more than one row for a position; pass one protein's map")

    out = sites.copy()
    out["cost"] = -(out.fold_cost + out.func_cost) if by == "both" else -out[CRITERIA[by]]
    return out.sort_values("cost", ascending=False).reset_index(drop=True)


def fixed_positions(ranked: pd.DataFrame, budget: float) -> list[int]:
    """The positions the generator may not change: the top ``budget`` share of ``ranked``.

    ``budget`` is a share between 0 and 1. Sumida et al. 2024 needed 127 of 221 positions, a share of
    0.57, and had to find it per protein; it is a parameter here for the same reason.
    """
    if not 0 < budget <= 1:
        raise ValueError(f"budget must be a share in (0, 1], got {budget}")
    n = max(1, round(len(ranked) * budget))
    return sorted(int(p) for p in ranked.position.head(n))


def to_proteinmpnn(fixed: dict[str, list[int]], path: str | Path) -> Path:
    """Write ``--fixed_positions_jsonl``: one line, {pdb name: {chain: positions}}, positions 1-based.

    ProteinMPNN reads this file and leaves those residues at their wild-type identity.
    """
    path = Path(path)
    path.write_text(json.dumps(fixed) + "\n", encoding="utf-8")
    return path


def provenance(
    *,
    protein: str,
    criterion: str,
    budget: float,
    fixed: list[int],
    n_positions: int,
    screening: dict,
    generator: dict,
    model: dict,
) -> dict:
    """Everything needed to say where a candidate came from, including a hash of the fixed set.

    ``generator`` and ``model`` name the versions used -- a commit for ProteinMPNN, a run or release id
    for ours -- so two campaigns with the same inputs can be told apart from two that only look alike.
    """
    digest = hashlib.sha256(",".join(map(str, fixed)).encode()).hexdigest()[:16]
    return {
        "protein": protein,
        "criterion": criterion,
        "budget": budget,
        "n_fixed": len(fixed),
        "n_positions": n_positions,
        "fixed_sha256": digest,
        "screening": screening,
        "generator": generator,
        "model": model,
        "created_at": datetime.now(UTC).isoformat(),
    }


def campaign(
    sites: pd.DataFrame,
    *,
    protein: str,
    plddt,
    chain: str = "A",
    criterion: str = "func",
    budget: float = 0.5,
    intent: str = "stability_engineering",
    note: str = "",
    also_fixed: list[int] | None = None,
    generator: dict | None = None,
    model: dict | None = None,
    out_dir: str | Path = ".",
) -> dict:
    """Screen, rank, pick the fixed set, write ProteinMPNN's input, and return the provenance record.

    ``plddt`` is required and holds one value per row of ``sites``: rule B is a gate, and a gate that a
    caller can forget to pass is documentation. 15d designed a median-pLDDT-47 chain precisely because
    the rule lived in a notebook rather than here.

    ``also_fixed`` are positions held for a reason other than the ranking -- in practice the residues
    outside the span being designed. They have to be in the file ProteinMPNN reads, because its
    fixed-position list is the only thing stopping it from rewriting them, and in the hash, because two
    campaigns that design different spans of one protein are not the same campaign.
    """
    screening = screen(intent, note)
    if len(plddt) != len(sites):
        raise ValueError(f"plddt has {len(plddt)} values for {len(sites)} positions")
    screening["span"] = screen_span(plddt)
    ranked = rank_positions(sites, criterion)
    by_ranking = fixed_positions(ranked, budget)
    outside = sorted(int(p) for p in (also_fixed or []))
    if set(outside) & set(ranked.position.astype(int)):
        raise ValueError("also_fixed overlaps the positions being ranked; it is for residues outside them")
    fixed = sorted(set(by_ranking) | set(outside))
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    path = to_proteinmpnn({protein: {chain: fixed}}, out_dir / f"{protein}_fixed.jsonl")
    record = provenance(
        protein=protein,
        criterion=criterion,
        budget=budget,
        fixed=fixed,
        n_positions=len(ranked),
        screening=screening,
        generator=generator or {},
        model=model or {},
    )
    record["n_fixed_by_ranking"] = len(by_ranking)
    record["n_fixed_outside_span"] = len(outside)
    record["n_designable"] = len(ranked) - len(by_ranking)
    record["fixed_positions_jsonl"] = str(path)
    (out_dir / f"{protein}_provenance.json").write_text(
        json.dumps(record, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return record


def substitutions(wild_type: str, design: str, *, protein: str = "") -> pd.DataFrame:
    """The changes a design made, one row per position where it differs from the wild type.

    ProteinMPNN returns a whole sequence, but the two energies score substitutions, so a design has to be
    read back as a list of them. Positions are 1-based to match the fixed-position file and the site map.

    Both sequences must be the same length: the generator rewrites residue identities on a fixed backbone
    and never inserts or deletes, so a length mismatch means the design does not belong to this protein
    and is refused rather than aligned.
    """
    if len(wild_type) != len(design):
        raise ValueError(
            f"design is {len(design)} residues and the wild type is {len(wild_type)}; "
            "inverse folding does not change length, so these are not the same protein"
        )
    changed = [(i + 1, w, d) for i, (w, d) in enumerate(zip(wild_type, design, strict=True)) if w != d]
    out = pd.DataFrame(changed, columns=["position", "wt_aa", "mut_aa"])
    if protein:
        out.insert(0, "protein", protein)
    return out


# How a design's many substitution energies become one number. The energies are positive when
# favourable, so every rule below is "higher is better" and a design's score can be compared with
# another design's *of the same protein*.
#
# ``sum`` is listed first and is the one not to trust. Chapter 15 measured that adding just two
# substitutions' energies already overshoots the measurement by +0.89 kcal/mol, because the assay's
# range compresses rather than because of epistasis; across 250 changes the total is not an energy any
# more. It stays in the table because the chapter's point is that the choice of rule has to be argued,
# and dropping the obvious rule would hide the argument.
AGGREGATIONS: dict[str, str] = {
    "sum": "相加——已知在 k=2 上就系统性偏离实测，在 k=250 上不是能量",
    "mean": "每个改动的平均代价，和设计改了多少个位置无关",
    "median": "中位数，不被少数极端改动带走",
    "worst": "最贵的那一个改动",
    "worst_5": "最贵的 5 个改动的平均",
}


def score_design(energies, how: str = "mean") -> float:
    """One number for a design, from its substitutions' energies under one rule in ``AGGREGATIONS``.

    ``energies`` is one design's per-substitution values for one energy (folding or functional). The
    result ranks designs of the same protein; it is not a prediction of that design's ΔΔG, because the
    additivity needed for that was tested in chapter 15 and failed at two substitutions already.
    """
    import numpy as np

    if how not in AGGREGATIONS:
        raise ValueError(f"unknown aggregation {how!r}; use one of {sorted(AGGREGATIONS)}")
    values = np.asarray(energies, dtype=float)
    if values.size == 0:
        raise ValueError("a design with no substitutions has no score")
    if how == "sum":
        return float(values.sum())
    if how == "mean":
        return float(values.mean())
    if how == "median":
        return float(np.median(values))
    if how == "worst":
        return float(values.min())
    return float(np.sort(values)[: min(5, values.size)].mean())


def winners(changes: pd.DataFrame, column: str, tolerance: float = 1e-9) -> dict[str, list[int]]:
    """Which design each aggregation rule prefers, from the unrounded scores, ties kept as ties.

    ``changes`` is every design's substitutions with their energies and a ``design`` column.

    Why this is not a one-liner at the call site: 15f took the maximum of a table it had rounded to three
    decimals for display, and two designs whose medians were 0.0441 and 0.043772 both printed 0.044, so
    ``idxmax`` picked whichever row came first. That reported three disagreeing rules where there were
    two. Comparing unrounded scores and naming a tie a tie is the fix.
    """
    import numpy as np

    out = {}
    for how in AGGREGATIONS:
        scores = {int(n): score_design(g[column], how) for n, g in changes.groupby("design")}
        top = max(scores.values())
        out[how] = sorted(n for n, v in scores.items() if np.isclose(v, top, rtol=0, atol=tolerance))
    return out


def changes_on_protected(subs: pd.DataFrame, ranked: pd.DataFrame, share: float = 0.1) -> int:
    """How many of a design's changes landed on the positions 15c says matter most.

    This is the one design-level readout that needs no aggregation rule: it counts, rather than adding
    energies, so chapter 15's additivity failure does not touch it. ``ranked`` is ``rank_positions``'s
    output for the same protein and ``share`` the top fraction treated as costly.
    """
    if not 0 < share <= 1:
        raise ValueError(f"share must be in (0, 1], got {share}")
    n = max(1, round(len(ranked) * share))
    costly = set(int(p) for p in ranked.position.head(n))
    return int(subs.position.isin(costly).sum())
