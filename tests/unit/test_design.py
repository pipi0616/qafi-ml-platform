import json
from pathlib import Path

import pandas as pd
import pytest

from qafi_core import design


def sites(n=10):
    """A small site map: position 1 is the costliest on function, position 10 on folding."""
    return pd.DataFrame(
        {
            "position": range(1, n + 1),
            "func_cost": [-(n - i) * 0.5 for i in range(n)],  # position 1 most costly
            "fold_cost": [-i * 0.5 for i in range(n)],  # position n most costly
        }
    )


def test_a_campaign_outside_the_allowed_scope_is_refused_before_anything_runs():
    with pytest.raises(design.RefusedError, match="benign protein engineering"):
        design.screen("make_a_toxin")


def test_an_allowed_intent_returns_a_record_for_the_audit_trail():
    got = design.screen("stability_engineering", note="industrial xylanase")

    assert got["intent"] == "stability_engineering"
    assert got["note"] == "industrial xylanase"
    assert got["screened_at"].endswith("+00:00")


def test_the_criterion_decides_which_end_of_the_protein_is_protected():
    """func and fold disagree by construction here, so a swap of criterion has to change the answer."""
    by_func = design.fixed_positions(design.rank_positions(sites(), "func"), 0.3)
    by_fold = design.fixed_positions(design.rank_positions(sites(), "fold"), 0.3)

    assert by_func == [1, 2, 3]
    assert by_fold == [8, 9, 10]


def test_both_adds_the_two_energies_rather_than_picking_one():
    ranked = design.rank_positions(sites(), "both")

    # the two costs are mirror images, so every position has the same total and order is by position
    assert len(ranked) == 10
    assert ranked.cost.round(6).nunique() == 1


def test_an_unknown_criterion_is_refused():
    with pytest.raises(ValueError, match="unknown criterion"):
        design.rank_positions(sites(), "whatever")


def test_a_site_map_with_two_rows_for_one_position_is_refused():
    doubled = pd.concat([sites(3), sites(3)])
    with pytest.raises(ValueError, match="more than one row"):
        design.rank_positions(doubled, "func")


@pytest.mark.parametrize("budget", [0, -0.1, 1.5])
def test_a_budget_that_is_not_a_share_is_refused(budget):
    with pytest.raises(ValueError, match="share"):
        design.fixed_positions(design.rank_positions(sites(), "func"), budget)


def test_a_tiny_budget_still_protects_one_position():
    assert design.fixed_positions(design.rank_positions(sites(100), "func"), 0.001) == [1]


def test_the_written_file_is_what_proteinmpnn_reads(tmp_path):
    path = design.to_proteinmpnn({"4PN2": {"A": [3, 1, 2]}}, tmp_path / "fixed.jsonl")

    assert json.loads(path.read_text()) == {"4PN2": {"A": [3, 1, 2]}}


def confident(n=10):
    """A pLDDT profile that passes rule B, so a test can be about something else."""
    return [90.0] * n


def test_a_campaign_records_what_it_decided_and_writes_both_files(tmp_path):
    record = design.campaign(
        sites(20),
        protein="TEST",
        plddt=confident(20),
        criterion="func",
        budget=0.25,
        intent="stability_engineering",
        note="unit test",
        generator={"proteinmpnn": "8907e667"},
        model={"release": "2026-10-21"},
        out_dir=tmp_path,
    )

    assert record["n_fixed"] == 5 and record["n_positions"] == 20
    assert record["criterion"] == "func" and record["budget"] == 0.25
    assert record["generator"] == {"proteinmpnn": "8907e667"}
    assert record["screening"]["span"]["median_plddt"] == 90.0
    assert len(record["fixed_sha256"]) == 16
    assert json.loads(Path(record["fixed_positions_jsonl"]).read_text()) == {"TEST": {"A": [1, 2, 3, 4, 5]}}
    assert json.loads((tmp_path / "TEST_provenance.json").read_text())["protein"] == "TEST"


def test_two_campaigns_that_protect_different_sets_get_different_hashes(tmp_path):
    common = {"plddt": confident(20), "budget": 0.25, "out_dir": tmp_path}
    a = design.campaign(sites(20), protein="A", criterion="func", **common)
    b = design.campaign(sites(20), protein="B", criterion="fold", **common)

    assert a["fixed_sha256"] != b["fixed_sha256"]


def test_a_refused_campaign_writes_nothing(tmp_path):
    with pytest.raises(design.RefusedError):
        design.campaign(sites(), protein="X", plddt=confident(), intent="weaponise", out_dir=tmp_path)

    assert list(tmp_path.iterdir()) == []


# --- rule B as a gate rather than a note (15g) -----------------------------------------------------


def test_a_disordered_span_is_refused_even_when_the_intent_is_allowed():
    """15d's target: 560 positions, median pLDDT 47. The loop ran and produced a 12-histidine run."""
    with pytest.raises(design.RefusedError, match="median pLDDT"):
        design.screen_span([47.0] * 560)


def test_a_confident_span_passes_and_records_what_it_checked():
    got = design.screen_span([95.0, 80.0, 72.0, 60.0])

    assert got["median_plddt"] == 76.0
    assert got["n_positions"] == 4
    assert got["share_below_floor"] == 0.25


def test_a_short_confident_stretch_cannot_carry_a_long_disordered_one():
    """Why the median and not the mean: 20 confident positions among 540 disordered ones is not a fold."""
    with pytest.raises(design.RefusedError):
        design.screen_span([99.0] * 20 + [30.0] * 540)


def test_a_campaign_on_a_disordered_protein_is_refused_before_any_file_is_written(tmp_path):
    with pytest.raises(design.RefusedError, match="median pLDDT"):
        design.campaign(sites(10), protein="X", plddt=[47.0] * 10, out_dir=tmp_path)

    assert list(tmp_path.iterdir()) == []


def test_a_plddt_profile_of_the_wrong_length_is_a_programming_error_not_a_refusal():
    with pytest.raises(ValueError, match="plddt has 3 values for 10 positions"):
        design.campaign(sites(10), protein="X", plddt=[90.0] * 3)


def test_confident_spans_finds_the_one_domain_worth_designing():
    """O00257's shape: a 59-residue chromobox domain, a 20-residue tail, and 480 disordered positions."""
    plddt = [30.0] * 8 + [90.0] * 59 + [40.0] * 471 + [85.0] * 20 + [35.0] * 2
    spans = design.confident_spans(range(1, len(plddt) + 1), plddt)

    assert spans[0] == (9, 67, 59)
    assert spans[1] == (539, 558, 20)


def test_confident_spans_drops_runs_too_short_to_be_a_fold():
    plddt = [90.0] * 5 + [30.0] * 50
    assert design.confident_spans(range(1, 56), plddt, minimum=20) == []


# --- reading a design back and scoring it (15f) ----------------------------------------------------


def test_substitutions_lists_one_row_per_change_with_1_based_positions():
    got = design.substitutions("MKVA", "MRVG", protein="TEST")

    assert list(got.position) == [2, 4]
    assert list(got.wt_aa) == ["K", "A"] and list(got.mut_aa) == ["R", "G"]
    assert list(got.protein) == ["TEST", "TEST"]


def test_a_design_of_a_different_length_is_refused_rather_than_aligned():
    """Inverse folding keeps the backbone, so a length change means the wrong protein, not an indel."""
    with pytest.raises(ValueError, match="not the same protein"):
        design.substitutions("MKVA", "MKV")


def test_a_design_identical_to_the_wild_type_has_no_substitutions():
    assert design.substitutions("MKVA", "MKVA").empty


def test_each_aggregation_does_what_its_name_says():
    energies = [-1.0, -0.5, 0.0, 0.5]

    assert design.score_design(energies, "sum") == pytest.approx(-1.0)
    assert design.score_design(energies, "mean") == pytest.approx(-0.25)
    assert design.score_design(energies, "median") == pytest.approx(-0.25)
    assert design.score_design(energies, "worst") == pytest.approx(-1.0)
    assert design.score_design(energies, "worst_5") == pytest.approx(-0.25)  # fewer than 5: all of them


def test_an_unknown_aggregation_and_an_empty_design_are_both_refused():
    with pytest.raises(ValueError, match="unknown aggregation"):
        design.score_design([-1.0], "average")
    with pytest.raises(ValueError, match="no substitutions"):
        design.score_design([], "mean")


def test_summing_grows_with_the_count_of_near_zero_changes_while_the_mean_does_not():
    """15f's finding, pinned: ``sum`` turns many near-zero energies into a large, meaningless total.

    A design that rewrites a disordered region collects hundreds of energies close to zero, because
    there is no fold to destabilise there. Adding them produced +7.4 kcal/mol on chapter 15d's design
    while the seven changes inside the folded part summed to -0.55. Any future change that makes
    ``sum`` look like a design-level prediction has to break this test first.
    """
    few, many = [0.03] * 7, [0.03] * 250

    assert design.score_design(many, "sum") > 20 * design.score_design(few, "sum")
    assert design.score_design(many, "mean") == pytest.approx(design.score_design(few, "mean"))


def test_changes_on_protected_counts_only_the_changes_landing_on_the_costliest_positions():
    ranked = design.rank_positions(sites(10), "func")  # position 1 is costliest, 10 the least
    subs = pd.DataFrame({"position": [1, 2, 9, 10], "wt_aa": list("AAAA"), "mut_aa": list("GGGG")})

    assert design.changes_on_protected(subs, ranked, share=0.1) == 1  # only position 1
    assert design.changes_on_protected(subs, ranked, share=0.3) == 2  # positions 1 and 2
    assert design.changes_on_protected(subs, ranked, share=1.0) == 4


def test_a_share_outside_the_unit_interval_is_refused():
    ranked = design.rank_positions(sites(10), "func")
    subs = pd.DataFrame({"position": [1], "wt_aa": ["A"], "mut_aa": ["G"]})

    with pytest.raises(ValueError, match="share must be in"):
        design.changes_on_protected(subs, ranked, share=0.0)


def test_winners_compares_unrounded_scores_so_a_display_tie_is_not_a_disagreement():
    """15f's own bug: two medians of 0.0441 and 0.043772 both print 0.044, and idxmax took the first.

    Design 2 has the lower median and must not win; rounding to three decimals makes it look like it
    ties, which is what turned two disagreeing rules into a reported three.
    """
    changes = pd.DataFrame(
        {
            "design": [1, 1, 2, 2],
            "e": [0.0441, 0.0441, 0.043772, 0.043772],
        }
    )

    assert design.winners(changes, "e")["median"] == [1]


def test_winners_reports_a_real_tie_as_a_tie():
    changes = pd.DataFrame({"design": [1, 1, 2, 2], "e": [0.5, 0.5, 0.5, 0.5]})

    assert design.winners(changes, "e")["mean"] == [1, 2]


def test_winners_answers_for_every_aggregation_rule():
    changes = pd.DataFrame({"design": [1, 1, 2, 2], "e": [0.1, -0.9, -0.2, -0.2]})
    got = design.winners(changes, "e")

    assert set(got) == set(design.AGGREGATIONS)
    assert got["worst"] == [2]  # design 1's worst change is -0.9, design 2's is -0.2
    assert got["sum"] == [2]  # -0.8 against -0.4
