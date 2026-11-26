import numpy as np
import pandas as pd
import pytest

from qafi_core import sites


def test_uniprot_feature_columns_become_positions():
    table = pd.DataFrame(
        {
            "Entry": ["P1", "P2", "P3"],
            "Active site": ['ACT_SITE 124; /note="Phosphocysteine intermediate"', None, ""],
            "Binding site": [
                'BINDING 12; /ligand="ATP"; BINDING 340; /ligand="Mg(2+)"',
                'BINDING 7; /ligand="heme"',
                None,
            ],
            "Site": [None, 'SITE 7; /note="Cleavage"', None],
        }
    )

    out = sites.known_sites(table)

    assert sorted(map(tuple, out[["uniprot_id", "position"]].to_numpy())) == [
        ("P1", 12),
        ("P1", 124),
        ("P1", 340),
        ("P2", 7),
    ]
    assert len(out) == 4  # P2's position 7 is annotated twice and counted once


def mapped(seed=0):
    """Two proteins where a few positions are made costly in one energy or the other."""
    rng = np.random.default_rng(seed)
    rows = []
    for protein, special in (("P1", {5: "fold", 9: "func"}), ("P2", {3: "func"})):
        for position in range(1, 21):
            for alt in "ACDEFG":
                kind = special.get(position)
                rows.append(
                    {
                        "uniprot_id": protein,
                        "position": position,
                        "mut_aa": alt,
                        "ddg_fold": (-3.0 if kind == "fold" else 0.0) + 0.05 * rng.normal(),
                        "ddg_func": (-3.0 if kind == "func" else 0.0) + 0.05 * rng.normal(),
                    }
                )
    return pd.DataFrame(rows)


def test_one_protein_on_its_own_is_labelled_the_same_way():
    """A batch can hold a single protein, and labelling must not change shape when it does.

    Scoring the proteome batches proteins by residue count, so a protein longer than the batch budget
    arrives alone. Labelling through ``groupby.apply`` returned a two-column frame for a single group
    and a labelled series for several, which raised rather than mislabelling -- but only in a run that
    had already spent hours embedding.
    """
    table = mapped()
    alone = sites.classify(table[table.uniprot_id == "P1"], quantile=0.1)
    together = sites.classify(table, quantile=0.1)

    assert alone.position_is.notna().all()
    label = alone.set_index("position").position_is
    assert label[5] == sites.STRUCTURAL
    assert label[9] == sites.FUNCTIONAL
    # Thresholds are per protein, so P1's labels cannot depend on P2 being there.
    both = together[together.uniprot_id == "P1"].set_index("position").position_is
    assert label.equals(both)


def test_positions_are_labelled_by_which_energy_they_cost():
    out = sites.classify(mapped(), quantile=0.1)

    label = out.set_index(["uniprot_id", "position"]).position_is
    assert label[("P1", 5)] == sites.STRUCTURAL
    assert label[("P1", 9)] == sites.FUNCTIONAL
    assert label[("P2", 3)] == sites.FUNCTIONAL
    assert label[("P1", 1)] in (sites.TOLERANT, sites.MIXED)
    assert len(out) == 40  # one row per position, not per variant


def test_functional_positions_are_enriched_for_annotated_sites():
    positions = sites.classify(mapped(), quantile=0.1)
    annotated = pd.DataFrame({"uniprot_id": ["P1", "P2"], "position": [9, 3], "annotation": "active"})

    out = sites.enrichment(positions, annotated).set_index("position_is")

    # both annotated sites land in the functional class, and no other class holds any
    assert out.loc[sites.FUNCTIONAL, "annotated"] == 2
    assert out.drop(index=sites.FUNCTIONAL).annotated.sum() == 0
    assert out.loc[sites.FUNCTIONAL, "p"] < 0.01


def test_a_pocket_the_model_was_not_told_about_can_be_ranked():
    positions = sites.classify(mapped(), quantile=0.1)

    out = sites.pocket_rank(positions, "P1", pocket=[9])

    assert out["pocket residues"] == 1
    assert out["median percentile"] < out["median percentile elsewhere"]
    assert out["p"] < 0.1
    with pytest.raises(ValueError, match="none of the pocket positions"):
        sites.pocket_rank(positions, "P1", pocket=[999])


def test_measured_and_predicted_maps_use_the_same_rule():
    fold = np.array([-3.0, -2.5, 0.0, 0.1, 0.2, 0.3, 0.4, 0.5])
    func = np.array([-3.0, 0.0, -2.5, 0.1, 0.2, 0.3, 0.4, 0.5])
    labels = sites.position_classes(fold, func)
    assert list(labels[:3]) == [sites.MIXED, sites.STRUCTURAL, sites.FUNCTIONAL]
    assert set(labels[3:]) == {sites.TOLERANT}


def test_agreement_is_one_for_a_perfect_map_and_near_chance_for_a_shuffled_one():
    rng = np.random.default_rng(0)
    measured = rng.choice(
        [sites.STRUCTURAL, sites.FUNCTIONAL, sites.MIXED, sites.TOLERANT], 400, p=[0.15, 0.15, 0.1, 0.6]
    )
    perfect = sites.agreement(measured, measured, permutations=200)
    assert perfect["kappa"] == pytest.approx(1.0)
    assert perfect["p"] < 0.01
    assert all(found == pytest.approx(1.0) for found, _ in perfect["recall"].values())
    shuffled = sites.agreement(measured, rng.permutation(measured), permutations=200)
    assert abs(shuffled["kappa"]) < 0.1
    assert shuffled["p"] > 0.05


def test_what_abundance_explains_is_taken_out_of_activity():
    rng = np.random.default_rng(0)
    abundance = rng.uniform(0, 1, 500)
    function = rng.normal(0, 0.1, 500)
    activity = abundance**2 + function  # activity follows abundance, bent, plus a part of its own
    left = sites.beyond_abundance(abundance, activity)
    assert abs(np.corrcoef(left, abundance)[0, 1]) < 0.1
    assert np.corrcoef(left, function)[0, 1] > 0.8


def test_a_chain_is_numbered_along_the_full_protein():
    protein = "MKTAYIAKQRQISFVKSHFSRQ"
    assert sites.receptor_numbering("AYIAK", protein) == {1: 4, 2: 5, 3: 6, 4: 7, 5: 8}
    # an engineered mutation (I -> V) is aligned through, but the changed position is not mapped
    shifted = sites.receptor_numbering("TAYVAKQRQISF", protein)
    assert shifted[1] == 3 and shifted[12] == 14
    assert 4 not in shifted


def test_biolip_lines_become_protein_positions_and_the_best_structure_is_the_pocket():
    sequences = {"P1": "MKTAYIAKQRQISFVKSHFSRQ"}
    table = pd.DataFrame(
        {
            1: ["1abc", "2xyz", "3zzz"],
            3: [2.5, 1.8, 2.0],
            5: ["DRG", "DRG", "ZN"],
            9: ["Y2 I3", "A1 Y2", "K5"],
            18: ["P1", "P1", "P1"],
            21: ["AYIAK", "AYIAK", "AYIAK"],
        }
    )
    found = sites.biolip_sites(table, sequences)
    assert sorted(found[found.pdb == "1abc"].position) == [5, 6]
    assert found[found.ligand == "ZN"].metal.all() and not found[found.ligand == "DRG"].metal.any()
    pdb, pocket = sites.drug_pocket(found, "P1", {"DRG"})
    assert pdb == "2xyz" and pocket == [4, 5]
    with pytest.raises(ValueError):
        sites.drug_pocket(found, "P1", {"NOPE"})


def test_the_pinned_swissprot_release_gives_the_same_sites_as_the_api_format(tmp_path):
    """Both readers must agree, because one of them is what the chapter's numbers were computed from.

    The API path takes UniProt's TSV; the flat-file path takes the release pinned in sources.toml. A
    chapter that quotes an enrichment has to be able to recompute it years later, and the API returns
    whatever is annotated today -- measured drift between two runs five weeks apart: the same position
    counts, but the functional enrichment moved from 2.72 to 2.67.
    """
    import gzip

    flat = tmp_path / "sprot.dat.gz"
    flat.write_text("")
    with gzip.open(flat, "wt") as handle:
        handle.write(
            "AC   P00001; Q11111;\n"
            "FT   ACT_SITE        58\n"
            "FT                   /note=something\n"
            "FT   BINDING         10..14\n"
            "FT   SITE            236..237\n"
            "FT   HELIX           5\n"
            "//\n"
            "AC   P00002;\n"
            "FT   BINDING         7\n"
            "//\n"
        )
    from_flat = sites.known_sites_from_flatfile(flat)

    tsv = pd.DataFrame(
        {
            "Entry": ["P00001", "P00002"],
            "Active site": ["ACT_SITE 58; /note=something", None],
            "Binding site": ["BINDING 10..14", "BINDING 7"],
            "Site": ["SITE 236..237", None],
        }
    )
    from_api = sites.known_sites(tsv)

    key = ["uniprot_id", "position"]
    assert sorted(map(tuple, from_flat[key].values)) == sorted(map(tuple, from_api[key].values))
    # A range annotates every residue in it. Keeping only its first position dropped a third of the
    # human annotation, and not at random: a multi-residue binding site is not a catalytic residue.
    assert {10, 11, 12, 13, 14} <= set(from_flat.loc[from_flat.uniprot_id == "P00001", "position"])
    assert {236, 237} <= set(from_flat.loc[from_flat.uniprot_id == "P00001", "position"])
    # the first accession of a multi-accession line is the one used, and a non-site feature is ignored
    assert set(from_flat.uniprot_id) == {"P00001", "P00002"}
    assert 5 not in set(from_flat.position)


class _FlatEnergies:
    """A stand-in for a trained readout: both energies are a fixed function of the substitution.

    The scoring path under test is the enumeration of substitutions and their features, not the
    network, so the network is replaced by something whose output is obvious. It carries the three
    methods ``energy.energies`` calls on a model.
    """

    def to(self, device):
        return self

    def eval(self):
        return self

    def energies(self, vectors, feats, alt):

        return -alt.float() / 100.0, -alt.float() / 200.0


def one_protein_with_odd_residues():
    """A protein whose third residue is selenocysteine and whose fifth is an unknown residue."""
    sequence = "MAUKX"
    residues = pd.DataFrame(
        {
            "uniprot_id": "P1",
            "position": range(1, len(sequence) + 1),
            "aa": list(sequence),
            "plddt": 90.0,
            "rsa": 0.3,
            "contacts_8": 5.0,
            "contacts_12": 12.0,
            "hse_up": 4.0,
            "hse_down": 6.0,
        }
    )
    rng = np.random.default_rng(0)

    def read(sequences):
        return [
            (np.log(rng.dirichlet(np.ones(20), size=len(s))), rng.normal(size=(len(s), 8))) for s in sequences
        ]

    return residues, {"P1": sequence}, read


def test_a_reference_residue_outside_the_twenty_is_not_scored():
    """Selenocysteine and unknown residues have no substitution these energies are defined for.

    The human reference proteome holds 102 such residues. Mapping them into the twenty gives NaN, so
    before this they did not produce a wrong number -- they raised an IndexError partway through a run
    that had already embedded millions of residues.
    """
    from qafi_core import energy

    residues, sequences, read = one_protein_with_odd_residues()
    scaling = (np.zeros(len(energy.FEATURES)), np.ones(len(energy.FEATURES)))
    models = [(_FlatEnergies(), scaling, None)]

    out = sites.score(models, residues, sequences, read)

    assert sorted(out.position.unique()) == [1, 2, 4]
    assert set(out.wt_aa) == {"M", "A", "K"}
    assert len(out) == 3 * 19  # nineteen substitutions of each scorable position
    assert out.ddg_fold.notna().all() and out.ddg_func.notna().all()
