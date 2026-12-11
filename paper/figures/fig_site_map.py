"""Supporting figure: the position map against biology the model never saw.

Averaging a position's 19 substitutions gives it two costs, and the worst quarter of each cost within a
protein splits every position into four classes: structural, functional, both, tolerant. Nothing in that
construction knows what a residue is *for*, so three independent annotations can check it:

a  UniProt's own active and binding sites. Sparse (283 of the 103,744 mapped positions), hand-curated,
   and read from a pinned Swiss-Prot release rather than the live API, whose answer moves between runs.
b  BioLiP's ligand, peptide and nucleic-acid contacts: 1,582 residues, five times as dense as UniProt
   here, and resolved from crystal structures rather than curated. Metal ions are excluded, because a
   zinc that holds a fold together is structure, not function.
c  Pockets that real drugs occupy, each ranked inside its own protein, active-site pockets apart from
   allosteric ones. A pocket the model never saw should still sit among the positions it calls
   functionally costly.

Everything is read from disk; nothing is refitted here. The two energies behind the maps come from 14c,
the maps themselves from 14d (``data/sites/positions.parquet`` and ``data/sites/pocket_targets.parquet``).

The script does two things that are kept apart. Deriving the three tables reads the two annotation files,
the pinned Swiss-Prot release and BioLiP, and stores what it computes under ``data/sites``; drawing reads
only those stored tables. The stored tables are also what the manuscript's registry reads and what the
archive carries, so the figure, the numbers in the text and the archive rest on one derivation. That
matters most for BioLiP, whose file is replaced every week and carries no version: redrawing the figure
cannot quietly move it to a later copy than the one the text was written from.

Run: uv run python -I paper/figures/fig_site_map.py            # draw from the stored tables
     uv run python -I paper/figures/fig_site_map.py --derive   # recompute them from the two files first
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, "src")
sys.path.insert(0, "paper")

import style  # noqa: E402

from qafi_core import sites  # noqa: E402

MAP = Path("data/sites")
BIOLIP = MAP / "biolip" / "BioLiP.txt.gz"
SWISSPROT = Path("data/knowledge/uniprot_sprot_human.dat.gz")
SEQUENCES = Path("data/models/proteome_sequences.parquet")
UNIPROT = 18  # BioLiP names its columns by their 1-based number; 18 is the UniProt id

# Top to bottom, the order the manuscript's table uses. "Both" is costly in both energies, so it carries
# both roles: the functional fill inside the folding outline.
CLASSES = [
    (sites.MIXED, "both", style.FUNCTIONAL, style.FOLDING),
    (sites.FUNCTIONAL, "functional", style.FUNCTIONAL, style.FUNCTIONAL),
    (sites.STRUCTURAL, "structural", style.FOLDING, style.FOLDING),
    (sites.TOLERANT, "tolerant", style.NEUTRAL, style.NEUTRAL),
]

# The three published allosteric pockets of 14d step 3. Unlike every pocket above, these residue lists
# were typed from the papers describing each complex rather than computed from a deposited structure,
# so no PDB entry backs them and they are reported apart from the counted family throughout
# (ABL1's 1b numbering = UniProt 1a + 19). SHP099 is a tool compound, the other two are approved drugs.
PUBLISHED = {
    "P01116": (
        "KRAS switch-II · sotorasib",
        [9, 10, 12, 16, 34, 58, 59, 60, 61, 62, 63, 68, 72, 95, 96, 99, 103],
    ),
    "P00519": (
        "ABL1 myristoyl · asciminib",
        [332, 337, 340, 341, 344, 429, 432, 433, 434, 435, 462, 464, 465, 468, 493, 502, 506, 510],
    ),
    "Q06124": (
        "SHP2 tunnel · SHP099",
        [108, 110, 111, 113, 114, 218, 219, 249, 250, 253, 254, 257, 491, 492, 495],
    ),
}

# 14d listed 28 approved drugs before looking at anything; 21 have a co-crystal in BioLiP. Each drug's
# PDB chemical codes were resolved there by ``sites.ligand_names`` against RCSB's dictionary, and are
# written out here so the figure reproduces from local files instead of a live service. The residues are
# still picked by 14d's ``sites.drug_pocket`` from BioLiP's best-resolved structure of that drug.
DRUGS = {
    "MEK1 · cobimetinib": ("Q02750", "allosteric", {"EUI"}),
    "IDH1 · ivosidenib": ("O75874", "allosteric", {"IV3"}),
    "IDH2 · enasidenib": ("P48735", "allosteric", {"69Q"}),
    "CFTR · ivacaftor": ("P13569", "allosteric", {"VX7"}),
    "CASR · cinacalcet": ("P41180", "allosteric", {"YP4"}),
    "BTK · ibrutinib": ("Q06187", "active site", {"1E8", "8E8"}),
    "EGFR · erlotinib": ("P00533", "active site", {"AQ4"}),
    "BRAF · vemurafenib": ("P15056", "active site", {"032"}),
    "CDK6 · palbociclib": ("Q00534", "active site", {"LQQ"}),
    "PARP1 · olaparib": ("P09874", "active site", {"09L"}),
    "PDE5A · sildenafil": ("O76074", "active site", {"VIA"}),
    "HMGCR · atorvastatin": ("P04035", "active site", {"117"}),
    "ESR1 · raloxifene": ("P03372", "active site", {"RAL", "ZTW"}),
    "F10 · rivaroxaban": ("P00742", "active site", {"RIV"}),
    "DPP4 · sitagliptin": ("P27487", "active site", {"715"}),
    "CA2 · acetazolamide": ("P00918", "active site", {"AZM"}),
    "DHFR · methotrexate": ("P00374", "active site", {"MTX"}),
    "TTR · tafamidis": ("P02766", "active site", {"3MI", "OIT"}),
    "PPARG · rosiglitazone": ("P37231", "active site", {"BRL"}),
    "DHODH · teriflunomide": ("Q02127", "active site", {"A26"}),
    "MAOB · safinamide": ("P27338", "active site", {"SAG"}),
}
# The three the manuscript discusses by name, which carry their number in the panel.
NAMED = ["KRAS switch-II · sotorasib", "ABL1 myristoyl · asciminib", "SHP2 tunnel · SHP099"]
ROWS = 16  # the taller of the two pocket groups; both share this row pitch


def uniprot_rows() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Each class against UniProt's curated functional sites, and the position map itself.

    Metal-binding positions are excluded, which is the rule the companion panel already applied to the
    structural evidence and for the same reason: a residue that holds a structural zinc is annotated
    as a binding site and is not a statement about function. It matters here because the annotation
    these proteins carry is dominated by zinc -- the panel's note gives the counts -- and keeping the
    metals moves the strongest class from the functional one to the mixed one, which is an artefact of
    what UniProt annotates rather than a property of the decomposition.
    """
    positions = pd.read_parquet(MAP / "positions.parquet")
    every = sites.known_sites_from_flatfile(SWISSPROT)
    annotated = every[~every.metal]
    rows = sites.enrichment(positions, annotated).set_index("position_is")
    inside = every[every.uniprot_id.isin(set(positions.uniprot_id))]
    rows.attrs["proteins"] = int(positions.uniprot_id.nunique())
    rows.attrs["sites"] = len(annotated)
    rows.attrs["site_proteins"] = int(annotated.uniprot_id.nunique())
    rows.attrs["in_map"] = int((~inside.metal).sum())
    rows.attrs["metal_in_map"] = int(inside.metal.sum())
    # The same table with the metals kept, so the paper can state what the choice is worth.
    with_metals = sites.enrichment(positions, every).set_index("position_is")
    rows.attrs["functional_with_metals"] = float(with_metals.loc["functional", "odds ratio"])
    rows.attrs["mixed_with_metals"] = float(with_metals.loc["mixed", "odds ratio"])
    return rows, positions


def biolip_rows(positions: pd.DataFrame, lines: pd.DataFrame, sequences: dict[str, str]) -> pd.DataFrame:
    """Each class against BioLiP's non-metal contact residues, with 14d's per-protein sign test."""
    contacts = sites.biolip_sites(lines[lines[UNIPROT].isin(set(positions.uniprot_id))], sequences)
    bound = contacts[~contacts.metal][["uniprot_id", "position"]].drop_duplicates()
    covered = positions[positions.uniprot_id.isin(bound.uniprot_id)]
    rows = sites.enrichment(covered, bound).set_index("position_is")
    # Pooling positions would ignore that they cluster inside proteins, so the headline is per protein:
    # in how many does the functionally costly half of the map hold the larger share of contacts.
    marked = covered.merge(bound.assign(bound=True), on=["uniprot_id", "position"], how="left")
    marked = marked.assign(
        bound=marked.bound.eq(True),
        costly=marked.position_is.isin([sites.FUNCTIONAL, sites.MIXED]),
    )
    per_protein = marked.groupby("uniprot_id")[["bound", "costly"]].apply(
        lambda p: pd.Series(
            {
                "inside": p[p.costly].bound.mean(),
                "outside": p[~p.costly].bound.mean(),
                "bound": p.bound.sum(),
            }
        )
    )
    per_protein = per_protein[per_protein.bound >= 5]
    higher = int((per_protein.inside > per_protein.outside).sum())
    rows.attrs["proteins"] = int(bound.uniprot_id.nunique())
    rows.attrs["contacts"] = len(bound)
    rows.attrs["agree"] = higher
    rows.attrs["tested"] = len(per_protein)
    rows.attrs["p"] = float(stats.binomtest(higher, len(per_protein), alternative="greater").pvalue)
    return rows


def pocket_rows(positions: pd.DataFrame, lines: pd.DataFrame, sequences: dict[str, str]) -> pd.DataFrame:
    """Where each drug pocket's residues rank inside its own protein by functional cost."""
    wanted = {u for u, _, _ in DRUGS.values()}
    targets = sites.biolip_sites(lines[lines[UNIPROT].isin(wanted)], sequences)
    targets = targets[~targets.metal]
    target_map = pd.read_parquet(MAP / "pocket_targets.parquet")
    rows = []
    for pocket, (uniprot_id, kind, ligands) in DRUGS.items():
        pdb, residues = sites.drug_pocket(targets, uniprot_id, ligands)
        rank = sites.pocket_rank(target_map, uniprot_id, residues)
        rows.append({"pocket": pocket, "kind": kind, "pdb": pdb, "listed in advance": True, **rank})
    for uniprot_id, (pocket, residues) in PUBLISHED.items():
        rank = sites.pocket_rank(positions, uniprot_id, residues)
        # These three carry no PDB entry because their residue lists were typed from the literature
        # rather than computed from a deposited complex, unlike every pre-listed pocket. That is one
        # more reason they are kept out of the counted family, and the column says so rather than
        # leaving a dash a reader would read as missing data.
        rows.append(
            {
                "pocket": pocket,
                "kind": "allosteric",
                "pdb": "hand-listed from the literature",
                "listed in advance": False,
                **rank,
            }
        )
    table = pd.DataFrame(rows).rename(columns={"median percentile": "percentile"})
    return table.sort_values(["kind", "percentile"], ignore_index=True)


def panel_enrichment(ax, rows: pd.DataFrame, title: str, truth: str, scale: str, footnote: str) -> None:
    """One bar per class, drawn from the no-enrichment line so depletion reads as a bar to its left."""
    for y, (name, _, fill, edge) in enumerate(CLASSES[::-1]):
        odds, count = rows.loc[name, "odds ratio"], int(rows.loc[name, "positions"])
        ax.barh(y, odds - 1, left=1, height=0.6, color=fill, edgecolor=edge, linewidth=1.3, zorder=3)
        tip = odds * 1.18 if odds > 1 else odds / 1.18
        side = "left" if odds > 1 else "right"
        ax.text(tip, y + 0.07, f"{odds:.2f}×", fontsize=7.2, color=style.INK, va="bottom", ha=side)
        ax.text(tip, y - 0.03, f"n = {count:,}", fontsize=6.3, color=style.MUTED, va="top", ha=side)
    # The no-enrichment line spans the bars only, so the footnote below them stays clean.
    ax.plot([1, 1], [-0.6, 3.6], color=style.MUTED, linewidth=0.8, zorder=4)
    ax.set_xscale("log")
    ax.set_xlim(0.006, 90)
    ax.set_xticks([0.1, 1, 10])
    ax.set_xticklabels(["0.1", "1", "10"])
    ax.set_xticks([], minor=True)
    ax.set_yticks(range(4))
    ax.set_yticklabels([label for _, label, _, _ in CLASSES[::-1]])
    ax.set_ylim(-2.3, 3.65)
    ax.set_xlabel(f"Enrichment among {truth}\n{scale}")
    ax.set_title(title, loc="left")
    style.frame(ax)
    ax.tick_params(axis="y", length=0)
    for line, text in enumerate(footnote.split("\n")):
        ax.text(
            0.0,
            -1.0 - 0.42 * line,
            text,
            transform=ax.get_yaxis_transform(),
            fontsize=6.3,
            color=style.MUTED,
            va="center",
            ha="left",
        )


def _benjamini_hochberg_cutoff(values, alpha: float = 0.05) -> float:
    """The largest p the Benjamini-Hochberg procedure accepts in a family of this size.

    No longer used by the panels, which mark the spatially matched test instead; kept because the
    Results still quotes the corrected residue-level tallies beside it.
    """
    ordered = np.sort(np.asarray(values))
    passed = ordered <= (np.arange(1, len(ordered) + 1) / len(ordered)) * alpha
    return float(ordered[np.max(np.flatnonzero(passed))]) if passed.any() else -1.0


def panel_pockets(ax, rows: pd.DataFrame, kind: str, note: str, legend: bool, cut: float) -> None:
    """One drug pocket per row: where its residues sit in the ranking of that protein's own positions.

    A filled dot means the pocket survives the false-discovery correction over the pre-listed family, so
    ``cut`` is that family's accepted p and not 0.05. Pockets added after the analysis was run are drawn
    in italics and never filled, because they were not part of the family the correction covers.
    """
    group = rows[rows.kind == kind].reset_index(drop=True)
    # itertuples() renames any column that is not a valid identifier, so "listed in advance" arrives as
    # ``_4`` and reading it by name silently returned the default for every row -- which filled the two
    # exploratory pockets the panel title says it is excluding. The column is read before the loop.
    listed = group["listed in advance"].to_numpy()
    for i, row in enumerate(group.itertuples()):
        y = ROWS - 1 - i
        prelisted = bool(listed[i])
        significant = prelisted and float(getattr(row, "p_spatial", float("nan"))) <= cut
        ax.plot([0.5, row.percentile], [y, y], color=style.GRID, linewidth=1.5, zorder=2)
        ax.scatter(
            row.percentile,
            y,
            s=32,
            zorder=3,
            facecolors=style.FUNCTIONAL if significant else "none",
            edgecolors=style.FUNCTIONAL if significant else style.NEUTRAL,
            linewidths=1.1,
        )
        if row.pocket in NAMED:
            # The three the manuscript names, in one column clear of the dots and of the random line.
            tail = "" if significant else (" · no signal" if prelisted else " · added afterwards")
            ax.text(
                0.54,
                y,
                f"{row.percentile:.3f}, p = {row.p:.2g}{tail}",
                fontsize=6.1,
                color=style.INK,
                va="center",
                ha="left",
            )
    ax.plot(
        [0.5, 0.5],
        [-0.45, ROWS - 0.5],
        color=style.MUTED,
        linewidth=0.8,
        linestyle=(0, (4, 2)),
        zorder=1,
    )
    ax.text(0.5, -0.85, "random", fontsize=6.3, color=style.MUTED, va="center", ha="center")
    ax.set_yticks([ROWS - 1 - i for i in range(len(group))])
    ax.set_yticklabels(group.pocket)
    for label, was_listed in zip(ax.get_yticklabels(), listed, strict=True):
        if not was_listed:
            label.set_style("italic")
            label.set_color(style.MUTED)
    ax.set_ylim(-1.2, ROWS - 0.35)
    ax.set_xlim(0, 1.0)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xlabel("Median percentile of the pocket's residues\nby functional cost (0 = most sensitive)")
    ax.set_title(note, loc="left")
    style.frame(ax)
    ax.tick_params(axis="y", length=0)
    if legend:
        handles = [
            plt.Line2D(
                [],
                [],
                marker="o",
                linestyle="",
                color=style.FUNCTIONAL,
                label="beats its protein's patches",
            ),
            plt.Line2D(
                [],
                [],
                marker="o",
                linestyle="",
                markerfacecolor="none",
                markeredgecolor=style.NEUTRAL,
                color="none",
                label="does not, or added afterwards",
            ),
        ]
        ax.legend(
            handles=handles,
            frameon=False,
            loc="lower left",
            fontsize=6.8,
            handlelength=0.8,
            handletextpad=0.5,
            borderaxespad=0.2,
            bbox_to_anchor=(0.0, 0.04),
        )
        note = (
            "Compared with every\ncompact patch of the\nsame size in the same"
            "\nprotein, not with its\nother residues singly"
        )
        for line, text in enumerate(note.split("\n")):
            ax.text(
                0.0,
                6.4 - 0.85 * line,
                text,
                transform=ax.get_yaxis_transform(),
                fontsize=6.0,
                color=style.MUTED,
                va="center",
                ha="left",
            )


def report(uniprot: pd.DataFrame, biolip: pd.DataFrame, pockets: pd.DataFrame) -> None:
    """Every number the figure draws, so each panel can be checked against the manuscript's tables."""
    show = ["positions", "annotated", "share annotated", "odds ratio", "p"]
    order = [name for name, *_ in CLASSES]
    print("a · UniProt active and binding sites")
    print(uniprot.loc[order, show].round(4).to_string())
    print(
        f"   {uniprot.attrs['proteins']} proteins mapped, {int(uniprot.positions.sum()):,} positions, "
        f"{int(uniprot.annotated.sum())} annotated; Swiss-Prot gives {uniprot.attrs['sites']:,} sites "
        f"over {uniprot.attrs['site_proteins']:,} proteins"
    )
    print("   p is Fisher's one-sided test for enrichment: the last two rows are depletions, not nulls")
    print("\nb · BioLiP ligand, peptide and nucleic-acid contacts (metals excluded)")
    print(biolip.loc[order, show].round(4).to_string())
    print(
        f"   {biolip.attrs['proteins']} proteins, {biolip.attrs['contacts']:,} contact residues; "
        f"same direction in {biolip.attrs['agree']} of {biolip.attrs['tested']} proteins with at least "
        f"5 contacts (sign test p = {biolip.attrs['p']:.1g})"
    )
    print("\nc · Drug pockets, ranked inside their own protein by functional cost")
    columns = ["pocket", "kind", "pdb", "pocket residues", "percentile", "median percentile elsewhere", "p"]
    print(pockets[columns + ["listed in advance"]].round(4).to_string(index=False))
    for kind, group in pockets.groupby("kind"):
        listed = group[group["listed in advance"]]
        extra = (
            f" (of the {len(listed)} listed in advance, {int((listed.p < 0.05).sum())} significant)"
            if len(listed) < len(group)
            else ""
        )
        print(
            f"   {kind}: {len(group)} pockets, {int((group.p < 0.05).sum())} with p < 0.05, "
            f"median percentile {group.percentile.median():.3f}{extra}"
        )


def derive() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """The three tables from their sources, stored where the figure and the registry read them.

    This is the only path that opens the Swiss-Prot flat file and BioLiP.
    """
    uniprot, positions = uniprot_rows()
    sequences = pd.read_parquet(SEQUENCES).set_index("uniprot_id").sequence.to_dict()
    # BioLiP's annotation file is 78 MB gzipped, so panels b and c share one read of it.
    lines = sites.read_biolip(BIOLIP, set(positions.uniprot_id) | {u for u, _, _ in DRUGS.values()})
    biolip = biolip_rows(positions, lines, sequences)
    pockets = pocket_rows(positions, lines, sequences)
    # The panel marks what the Results treats as the test: a pocket against compact patches of its own
    # size in its own protein, not against that protein's other residues taken one at a time.
    spatial = MAP / "pocket_spatial_null.parquet"
    if spatial.exists():
        # A separate column, never the `p` one. Overwriting `p` here made the artefact mean two
        # different things depending on which script ran last, and silently turned the registry's
        # residue-level counts into the patch-null counts.
        against_patches = pd.read_parquet(spatial).set_index("pocket")["p spatial"].to_dict()
        pockets = pockets.assign(p_spatial=pockets.pocket.map(against_patches))
    else:
        pockets = pockets.assign(p_spatial=np.nan)

    # Parquet does not carry a frame's attrs, and neither the registry nor the drawing reruns this
    # derivation, so the counts that sit beside each table become columns of it.
    uniprot.assign(
        source="uniprot",
        non_metal_in_map=uniprot.attrs["in_map"],
        metal_in_map=uniprot.attrs["metal_in_map"],
        functional_with_metals=uniprot.attrs["functional_with_metals"],
        mixed_with_metals=uniprot.attrs["mixed_with_metals"],
        proteins=uniprot.attrs["proteins"],
        swissprot_sites=uniprot.attrs["sites"],
        swissprot_proteins=uniprot.attrs["site_proteins"],
    ).to_parquet(MAP / "enrichment_uniprot.parquet")
    biolip.assign(source="biolip").to_parquet(MAP / "enrichment_biolip.parquet")
    pockets.to_parquet(MAP / "drug_pockets.parquet", index=False)
    pd.Series(dict(biolip.attrs)).to_frame("value").to_parquet(MAP / "biolip_summary.parquet")
    return stored()


def stored() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """The three tables as the last derivation stored them, with their counts back beside them."""
    uniprot = pd.read_parquet(MAP / "enrichment_uniprot.parquet")
    first = uniprot.iloc[0]
    uniprot.attrs.update(
        proteins=int(first["proteins"]),
        sites=int(first["swissprot_sites"]),
        site_proteins=int(first["swissprot_proteins"]),
        in_map=int(first["non_metal_in_map"]),
        metal_in_map=int(first["metal_in_map"]),
        functional_with_metals=float(first["functional_with_metals"]),
        mixed_with_metals=float(first["mixed_with_metals"]),
    )
    biolip = pd.read_parquet(MAP / "enrichment_biolip.parquet")
    summary = pd.read_parquet(MAP / "biolip_summary.parquet")["value"]
    biolip.attrs.update({name: int(summary[name]) for name in ("proteins", "contacts", "agree", "tested")})
    biolip.attrs["p"] = float(summary["p"])
    pockets = pd.read_parquet(MAP / "drug_pockets.parquet")
    return uniprot, biolip, pockets


def main() -> None:
    style.use()
    uniprot, biolip, pockets = derive() if "--derive" in sys.argv[1:] else stored()

    fig = plt.figure(figsize=(style.DOUBLE_COLUMN, 5.3))
    grid = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.65], hspace=0.7, wspace=0.42)
    ax_a, ax_b = fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1])
    bottom = grid[1, :].subgridspec(1, 2, wspace=1.15)
    ax_c, ax_d = fig.add_subplot(bottom[0, 0]), fig.add_subplot(bottom[0, 1])

    panel_enrichment(
        ax_a,
        uniprot,
        "UniProt active and binding sites",
        "annotated sites",
        "odds ratio, log scale; >1 enriched, <1 depleted",
        f"{uniprot.attrs['proteins']} proteins · {int(uniprot.positions.sum()):,} positions ·"
        f" {uniprot.attrs['in_map']} non-metal annotated positions"
        f"\n{uniprot.attrs['metal_in_map']} metal-binding ones excluded, as in b"
        f"\nFisher's exact test, pinned Swiss-Prot release",
    )
    panel_enrichment(
        ax_b,
        biolip,
        "BioLiP ligand, peptide and nucleic-acid contacts",
        "contact residues",
        "odds ratio, log scale, as in a",
        f"{biolip.attrs['proteins']} proteins · {biolip.attrs['contacts']:,} ligand, peptide and"
        f"\nnucleic-acid contacts, metals excluded\n{biolip.attrs['agree']} of {biolip.attrs['tested']} "
        f"proteins agree (sign test p = {biolip.attrs['p']:.0e})",
    )
    # Twenty-one pre-listed pockets are twenty-one tests of one hypothesis, so the panel titles count
    # only the pre-listed pockets: the ones added afterwards are drawn but not tallied.
    prelisted = pockets[pockets["listed in advance"]]
    cut = 0.05
    for ax, kind, label, legend in [
        (ax_c, "active site", "Active-site", False),
        (ax_d, "allosteric", "Allosteric", True),
    ]:
        group = prelisted[prelisted.kind == kind]
        panel_pockets(
            ax,
            pockets,
            kind,
            f"{label} pockets · {int((group.p_spatial <= cut).sum())} of {len(group)} beat"
            f"\ntheir protein's own patches",
            legend=legend,
            cut=cut,
        )
    for ax, letter, dx in [(ax_a, "a", -0.26), (ax_b, "b", -0.26), (ax_c, "c", -0.62), (ax_d, "d", -0.62)]:
        style.panel_label(ax, letter, dx=dx)
    path = style.save(fig, "fig_site_map")
    report(uniprot, biolip, pockets)
    print(f"\nwrote {path}")


if __name__ == "__main__":
    main()
