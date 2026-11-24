"""The KRAS test again, against the raw fitness instead of the inferred free energies.

Figure 2a is the paper's strongest result and it is a comparison with MoCHI's output: the seven
"measured" KRAS energies were themselves obtained by fitting a thermodynamic model of the same family
to this library's double mutants. A reviewer pointed out, fairly, that some of what our folding energy
tracks could be the decomposition MoCHI already imposed rather than the experiment.

The raw measurements are in the same MaveDB release. KRAS's abundancePCA and bindingPCA sets are
deposited as fitness, in three sequence blocks each, alongside the energies. Scoring the same two
predicted energies against those fitness values turns the test into a model-against-measurement one.
The test is the one Figure 2b uses for the other held-out proteins: abundance should follow the folding
energy, and what binding shows beyond abundance should follow the functional energy.

Writes data/mavedb_paired/kras_fitness.parquet.
"""

from __future__ import annotations

import io
import sys
import tarfile
from pathlib import Path

import pandas as pd
from scipy import stats

sys.path.insert(0, "src")
sys.path.insert(0, str(Path(__file__).parents[3] / "databricks" / "src"))
sys.path.insert(0, str(Path(__file__).parent))

from qafi_core import sites, validation  # noqa: E402

DUMP = Path("data/mavedb_dump/mavedb-dump.tar.gz")
OUT = Path("data/mavedb_paired")
PREDICTIONS = OUT / "kras_predictions_9.parquet"


def wanted_sets() -> pd.DataFrame:
    """KRAS's fitness score sets, labelled by what they read and which partner they used."""
    sets = pd.read_parquet(OUT / "score_sets.parquet")
    kras = sets[(sets.uniprot_id == "P01116") & sets.title.str.contains("fitness", case=False)]
    partner = kras.title.str.extract(r"from (?:KRAS-)?([A-Za-z0-9 ]+?) (?:binding|abundance)PCA")[0]
    return kras.assign(
        reads=kras.title.str.contains("abundancePCA").map({True: "abundance", False: "binding"}),
        partner=partner.fillna("abundance").str.strip(),
    )[["urn", "title", "reads", "partner", "offset"]]


def scores_from_dump(wanted: set[str]) -> dict[str, pd.DataFrame]:
    """Each wanted score set's CSV, in one pass over the 1.9 GB archive."""
    from lakehouse.mavedb import urn_from_file

    found: dict[str, pd.DataFrame] = {}
    with tarfile.open(DUMP, "r|gz") as tar:
        for member in tar:
            name = Path(member.name).name
            if not member.isfile() or name.startswith("._") or not name.endswith(".scores.csv"):
                continue
            urn = urn_from_file(member.name)
            if urn not in wanted:
                continue
            handle = tar.extractfile(member)
            if handle is None:
                continue
            found[urn] = pd.read_csv(io.BytesIO(handle.read()), dtype=str).rename(
                columns={"scores.score": "score"}
            )
            if len(found) == len(wanted):
                break
    return found


def main() -> None:
    sys.path.insert(0, "src")
    catalogue = wanted_sets()
    print(f"{len(catalogue)} KRAS fitness score sets:")
    print(catalogue.groupby(["reads", "partner"]).size().to_string())
    scores = scores_from_dump(set(catalogue.urn))
    print(f"\nread {len(scores)} of them from the dump")

    # ESM-2 comes along, because Tables S3 and S4 carry it and a test offered as the cleanest one in
    # the paper should not be the only one without the free baseline beside it.
    predictions = pd.read_parquet(PREDICTIONS)[
        ["position", "ref_aa", "alt_aa", "predicted_fold", "predicted_func", "esm_delta"]
    ]

    # The blocks are separate libraries of one protein, so a partner's fitness is their concatenation;
    # each block is put on its own 2nd-to-98th-percentile scale first, because the blocks are scored in
    # separate experiments and their raw units do not have to agree.
    measured = []
    for row in catalogue.itertuples():
        table = scores.get(row.urn)
        if table is None:
            continue
        variants = table.dropna(subset=["score"]).copy()
        variants["score"] = variants.score.astype(float)
        parsed = variants.hgvs_pro.str.extract(r"p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})")
        parsed.columns = ["ref", "position", "alt"]
        variants = variants.join(parsed).dropna(subset=["position"])
        offset = 0 if pd.isna(row.offset) else int(row.offset)
        variants["position"] = variants.position.astype(int) + offset
        variants["ref_aa"] = variants.ref.map(_one_letter)
        variants["alt_aa"] = variants.alt.map(_one_letter)
        variants = variants.dropna(subset=["ref_aa", "alt_aa"])
        low, high = variants.score.quantile([0.02, 0.98])
        measured.append(
            variants.assign(
                unit=(variants.score - low) / max(high - low, 1e-9),
                reads=row.reads,
                partner=row.partner,
            )[["position", "ref_aa", "alt_aa", "unit", "reads", "partner"]]
        )

    fitness = pd.concat(measured, ignore_index=True)
    print(f"\n{len(fitness):,} fitness measurements over {fitness.partner.nunique()} assays")

    abundance = (
        fitness[fitness.reads == "abundance"]
        .groupby(["position", "ref_aa", "alt_aa"])
        .unit.mean()
        .rename("abundance")
        .reset_index()
    )
    rows = []

    # The abundance assay is one experiment, so it is one test. Running it once per partner -- on that
    # partner's shared variants -- would report the same number six times on overlapping subsets, which
    # is the pseudo-replication this paper objects to when the other decomposition's measurements are
    # counted. It is scored once, on every variant it shares with the predictions.
    alone = abundance.merge(predictions, on=["position", "ref_aa", "alt_aa"]).dropna()
    folding = validation.bootstrap_gap(
        alone, "abundance", "predicted_fold", "predicted_func", group="position"
    )
    rows.append(
        {
            "partner": "abundancePCA (one assay)",
            "test": "abundance ~ folding energy",
            "variants": len(alone),
            "positions": alone.position.nunique(),
            "right_energy": float(stats.spearmanr(alone.abundance, alone.predicted_fold).statistic),
            "wrong_energy": float(stats.spearmanr(alone.abundance, alone.predicted_func).statistic),
            "esm2": float(stats.spearmanr(alone.abundance, alone.esm_delta).statistic),
            "esm2_p": validation.bootstrap_gap(
                alone, "abundance", "predicted_fold", "esm_delta", group="position"
            )["p"],
            "p_one_sided": folding["p"],
        }
    )

    for partner, group in fitness[fitness.reads == "binding"].groupby("partner"):
        binding = group.groupby(["position", "ref_aa", "alt_aa"]).unit.mean().rename("binding").reset_index()
        both = (
            binding.merge(abundance, on=["position", "ref_aa", "alt_aa"])
            .merge(predictions, on=["position", "ref_aa", "alt_aa"])
            .dropna()
        )
        if len(both) < 200:
            print(f"  {partner}: only {len(both)} shared variants, skipped")
            continue
        both["function"] = sites.beyond_abundance(both.abundance, both.binding)
        for what, measured_column, right, wrong in [
            ("binding beyond abundance ~ functional energy", "function", "predicted_func", "predicted_fold"),
        ]:
            result = validation.bootstrap_gap(both, measured_column, right, wrong, group="position")
            rows.append(
                {
                    "partner": partner,
                    "test": what,
                    "variants": len(both),
                    "positions": both.position.nunique(),
                    "right_energy": float(stats.spearmanr(both[measured_column], both[right]).statistic),
                    "wrong_energy": float(stats.spearmanr(both[measured_column], both[wrong]).statistic),
                    "esm2": float(stats.spearmanr(both[measured_column], both.esm_delta).statistic),
                    "esm2_p": validation.bootstrap_gap(
                        both, measured_column, right, "esm_delta", group="position"
                    )["p"],
                    "p_one_sided": result["p"],
                }
            )

    result = pd.DataFrame(rows)
    print("\n=== KRAS against its own raw fitness, no inferred energies anywhere ===")
    print(result.round(3).to_string(index=False))
    result.to_parquet(OUT / "kras_fitness.parquet", index=False)
    print(f"\nwrote {OUT}/kras_fitness.parquet")


_THREE = {
    "Ala": "A",
    "Arg": "R",
    "Asn": "N",
    "Asp": "D",
    "Cys": "C",
    "Gln": "Q",
    "Glu": "E",
    "Gly": "G",
    "His": "H",
    "Ile": "I",
    "Leu": "L",
    "Lys": "K",
    "Met": "M",
    "Phe": "F",
    "Pro": "P",
    "Ser": "S",
    "Thr": "T",
    "Trp": "W",
    "Tyr": "Y",
    "Val": "V",
}


def _one_letter(code):
    return _THREE.get(code)


if __name__ == "__main__":
    main()
