"""The paired-protein count by the survey's own route, which is not the route the figure uses.

Figure 5a draws the funnel as one descending filter, and its last three steps are not that: the first
steps count score sets in the release, while the threshold step counts variants in the model's label
tables. The two objects see different proteins -- the survey cannot see PTEN's activity assay, and the
label tables hold KRAS's energies rather than the fitness the survey reads -- so the step drops four
proteins and adds one. Counting the threshold the survey's own way settles how much that matters.

Writes data/mavedb_paired/survey_counts.parquet.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, "src")

OUT = Path("data/mavedb_paired")
MIN_SHARED = 500


def main() -> None:
    variants = pd.read_parquet(OUT / "variants.parquet")
    orientation = pd.read_parquet(OUT / "orientation.parquet")
    usable = set(orientation[orientation.excluded_because.isna() & orientation.final_sign.notna()].urn)
    variants = variants[variants.urn.isin(usable)]

    rows = []
    for protein, group in variants.groupby("uniprot_id"):
        keys = {
            kind: set(zip(part.uniprot_position, part.alt_aa, strict=True))
            for kind, part in group.groupby("kind_readout")
        }
        if {"abundance", "activity"} <= set(keys):
            rows.append({"protein": protein, "shared": len(keys["abundance"] & keys["activity"])})
    table = pd.DataFrame(rows).sort_values("shared", ascending=False, ignore_index=True)
    table["clears the threshold"] = table.shared >= MIN_SHARED
    print(f"curated proteins with both readouts: {len(table)}")
    print(f"of those, at least {MIN_SHARED} variants under both: {int(table['clears the threshold'].sum())}")
    print(table.to_string(index=False))

    # How the threshold's count moves if the threshold moves, since the rule picks the headline.
    sweep = pd.DataFrame(
        [
            {"threshold": n, "proteins": int((table.shared >= n).sum())}
            for n in (100, 200, 300, 400, 500, 750, 1000, 2000)
        ]
    )
    print("\n=== the count as a function of the threshold ===")
    print(sweep.to_string(index=False))

    table.to_parquet(OUT / "survey_counts.parquet", index=False)
    sweep.to_parquet(OUT / "threshold_sweep.parquet", index=False)
    print(f"\nwrote {OUT}/survey_counts.parquet and threshold_sweep.parquet")


if __name__ == "__main__":
    main()
