"""The drug-pocket test again, against a null that knows the residues are neighbours.

The Mann-Whitney test the chapter uses compares a pocket's residues with the rest of that protein and
treats the pocket's five to eighteen residues as that many independent draws. They are not: a pocket is
the most spatially correlated set of positions one could pick, its residues touch each other and share
a burial regime, and the rest of this paper is careful to resample whole positions for exactly this
kind of reason. So the p-values are over-confident, and the honest comparator is a null that draws
*patches* rather than residues.

For each pocket this draws random compact patches of the same size from the same protein -- a seed
residue and its nearest neighbours by alpha-carbon distance -- and asks how often such a patch ranks as
far towards the functionally costly end as the pocket does. It is a stricter test than the published
one by construction, because what it compares against now shares the pocket's spatial structure.

Writes data/sites/pocket_spatial_null.parquet.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, "src")

OUT = Path("data/sites")
STRUCTURES = Path("data/structures")


def alpha_carbons(path: Path) -> pd.DataFrame:
    """Residue number and alpha-carbon coordinates from an AlphaFold model."""
    rows = []
    with path.open() as handle:
        for line in handle:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                rows.append(
                    {
                        "position": int(line[22:26]),
                        "x": float(line[30:38]),
                        "y": float(line[38:46]),
                        "z": float(line[46:54]),
                    }
                )
    return pd.DataFrame(rows).drop_duplicates("position")


def main() -> None:
    pockets = pd.read_parquet(OUT / "drug_pockets.parquet")
    if "p_spatial" in pockets and pockets.p.round(6).equals(pockets.p_spatial.round(6)):
        raise SystemExit("drug_pockets.parquet's p column holds the spatial p; rerun fig_site_map.py first")
    # The pockets are ranked inside their own proteins, which are not the 118 of the site map; the
    # chapter keeps their per-position costs in a separate table and this has to read the same one.
    positions = pd.read_parquet(OUT / "pocket_targets.parquet")
    # Where a position sits in its own protein's ranking by functional cost, 0 = most costly.
    positions["percentile"] = positions.groupby("uniprot_id").func_cost.rank(pct=True)

    out = []
    for row in pockets.itertuples():
        protein = row.uniprot_id
        model = STRUCTURES / f"AF-{protein}-F1-model_v6.pdb"
        mine = positions[positions.uniprot_id == protein]
        if not model.exists() or mine.empty:
            print(f"  {row.pocket}: no structure or no map, skipped")
            continue
        coordinates = alpha_carbons(model).merge(mine, on="position")
        if len(coordinates) < 50:
            print(f"  {row.pocket}: only {len(coordinates)} mapped residues, skipped")
            continue
        size = int(pockets.loc[row.Index, "pocket residues"])
        points = coordinates[["x", "y", "z"]].to_numpy()
        percentiles = coordinates.percentile.to_numpy()

        # One draw: a seed residue and the size-1 residues nearest to it in space.
        distances = np.linalg.norm(points[:, None, :] - points[None, :, :], axis=-1)
        order = np.argsort(distances, axis=1)[:, :size]
        # Every residue is a seed, so the null is the complete set of compact patches of this size in
        # this protein rather than a sample of them. That makes the p exact and gives it a resolution
        # of one patch in the protein's length, which sampling would only approximate.
        drawn = np.median(percentiles[order], axis=1)

        observed = float(row.percentile)
        out.append(
            {
                "pocket": row.pocket,
                "kind": row.kind,
                "listed in advance": bool(pockets.loc[row.Index, "listed in advance"]),
                "residues": size,
                "observed percentile": observed,
                "random patch median": float(np.median(drawn)),
                "patches": int(len(drawn)),
                "p spatial": float(np.mean(drawn <= observed)),
                # The residue-level p, read from the column that holds only that. An earlier version
                # read a column the figure later overwrote, so this number depended on run order.
                "p as published": float(row.p),
            }
        )

    table = pd.DataFrame(out)
    if table.empty:
        raise SystemExit("no pocket could be tested; check the structures and the ranking table")
    listed = table[table["listed in advance"]]
    print("\n=== drug pockets against a null that draws compact patches, not residues ===")
    print(table.round(3).to_string(index=False))
    print(
        f"\npre-listed pockets significant as published: {int((listed['p as published'] < 0.05).sum())}"
        f" of {len(listed)}; against the spatial null: {int((listed['p spatial'] < 0.05).sum())}"
    )
    table.to_parquet(OUT / "pocket_spatial_null.parquet", index=False)
    print(f"wrote {OUT}/pocket_spatial_null.parquet")


if __name__ == "__main__":
    main()
