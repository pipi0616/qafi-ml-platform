"""CRX shares a homeodomain with proteins the model trains on. Does holding them out change CRX?

The locked split groups a protein with its relatives, but CRX arrived later: the survey of MaveDB found
it after the split had been written, and it was added to the test side without being re-grouped. A
reviewer asked the obvious question. This finds every training protein related to CRX under the same
homology rule used everywhere else, refits the readout without them, and re-evaluates CRX.

Writes data/mavedb_paired/crx_homologues.parquet.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, "src")
sys.path.insert(0, str(Path(__file__).parent))

from paired_train import OUT, SEEDS, evaluate_paired_test, training_frame  # noqa: E402

from qafi_core import energy, validation  # noqa: E402

CRX = "O43186"


def main() -> None:
    sequences = pd.read_parquet("data/models/train_sequences.parquet").set_index("uniprot_id").sequence
    crx = (
        sequences.get(CRX)
        or pd.read_parquet("data/models/proteome_sequences.parquet").set_index("uniprot_id").sequence[CRX]
    )

    rows, vectors, titles, published, added = training_frame()
    trained_on = sorted(set(rows.protein))
    relatives = [
        name
        for name in trained_on
        if name != CRX and name in sequences.index and validation.related(crx, sequences[name])
    ]
    readout_proteins = sorted(set(rows[(rows.kind != energy.DDG)].protein) & set(published))
    print(f"CRX has {len(relatives)} relatives among the {len(trained_on)} proteins the model trains on:")
    print("  " + ", ".join(relatives))
    print(
        f"of which in the {len(readout_proteins)} paired proteins that fit the readout: "
        f"{sorted(set(relatives) & set(readout_proteins)) or 'none'}"
    )

    pd.DataFrame(
        {"protein": relatives, "in_the_fit": [name in readout_proteins for name in relatives]}
    ).to_parquet(OUT / "crx_relatives.parquet", index=False)

    out = []
    for name, dropped in [("as published", []), ("CRX relatives held out", relatives)]:
        keep = rows[~rows.protein.isin(dropped)]
        readout = keep[(keep.kind == energy.DDG) | keep.protein.isin(published)]
        models = [energy.fit(readout, vectors, energy.FEATURES, seed=s) for s in SEEDS]
        paired = evaluate_paired_test(f"crx_{len(dropped)}", models, titles)
        crx_rows = paired[paired.protein == "CRX"].assign(configuration=name)
        out.append(crx_rows)
        print(f"\n=== {name}: readout fitted on {readout.protein.nunique()} proteins ===")
        print(crx_rows.round(3).to_string(index=False))

    result = pd.concat(out, ignore_index=True)
    result.to_parquet(OUT / "crx_homologues.parquet", index=False)
    print(f"\nwrote {OUT}/crx_homologues.parquet")


if __name__ == "__main__":
    main()
