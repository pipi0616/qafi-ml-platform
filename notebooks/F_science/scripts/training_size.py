"""How much of the corpus the published two-energy model is actually fitted on.

The paper describes restricting the readout to paired proteins as a choice about the readout. It is
not only that: the rows handed to ``energy.fit`` are the rows the whole network is trained on, so the
restriction removes most of the human corpus from training as well. A reviewer pointed out that the
manuscript never stated the resulting size. It should, so it is measured here rather than asserted.

Writes data/mavedb_paired/training_size.parquet.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, "src")
sys.path.insert(0, str(Path(__file__).parent))

from paired_train import OUT, training_frame  # noqa: E402

from qafi_core import energy  # noqa: E402


def main() -> None:
    rows, _, _, published, _ = training_frame()
    human = rows[rows.kind != energy.DDG]
    fitted = rows[(rows.kind == energy.DDG) | rows.protein.isin(published)]
    fitted_human = fitted[fitted.kind != energy.DDG]
    frame = pd.DataFrame(
        [
            {
                "what": "human DMS rows available",
                "rows": len(human),
                "proteins": human.protein.nunique(),
            },
            {
                "what": "human DMS rows the published model is fitted on",
                "rows": len(fitted_human),
                "proteins": fitted_human.protein.nunique(),
            },
            {
                "what": "mega-scale kcal/mol rows, which every configuration keeps",
                "rows": int((rows.kind == energy.DDG).sum()),
                "proteins": int(rows.loc[rows.kind == energy.DDG, "protein"].nunique()),
            },
            {
                "what": "all rows the published model is fitted on",
                "rows": len(fitted),
                "proteins": fitted.protein.nunique(),
            },
        ]
    )
    frame["share of the human corpus"] = frame.rows / len(human)
    print(frame.round(3).to_string(index=False))
    frame.to_parquet(OUT / "training_size.parquet", index=False)
    print(f"\nwrote {OUT}/training_size.parquet")


if __name__ == "__main__":
    main()
