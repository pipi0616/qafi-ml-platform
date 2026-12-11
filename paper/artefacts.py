"""Which stored artefacts the manuscript is actually built from.

The data availability statement promises that every figure, table and number in the manuscript comes
from an intermediate artefact on disk, and that those artefacts are archived with the code. That is a
promise about a specific set of files, and the set should not be assembled by hand: a file left out
makes the archive incomplete, and a file put in by guesswork makes it larger than it needs to be while
still proving nothing.

So the set is measured. This traces the file reads of the three things that turn artefacts into the
manuscript -- the claim registry, the figure scripts and the table scripts -- and writes down what they
opened. Public inputs are excluded, because the statement pins them in ``config/sources.toml`` and the
ingestion step fetches them rather than redistributing them here; so are the figures, tables and
``results.json`` the run itself produces, which the archive would otherwise duplicate.

Run:

    uv run python paper/artefacts.py            # rewrite paper/artefacts.txt
    uv run python paper/artefacts.py --archive  # also write the tarball to upload

The list is committed so that a reader can see what the archive contains without running anything, and
so that a test can hold the size the manuscript quotes against the files on disk.
"""

from __future__ import annotations

import argparse
import builtins
import gzip
import runpy
import sys
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LIST = ROOT / "paper" / "artefacts.txt"

# Public inputs: pinned by release, DOI or accession in config/sources.toml and fetched by the
# ingestion step. Redistributing them here would be both unnecessary and, for some of them, a
# licensing question that is not ours to answer. For one it is answered: AlphaMissense's predictions are
# CC BY-NC-SA, which an archive released under the MIT licence cannot carry, so the table of its KRAS
# scores is left out although it is small and a build does open it.
#
# The prefix under data/dms/ is the fitness the authors of the PDZ3 library deposited in GEO, and it is
# no wider than that on purpose. The rest of that directory is what this repository's own pipeline
# computed from the library's reads: nobody publishes those tables, so they are artefacts, and a rule
# that excluded the whole directory once left six files a figure opens out of the archive.
INPUTS = ("data/knowledge/", "data/dms/GSE184042_", "data/sites/biolip/", "data/alphamissense/")

# Produced by the run that is being traced, so archiving them would archive the output beside its input.
OUTPUTS = ("paper/figures/", "paper/tables/", "paper/results.json", "paper/artefacts.txt")


def trace() -> list[str]:
    """Every file under the repository that building the manuscript reads."""
    import matplotlib

    matplotlib.use("Agg")

    seen: set[Path] = set()

    def note(path) -> None:
        try:
            resolved = Path(path).resolve()
        except (OSError, TypeError, ValueError):
            return
        if resolved.is_file():
            seen.add(resolved)

    plain_open, gz_open = builtins.open, gzip.open
    builtins.open = lambda f, *a, **k: (note(f), plain_open(f, *a, **k))[1]
    gzip.open = lambda f, *a, **k: (note(f), gz_open(f, *a, **k))[1]

    import pandas as pd

    for name in ("read_parquet", "read_csv", "read_json", "read_table"):
        original = getattr(pd, name)
        setattr(pd, name, lambda path, *a, _o=original, **k: (note(path), _o(path, *a, **k))[1])

    # pyarrow is also called directly, for a file's metadata, and a read that goes unseen here is a file
    # the archive silently lacks.
    import pyarrow.parquet as pq

    class TracedParquetFile(pq.ParquetFile):
        def __init__(self, source, *a, **k):
            note(source)
            super().__init__(source, *a, **k)

    pq.ParquetFile = TracedParquetFile
    for name in ("read_table", "read_metadata", "read_schema"):
        original = getattr(pq, name)
        setattr(pq, name, lambda path, *a, _o=original, **k: (note(path), _o(path, *a, **k))[1])

    read_text, read_bytes = Path.read_text, Path.read_bytes
    Path.read_text = lambda self, *a, **k: (note(self), read_text(self, *a, **k))[1]
    Path.read_bytes = lambda self, *a, **k: (note(self), read_bytes(self, *a, **k))[1]

    sys.path.insert(0, str(ROOT / "paper"))
    import results

    results.collect()

    # A figure script that keeps a derivation behind --derive is traced with it, so that the archive
    # carries what the derivation reads as well as the tables it stores. The others ignore the flag.
    argv = sys.argv
    for script in sorted((ROOT / "paper" / "figures").glob("*.py")) + [ROOT / "paper" / "tables.py"]:
        sys.argv = [str(script), "--derive"]
        try:
            runpy.run_path(str(script), run_name="__main__")
        except SystemExit:
            pass
    sys.argv = argv

    builtins.open, gzip.open = plain_open, gz_open
    Path.read_text, Path.read_bytes = read_text, read_bytes

    inside = [
        path
        for path in seen
        if (ROOT in path.parents or path.parent == ROOT)
        and ".venv" not in path.parts
        and "__pycache__" not in path.parts
        and path.suffix not in (".py", ".pyc")
    ]
    relative = sorted(str(path.relative_to(ROOT)) for path in inside)
    return [name for name in relative if not name.startswith(INPUTS) and not name.startswith(OUTPUTS)]


def size_mb(names: list[str]) -> float:
    return sum((ROOT / name).stat().st_size for name in names) / 1024 / 1024


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", action="store_true", help="write the tarball as well as the list")
    parser.add_argument("--check", action="store_true", help="fail if the committed list is out of date")
    args = parser.parse_args()

    names = trace()
    text = "\n".join(names) + "\n"

    if args.check:
        if LIST.read_text() != text:
            raise SystemExit(f"{LIST} is out of date; rerun paper/artefacts.py")
        print(f"{LIST} is up to date: {len(names)} files, {size_mb(names):.1f} MB")
        return

    LIST.write_text(text)
    print(f"wrote {LIST}: {len(names)} files, {size_mb(names):.1f} MB")

    if args.archive:
        out = ROOT.parent / f"{ROOT.name}-artefacts.tar.gz"
        with tarfile.open(out, "w:gz") as tar:
            for name in names:
                tar.add(ROOT / name, arcname=name)
        print(f"wrote {out}: {out.stat().st_size / 1024 / 1024:.1f} MB compressed")


if __name__ == "__main__":
    main()
