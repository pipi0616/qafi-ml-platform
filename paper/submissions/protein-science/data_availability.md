# Data availability statement

Every input is public and is fetched by the repository's own ingestion step from the version pinned in
`config/sources.toml`: MaveDB's release, ProteinGym, the Tsuboyama mega-scale stability set, AlphaFold
structures, a Swiss-Prot release, BioLiP, the Protein Data Bank entries listed with the drug pockets, and
ESM-2 650M at a fixed Hugging Face revision. No input is redistributed here and none needs to be, since
the pinned version is what the scripts fetch.

Every figure, table and number in the manuscript is produced from an intermediate artefact on disk, and
those artefacts — the per-variant predictions, the per-fold cross-validation results, the per-pocket
ranks, the orientation and exclusion tables, the survey's score-set listing — are the layer a reader
needs in order to check a figure without a GPU or a week of compute. They are archived with the code
rather than regenerated on trust: the 65 files that rendering the manuscript and
building its figures and tables actually open, 42 MB of which
41 MB is Parquet, listed in `paper/artefacts.txt` and deposited at
the release DOI below.

The code is at https://github.com/pipi0616/qafi-ml-platform under the MIT licence, and the release this manuscript was
produced from, with those artefacts attached, is archived at *(to fill in: archived release DOI)*.

The manuscript itself is in the repository as a template whose numbers are placeholders, with the script
that fills them from the registry. Rendering it is the fastest way to check that a number in the text is
the number in the artefact, and it fails rather than guessing if an artefact is missing.

All novel components are open source.
