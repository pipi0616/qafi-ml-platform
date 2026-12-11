# Data availability statement

Every input is public. Those that are released in versions are pinned in `config/sources.toml` and
fetched by the repository's own ingestion step: MaveDB's bulk release, ProteinGym, the Tsuboyama
mega-scale stability set with the split published for ThermoMPNN, the AlphaFold human proteome, the
UniProt reference proteome with its Swiss-Prot annotations, ESM-2 650M at a fixed Hugging Face revision,
AlphaMissense's predictions and the supplementary energies of Galpern et al. Three are read where their
publishers keep them, by the notebooks and scripts that use them: BioLiP, which is updated weekly and
carries no version, the Protein Data Bank entries listed with the drug pockets, and the migalastat
amenability table of Benjamin et al. No input is redistributed here.

Every figure, table and number in the manuscript is produced from an intermediate artefact on disk, and
those artefacts — the per-variant predictions, the per-fold cross-validation results, the per-pocket
ranks, the orientation and exclusion tables, the survey's score-set listing — are the layer a reader
needs in order to check a figure without a GPU or a week of compute. They are archived with the code
rather than regenerated on trust: the 66 files that rendering the manuscript and
building its figures and tables actually open, 42 MB of which
41 MB is Parquet, listed in `paper/artefacts.txt` and deposited at
the release DOI below. The archive is also what fixes the one input that carries no version: the tables
derived from BioLiP in it are the ones the figures were drawn from. One table a build opens is left out,
the AlphaMissense scores for KRAS, because those predictions are distributed under a non-commercial
licence; it is extracted from the pinned release instead.

The code is at https://github.com/pipi0616/qafi-ml-platform under the MIT licence, and the release this manuscript was
produced from, with those artefacts at the paths the scripts read them from, is archived on
Zenodo as release v1.1.0 (https://doi.org/10.5281/zenodo.25086470, the DOI that covers every release).
The repository also carries the trained weights and a worked example, with sample input and expected
output, that scores every substitution of a protein.

The manuscript itself is in the repository as a template whose numbers are placeholders, with the script
that fills them from the registry. Rendering it is the fastest way to check that a number in the text is
the number in the artefact, and it fails rather than guessing if an artefact is missing.

All novel components are open source.
