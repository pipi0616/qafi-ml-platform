# Data availability statement

Every input is public. Those that are released in versions are pinned in `config/sources.toml` and
fetched by the repository's own ingestion step: MaveDB's bulk release, ProteinGym, the Tsuboyama
mega-scale stability set with the split published for ThermoMPNN, the AlphaFold human proteome, the
UniProt reference proteome with its Swiss-Prot annotations, ESM-2 650M at a fixed Hugging Face revision,
AlphaMissense's predictions, the supplementary energies of Galpern et al., and the sequencing reads of
the PSD95-PDZ3 library with the fitness deposited for them (GEO GSE184042), which the repository's
pipeline recomputes with DiMSum. Three are read where their
publishers keep them, by the notebooks and scripts that use them: BioLiP, which is updated weekly and
carries no version, the Protein Data Bank entries listed with the drug pockets, and the migalastat
amenability table of Benjamin et al. No input is redistributed here.

Every figure, table and number in the manuscript is produced from an intermediate artefact on disk, and
those artefacts — the per-variant predictions, the per-fold cross-validation results, the per-pocket
ranks, the orientation and exclusion tables, the survey's score-set listing, the fitness recomputed from
one library's reads — are the layer a reader needs in order to check a figure without a GPU or a week
of compute. They are archived with the code rather than regenerated on trust: every file that computing
the manuscript's numbers and building its figures and tables opens, apart from public inputs, which is
74 files and 45 MB, 41 MB of it
Parquet, listed in `paper/artefacts.txt` and deposited at the release DOI below.

Three public inputs are opened as well, and are fetched rather than archived. Recomputing the numbers
reads the pinned Swiss-Prot flat file and the fitness deposited with the PDZ3 library. It also reads the
AlphaMissense scores for KRAS, which could not be archived in any case, because the predictions are
distributed under a non-commercial licence. The figures and the tables are built from the archive
alone. BioLiP is the one input that
carries no version, and the archive is what fixes it: Fig. 3 is drawn, and its numbers are quoted, from
the tables derived from the copy used here, and the file itself is read only if those tables are
derived again.

The code is at https://github.com/pipi0616/qafi-ml-platform under the MIT licence, and the release this manuscript was
produced from, with those artefacts at the paths the scripts read them from, is archived on
Zenodo as release v1.1.0 (https://doi.org/10.5281/zenodo.25086470, the DOI that covers every release).
The repository also carries the trained weights and a worked example, with sample input and expected
output, that scores every substitution of a protein.

The manuscript itself is in the repository as a template whose numbers are placeholders, with the script
that fills them from the registry. Rendering it is the fastest way to check that a number in the text is
the number in the artefact, and it fails rather than guessing if an artefact is missing.

All novel components are open source.
