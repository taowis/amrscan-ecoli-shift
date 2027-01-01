# 09 Move out of the AMRScan repository

The study was built and run inside the AMRScan development repository and
then moved to this repository with its history. Checked while writing the
runbook:

- The commit hashes in the run records are amrscan-dev hashes. The move
  rewrote history, so all eight recorded commits exist here under other
  hashes; they were matched by author time and subject, and the table is in
  the runbook README. The pull request numbers in the stage guides are
  amrscan-dev pull requests.
- The three AMRScan modules the study imports now come from the submodule at
  release v2.1.0. Against the versions that ran, v2.1.0 changes the policy
  file path of `ast_dataset.py` (same file), adds a `samplesheet` subcommand
  to `genome_dataset.py` and an optional `--expected-sha256` check to
  `amrscan.py call`. None of these touches an output used here.
- The study code is unchanged since the runs apart from one import line per
  script, with two exceptions: two edits to `bin/ecoli_cohort.py` that change
  no table (1.6), and the label-correction feature of `bin/genotype_baseline.py`,
  which is why the uncorrected baseline cannot be rebuilt exactly (4.5).
- Rebuilt with the code here from the original inputs: cohort 13 of 13
  files the same, population 17 of 17, mappings v1 and v2 and the mechanism
  catalogue byte for byte, corrected baseline 14 of 14. The benchmark, error
  decomposition and representation stages were not rerun (they need the
  feature matrices and, for stage 07, Gadi); their original outputs match the
  committed tables (25, 27 and 56 files).
- Four local data directories in this checkout are symbolic links into the
  amrscan-dev checkout: the AMRFinderPlus database, the caller control, the
  AMRScan validation calls and the archived NCBI export. They have to be
  copied before that checkout is removed.
- The conda package lists of the original runs were in `datasets/` only; they
  are now committed in `environment/locks/`.

## Comparing rebuilt outputs

A plain SHA-256 comparison of a rebuilt stage with the original reports
differences that are not differences of content, so `compare_outputs.py`
was written for the replay checks. Problems met while setting it up:

- gzip files carry the time they were written in their header, and the JSON
  summaries carry `generated_at` and similar fields, so every rebuild differs
  by hash. Files are compared after decompression and without time fields.
- Manifests record the commit and the builder hash (`code_commit`,
  `builder_sha256`). These differ between amrscan-dev and this repository
  even when the code is the same apart from an import line, so they are
  ignored too.
- Some files listed in a committed `SHA256SUMS` are not themselves committed
  because they are large (for example the endpoint table). For these the
  rebuilt file is checked against the listed hash.
- The committed copy of the representation stage is laid out differently
  from the output directory (for example `R1_benchmark/` against `R1/`, and
  `tables/`), so files are also matched by a unique file name.
- The committed PBS job logs have the project code replaced and are not
  results, so `logs/` and the run records are not compared.

With these rules the original outputs of every stage compare equal to the
committed copies, and the rebuilt stages of 1.6, 2.5, 3.4, 3.5, 4.5 and 6.1
compare equal to the originals.

## One list of all commands

`docs/runbook/all_commands.sh` collects the command blocks of the stage
files in run order. It is generated from the stage files and a test fails if
it falls out of date, so the stage files remain the place to edit.
