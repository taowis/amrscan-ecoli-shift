# Runbook

Every command used to produce the results of this study, in run order, from
the NCBI export to the manuscript PDF. Each stage file lists the commands as
they were run, the code version, the key output and how to check that a rerun
gives the same output. What was found and decided at each step is in
[docs/analysis_log/](../analysis_log/), numbered the same way.

All blocks were reconstructed from the run records committed with each stage
(`benchmark/cohorts/ecoli_research_v1/*/run_record.json`, `call_run.json`,
`build_run.json`), the stage guides in `docs/`, the script headers and the
outputs kept under `datasets/`.

## Stages

| File | Stage | Where it ran |
| --- | --- | --- |
| [01_cohort.md](01_cohort.md) | NCBI export, AST batches, snapshot, cohort build | workstation |
| [02_population.md](02_population.md) | genomes, MLST, phylogroup, holdout groups | workstation |
| [03_mapping.md](03_mapping.md) | AMRFinderPlus database and control, determinant mappings v1 and v2 | workstation |
| [04_baseline.md](04_baseline.md) | AMRFinderPlus calls, baseline builds, label QC and correction | workstation (Gadi alternative in 4.8) |
| [05_generalisation.md](05_generalisation.md) | k-mer sketches, frozen splits, 1,069 task fits, report | workstation |
| [06_error_decomposition.md](06_error_decomposition.md) | error categories, mutation audit, mutation-aware refit | workstation |
| [07_representation.md](07_representation.md) | denser k-mers, pilots, R1, R3 and R3_permuted refits | workstation and NCI Gadi |
| [08_manuscript.md](08_manuscript.md) | descriptive checks, figures, Word files, preprint PDF | workstation |
| [10_size_matched_controls.md](10_size_matched_controls.md) | size-matched random training controls for every holdout task | workstation and NCI Gadi |
| [11_gap_correlation_structure.md](11_gap_correlation_structure.md) | what the gap follows, within and across the five holdout designs | workstation |
| [12_coefficient_audit.md](12_coefficient_audit.md) | what the fitted L1 models put their weight on | workstation |
| [13_transductive_filter_check.md](13_transductive_filter_check.md) | refitting without the cohort-wide feature steps | workstation and Gadi |
| [14_label_sensitivity.md](14_label_sensitivity.md) | label and project sensitivity, two refitted arms | workstation and Gadi |
| [15_allele_capture.md](15_allele_capture.md) | allele-level capture in the beta-lactamase families | workstation |
| [16_model_family.md](16_model_family.md) | a second and a third model family | workstation and Gadi |
| [17_harmonised_breakpoints.md](17_harmonised_breakpoints.md) | labels re-derived from the MIC values under one standard | workstation and Gadi |

All commands of the stage files in one file, in run order, with the step
numbers as comments: [all_commands.sh](all_commands.sh). It is generated
from the stage files with `python3 scripts/runbook/extract_commands.py` and
is for reading alongside them; it is not meant to be run as one script,
because some steps are manual, some run on Gadi and some are alternatives.

## Workflow

```mermaid
flowchart TD
  ncbi[NCBI Pathogen Detection export] --> s01[01 cohort<br/>ast_census_20261012/processed]
  s01 --> s02[02 population<br/>genome_cache, population_20261015]
  db[AMRFinderPlus db 2026-08-07.1] --> s03[03 controls, mappings v1 and v2]
  ext[ResFinder and PointFinder tables] --> s03
  s02 --> s04[04 calls and baseline<br/>amrfinder_calls, genotype_baseline_20261024]
  s03 --> s04
  s01 --> s04
  s04 --> s05[05 generalisation<br/>generalisation_v1]
  s02 --> s05
  s05 --> s06[06 error decomposition<br/>error_decomposition_v1]
  s04 --> s06
  s05 --> s07[07 representation<br/>representation_sensitivity_v1]
  s06 --> s07
  s05 --> s08[08 manuscript]
  s06 --> s08
  s07 --> s08
```

| Stage | Reads | Writes (under `datasets/ecoli_research_v1/` unless stated) | Committed copy |
| --- | --- | --- | --- |
| 01 | NCBI export (`datasets/ncbi_ast_manual/`) | `ast_census_20261012/` | `cohort_config.json` |
| 02 | 01 `processed/` | `genome_cache/`, `population_20261015/` | `genome_manifest.tsv`, `genome_fetch_log.jsonl` |
| 03 | AMRFinderPlus database, ResFinder, PointFinder | `datasets/amrfinderplus-db/`, control directory | `benchmark/mappings/` |
| 04 | 01, 02, 03 | `amrfinder_calls_4.2.7_db2026-08-07.1/`, `genotype_baseline_*` | `genotype_baseline_20261018/`, `genotype_baseline_20261024/` |
| 05 | 02, 04 (20261024) | `generalisation_v1/` | `generalisation_v1/` |
| 06 | 02, 04, 05, calls | `error_decomposition_v1/` | `error_decomposition_v1/`, `benchmark/mappings/ecoli_amr_mechanisms_v1.tsv` |
| 07 | 02, 04, 05, 06 | `representation_sensitivity_v1/` (matrices stay on Gadi) | `representation_sensitivity_v1/` |
| 08 | committed tables of 05 to 07, some files under `datasets/` | `manuscript/microbial_genomics/` | Word files, figures, preprint PDF |

Each stage checks the hashes of what it reads and stops if an input differs
from the one it was built against.

## The analysis ran inside the AMRScan repository

Until the study was moved to this repository it lived in the private
AMRScan development repository (`taowis/amrscan-dev`). Three things follow
from that.

1. **Commit hashes.** The run records name commits of `amrscan-dev`. The move
   rewrote history, so the same commits have different hashes here. The table
   below gives both; use the right-hand column with `git checkout` in this
   repository.

   | amrscan-dev | this repository | what it is |
   | --- | --- | --- |
   | `a39b39ec8f35` | `9bbfc4014404` | cohort census builder (code of stage 01) |
   | `397329bf8244` | `e56ef2a10dea` | evaluation design decisions (decision 0001) |
   | `6b126fc15f38` | `5826ccc27cff` | code of the AMRFinderPlus calls and the first baseline build |
   | `9f1b742c5c98` | `bcc79951797b` | code of the corrected baseline build |
   | `18031d8d6b51` | `6077208f1a44` | code of the generalisation benchmark run |
   | `6024a4f15751` | `b84ef97e4056` | error decomposition design frozen |
   | `518222c574df` | `132aa8995112` | representation sensitivity design frozen |
   | `a00cd62bfe58` | `a261cbf98cd8` | resource pilot recorded and R1 at scaled 50 selected |

   The full mapping can be rebuilt by matching author time and subject:
   `git log --all --format='%at|%s|%H'` in both repositories.

2. **PR numbers.** The stage guides refer to the pull requests of
   `amrscan-dev` that built each stage. They are not the pull requests of this
   repository.

   | amrscan-dev PR | stage | merge commit here |
   | --- | --- | --- |
   | #4 | AMRFinderPlus validation cohort and caller control | `725744e` |
   | #5 | cohort census (01) | `652daaf` |
   | #6 | population structure (02) | `03cf4ae` |
   | #7 | determinant baseline (03, 04) | `42de12d` |
   | #8 | assembly list and genome hashes (02) | `287247e` |
   | #14 | generalisation benchmark (05) | `30f1412` |
   | #15 | error decomposition (06) | `7e3ed54` |
   | #24 | representation sensitivity (07) | `aca759b` |
   | #23, #28, #31, #32, #45, #47 | manuscript (08) | `5140bcd`, `997f9ef`, `4663771`, `48ae436`, `82f9763`, `9189f85` |

3. **AMRScan code.** The study imports three AMRScan modules
   (`ast_dataset.py`, `genome_dataset.py`, `amrscan.py`). When the analysis
   ran they were in `bin/` of the same repository; here they come from the
   submodule `vendor/amrscan` at release v2.1.0. Compared with the versions
   that ran, v2.1.0 differs only in ways that do not change any output used
   here: `ast_dataset.py` reads its policy file from `ingestion/` instead of
   `training/ingestion/` (same file), `genome_dataset.py` gains a
   `samplesheet` subcommand, and `amrscan.py call` gains an optional
   `--expected-sha256` check. The study scripts themselves are unchanged
   apart from the import path of these modules.

## One-time setup

```bash
export REPO="$PWD/amrscan-ecoli-shift"
git clone --recurse-submodules https://github.com/taowis/amrscan-ecoli-shift.git "$REPO"
cd "$REPO"

# Python for every stage except the external tools
python3.12 -m venv .venv
.venv/bin/pip install -r environment/generalisation-benchmark.txt
.venv/bin/python -m unittest discover -s tests -p 'test_*.py'

# MLST and Clermont typing (stage 02); exact packages of the original run
conda create -p "$REPO/.conda/population" --file environment/locks/population-structure-osx-arm64.explicit.txt
# on another platform: conda env create -p "$REPO/.conda/population" -f environment/population-structure.yml

# AMRFinderPlus 4.2.7 (stages 03, 04); exact packages of the original run
conda create -p "$REPO/.conda/amrfinder" --file environment/locks/amrfinderplus-4.2.7-osx-arm64.explicit.txt
# on another platform: conda env create -p "$REPO/.conda/amrfinder" -f vendor/amrscan/environment/amrfinderplus.yml
"$REPO/.conda/amrfinder/bin/amrfinder" --version     # 4.2.7

# manuscript build (stage 08)
.venv/bin/pip install -r environment/manuscript.txt  # and pandoc 3.x on PATH
```

The lock files are for macOS ARM64, where the analysis ran. All data go under
`$REPO/datasets/`, which is not committed (see `data/README.md`). The full
set is about 80 GB.

## Two ways to replay

- **Exact replay.** Start from the archived NCBI export and the AST batches
  of the original run (`datasets/ncbi_ast_manual/` and
  `datasets/ecoli_research_v1/ast_census_20261012/raw`). Every later stage
  checks the hashes of the stage before it and stops on any difference, and
  `scripts/runbook/compare_outputs.py` compares each rebuilt stage with the
  committed copy.
- **Fresh replay.** Run 1.1 and 1.2 against the live NCBI service. The index
  changes every day, so counts will differ and the hash checks in later stages
  will stop the run. Use new output directory names and treat the result as a
  new snapshot, not a reproduction.

## Checking a rebuilt stage

```bash
.venv/bin/python scripts/runbook/compare_outputs.py \
    benchmark/cohorts/ecoli_research_v1/<stage> datasets/ecoli_research_v1/<stage>
```

The script compares every file listed in the committed `SHA256SUMS` by
content: gzip files after decompression and JSON files without their
timestamp fields, because the gzip header and the `generated_at` field change
on every run, and it ignores the fields that name the code that wrote a file
(`code_commit`, `builder_sha256`), which differ between amrscan-dev and this
repository. Job logs and run records are not compared. Run on the outputs of
the original run it gives, for `genotype_baseline_20261018`,
`genotype_baseline_20261024`, `generalisation_v1`, `error_decomposition_v1`
and `representation_sensitivity_v1`: 14, 14, 25, 27 and 56 files the same and
none different.
