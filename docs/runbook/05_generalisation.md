# 05 Generalisation benchmark

k-mer models for 24 antimicrobials under random, random-cluster, lineage,
country, project, USA-to-other and temporal splits: 1,069 frozen tasks and
1,030,746 test predictions. Guide:
[docs/ecoli-generalisation-benchmark.md](../ecoli-generalisation-benchmark.md).
Decisions: [0001](../decisions/0001-ecoli-evaluation-design.md),
[0007](../decisions/0007-ecoli-generalisation-benchmark.md).

Code: amrscan-dev `18031d8d6b51` (here `6077208f1a44`), builder
`bin/generalisation_benchmark.py` 1.0.0. Env: `.venv`
(`environment/generalisation-benchmark.txt`, Python 3.12). The original run
used one worker on an Apple M4 with 16 GB. Reconstructed from
`benchmark/cohorts/ecoli_research_v1/generalisation_v1/run_record.json`.

```bash
cd "$REPO"
DS=datasets/ecoli_research_v1
OUT=$DS/generalisation_v1
COMMON="--population $DS/population_20261015 --baseline $DS/genotype_baseline_20261024 --outdir $OUT"
```

### 5.1 Sketch every genome

```bash
.venv/bin/python bin/generalisation_benchmark.py sketch $COMMON --cache $DS/genome_cache
```

Checks every genome against its SHA-256 before sketching. Resumable.
Output: `$OUT/sketches/`, `$OUT/genome_verification.json` (committed copy).
Check: 10,521 genomes verified.

### 5.2 Feature matrix

```bash
.venv/bin/python bin/generalisation_benchmark.py matrix $COMMON
```

Output: `$OUT/` feature matrix (about 1 GB, not committed),
`feature_manifest.json`. Check: 10,521 rows, 921,736 observed features,
419,872 kept, 271,797 patterns, 252,981,846 non-zero entries. Peak memory
about 5.8 GB.

### 5.3 Freeze the splits

```bash
.venv/bin/python bin/generalisation_benchmark.py freeze $COMMON
```

Output: `$OUT/benchmark_manifest.json` with one `task_split_sha256` per task.
Check: 1,069 feasible tasks, 72 not feasible; on the same inputs `freeze`
gives the same `task_split_sha256` values as the committed manifest, and
`run` and `report` stop if any task differs.

### 5.4 Fit every task

```bash
.venv/bin/python bin/generalisation_benchmark.py run $COMMON --workers 1
```

The 28 amoxicillin-clavulanic acid tasks of the common cohort were run first
as a pilot and reviewed for leakage and split behaviour before the rest;
their checkpoints were reused, not refitted. The run record does not keep the
pilot command; `--only` (a regular expression on task IDs) selects a subset
of tasks in this way. The run is resumable: one restart
reused 600 checkpointed tasks after rebuilding and checking every split
against the frozen manifest. Peak memory about 7.0 GB.
Check: 1,069 tasks succeeded, 0 failed.

### 5.5 Report

```bash
.venv/bin/python bin/generalisation_benchmark.py report $COMMON
```

Output: `$OUT/predictions.tsv.gz` (1,030,746 rows, about 13 MB, SHA-256
`63b1a2c0039f661a9a31002e6c84355c14a4c02c4f31e00b124dc566895c0ce0` in the
original run) and the summary tables, committed in
`benchmark/cohorts/ecoli_research_v1/generalisation_v1/` with `SHA256SUMS`.

```bash
.venv/bin/python scripts/runbook/compare_outputs.py \
  benchmark/cohorts/ecoli_research_v1/generalisation_v1 $OUT
```

Check on the original outputs: 25 files the same, none different.
