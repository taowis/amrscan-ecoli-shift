# 06 Error decomposition

Each benchmark error placed against its resistance determinant, whether the
k-mer features encode it and whether training contained it, and a
mutation-aware refit on the frozen splits. Guide:
[docs/ecoli-domain-shift-error-decomposition.md](../ecoli-domain-shift-error-decomposition.md).
Decision: [0008](../decisions/0008-ecoli-error-decomposition.md).

Code: design frozen at amrscan-dev `6024a4f15751` (here `b84ef97e4056`);
the corrections made after freezing are listed in decision 0008 and the run
record; final code in amrscan-dev PR #15 (here `7e3ed54`), builder
`bin/error_decomposition.py` 1.0.0. Env: `.venv`. Reconstructed from
`benchmark/cohorts/ecoli_research_v1/error_decomposition_v1/run_record.json`.

```bash
cd "$REPO"
DS=datasets/ecoli_research_v1
OUT=$DS/error_decomposition_v1
BENCH=$DS/generalisation_v1
POP=$DS/population_20261015
BASE=$DS/genotype_baseline_20261024
```

### 6.1 Mechanism catalogue

```bash
.venv/bin/python bin/error_decomposition.py catalogue
git status --short benchmark/mappings
```

Output: `benchmark/mappings/ecoli_amr_mechanisms_v1.tsv`, 43,890 rows (5,428
genes, 63 point mutations), SHA-256
`c41ae6fd10e4d09716d040e0cdd0b212cda60d497892b44c19d84764da03eb34`.
Check: `git status` prints nothing; a rerun gives the committed file byte for
byte.

### 6.2 Freeze the drug groups and the augmentation plan

```bash
.venv/bin/python bin/error_decomposition.py freeze --benchmark $BENCH --outdir $OUT
```

Output: `$OUT/error_decomposition_manifest.json`, `augmentation_plan.json`.
Check: 7 high-loss, 4 intermediate and 13 stable antimicrobials.

### 6.3 Read the AMRFinderPlus calls

```bash
.venv/bin/python bin/error_decomposition.py calls \
  --calls $DS/amrfinder_calls_4.2.7_db2026-08-07.1 --outdir $OUT
```

Check: 10,521 isolates, all success; 99,319 AMR calls; 36,524 known-mutation
rows. Every call set passes the genome-hash check.

### 6.4 Representation audit

```bash
.venv/bin/python bin/error_decomposition.py audit \
  --benchmark $BENCH --cache $DS/genome_cache --outdir $OUT --workers 3
```

Checks whether the sampled k-mers of each genome cover each called gene and
mutation. Resumable from `$OUT/audit_checkpoint.jsonl`.
Check: 10,521 genomes verified; 80,486 gene calls and 16,680 mutation calls
audited; genes 79,882 captured, 516 not represented, 88 partially
represented.

### 6.5 Error context

```bash
.venv/bin/python bin/error_decomposition.py context \
  --benchmark $BENCH --population $POP --baseline $BASE \
  --ast $DS/ast_census_20261012/processed --outdir $OUT
```

Check: 1,030,746 prediction rows over 1,069 tasks; 980,240 correct.

### 6.6 Mutation-aware refit

```bash
.venv/bin/python bin/error_decomposition.py augment \
  --benchmark $BENCH --population $POP --baseline $BASE --outdir $OUT
```

Refits the planned tasks on the frozen splits with the known-mutation
indicators added, and with a permuted control. Resumable; a task is reused
only if its split hash still matches. Peak memory about 6.9 GB.
Check: 262 tasks per variant, 524 succeeded, 0 failed.

### 6.7 Report

```bash
.venv/bin/python bin/error_decomposition.py report \
  --benchmark $BENCH --population $POP --baseline $BASE --outdir $OUT
.venv/bin/python scripts/runbook/compare_outputs.py \
  benchmark/cohorts/ecoli_research_v1/error_decomposition_v1 $OUT
```

Output: committed in `benchmark/cohorts/ecoli_research_v1/error_decomposition_v1/`
with `SHA256SUMS`; `prediction_error_context.tsv.gz` (about 76 MB), the
per-call tables, the audit checkpoint and the augmented predictions stay in
`$OUT`. Check: 50,506 errors; on the original outputs 27 files the same,
none different.
