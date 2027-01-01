# Stage 12. What the fitted L1 models put their weight on

An audit of the non-zero coefficients of the frozen L1 models: how much of the
weight sits on features that track a resistance determinant, and how much on
features that track genetic background.
Decision: [0015](../decisions/0015-ecoli-coefficient-audit.md).

Status: frozen, checked, audited and reported.

Code: `bin/coefficient_audit.py` 1.0.1. Env: `.venv` on the workstation. The
coefficients were never stored with the frozen task records, so every audited
model is fitted again from the frozen split and must reproduce the record it
came from before any weight of it is read.

```bash
cd "$REPO"
DS=datasets/ecoli_research_v1
OUT=$DS/coefficient_audit_v1
CFG=benchmark/cohorts/ecoli_research_v1/coefficient_audit_v1.json
COMMON="--benchmark $DS/generalisation_v1 --decomposition $DS/error_decomposition_v1
        --population $DS/population_20261015 --baseline $DS/genotype_baseline_20261024
        --outdir $OUT --config $CFG"
```

### 12.1 Freeze the design

```bash
.venv/bin/python bin/coefficient_audit.py freeze $COMMON
```

Output: `$CFG`, config 1.0.0, SHA-256
`e7d25d22e9461a5c89bed4302ca0195945ce6d52f496b2e45cf522c6e74905a1`, holding the
hashes of the four inputs it reads, the four fields a refit has to reproduce,
the phi cut of 0.5 and the minimum of 20 training carriers for a sequence type.
Check: nothing is computed by this step. The benchmark config it points at is
`benchmark/cohorts/ecoli_research_v1/generalisation_v1.json`, not the cohort
config, which lacks a benchmark version and makes the loader stop.

### 12.2 Check the inputs and the audit scope

```bash
.venv/bin/python bin/coefficient_audit.py check $COMMON
```

Output: `$OUT/audited_fits.tsv` and `$OUT/coefficient_audit_manifest.json`.
Check: 169 fits, 120 random folds and 49 country holdout folds, over 24
antimicrobials; 419,872 kept k-mers in 271,797 matrix columns, of which only
251 carry a sampled k-mer that lies inside a detected determinant, over 214
determinants. That is the reason the audit does not rest on position alone.

### 12.3 Audit the fits

```bash
.venv/bin/python bin/coefficient_audit.py run $COMMON --workers 3
```

Output: `$OUT/fits/<task_id>.json`, one record per audited fit with every
non-zero column, its coefficient, the determinants whose sampled k-mers fall in
it, and its strongest phi against a determinant and against a sequence type;
plus `$OUT/run_record.json`.
Check: `{"audited_fits": 169, "counts": {"success": 169}}`, so every refit
reproduced the C, the retained column count, the vocabulary hash and the
non-zero count of its frozen record; a single mismatch stops the stage.
Notes: the stage resumes, so a fit already on disk is counted as reused and not
repeated. Both phi vectors are 0/1 int8, and the dot product of two of them
accumulates in int8 and wraps above 127 co-carriers, which is why the
coefficient is computed in int64. Running one fit per process and three in
parallel gives the same records.

### 12.4 Report

```bash
.venv/bin/python bin/coefficient_audit.py report $COMMON
```

Output: `$OUT/weight_shares_by_fit.tsv` (169 rows),
`$OUT/weight_shares_by_drug.tsv` (41 rows, each drug by split strategy),
`$OUT/largest_weights.tsv` (the 20 largest weights of each fit with their
annotation) and `$OUT/summary.json`.
Check: no phi in `largest_weights.tsv` exceeds 1, the bound of the coefficient;
`positional_drug_columns_used` is 1,253, the sum over fits of columns lying
inside a drug-relevant determinant, so one column counts once per fit that
keeps it.
Output: median share of positive weight on determinant-tracking columns 0.6392
for the acquired-gene drugs against 0.1837 for the fluoroquinolones on the
random folds, and 0.6383 against 0.2018 on the country holdouts; the
lineage-tracking share stays between 0.0068 and 0.0136 in all four groups.

### 12.5 Check that the audit does not depend on the worker pool

```bash
SER=$OUT/serial_check
mkdir -p $SER
cp $OUT/audited_fits.tsv $OUT/coefficient_audit_manifest.json $SER/
for t in common__nalidixic_acid__random__fold1 common__gentamicin__random__fold1 \
         common__cefazolin__country__USA common__ciprofloxacin__random__fold3; do
  .venv/bin/python bin/coefficient_audit.py run $COMMON --outdir $SER --workers 1 --only $t
done
python3 -I scripts/runbook/compare_outputs.py $SER/fits $OUT/fits
```

Output: four fit records rebuilt one at a time in a single process.
Check: `4 same, 0 DIFFERENT, 0 not rebuilt`, so the per-column attribution does
not depend on how the work was spread over processes. `--only` is a substring
filter and takes one value, so the loop runs it once per task.

### 12.6 Publish the tables

```bash
B=benchmark/cohorts/ecoli_research_v1/coefficient_audit_v1
mkdir -p $B
cp $OUT/weight_shares_by_fit.tsv $OUT/weight_shares_by_drug.tsv $OUT/largest_weights.tsv \
   $OUT/audited_fits.tsv $OUT/summary.json $OUT/coefficient_audit_manifest.json \
   $OUT/run_record.json $B/
gzip -nf $B/largest_weights.tsv $B/weight_shares_by_fit.tsv
(cd $B && shasum -a 256 $(ls | grep -v SHA256SUMS) > SHA256SUMS)
```

Output: 8 files. The per-fit records under `$OUT/fits` stay local.
Check: `(cd $B && shasum -a 256 -c SHA256SUMS)` reports every file as OK.
