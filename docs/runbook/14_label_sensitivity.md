# Stage 14. Label and project sensitivity

Two arms refitted from scratch to ask what this study would have reported if
the inverted-label project had been left out of the cohort, and if its labels
had never been corrected. Both arms re-derive the drug tiers, the cohort and
the splits; the feature matrix and the per-task filter are unchanged.
Decision: [0017](../decisions/0017-ecoli-label-sensitivity.md).

Status: complete.

Code: `bin/label_sensitivity.py` 1.0.0, on top of `bin/generalisation_benchmark.py`
1.1.0, whose endpoint loader gained an option to return every drug so that an
arm can recompute the tiers itself. Env: `.venv` on the workstation for the
freeze, the checks, the task derivation, the report and the platform check;
`.venv-gadi` at the national facility for the fits.

```bash
cd "$REPO"
DS=datasets/ecoli_research_v1
OUT=$DS/label_sensitivity_v1
CFG=benchmark/cohorts/ecoli_research_v1/label_sensitivity_v1.json
COMMON="--benchmark $DS/generalisation_v1 --decomposition $DS/error_decomposition_v1
        --outdir $OUT --config $CFG"
FITS="--population $DS/population_20261015 --baseline $DS/genotype_baseline_20261024"
```

### 14.1 Freeze the design

```bash
.venv/bin/python bin/label_sensitivity.py freeze $COMMON \
  --representation $DS/representation_sensitivity_v1 $FITS
```

Output: `$CFG`, config 1.0.0, SHA-256
`d270d9cb66d3ded38c3b9c05e7e2d66b9dee3d9fc06b8a864bddec968024d2c4`, holding the
hashes of the frozen inputs it reads, the two arm definitions and the published
values the stage must reproduce before it compares anything.
Check: nothing is computed by this step.

### 14.2 Check the inputs and reproduce the published values

```bash
.venv/bin/python bin/label_sensitivity.py check $COMMON \
  --representation $DS/representation_sensitivity_v1 $FITS
```

Output: `$OUT/label_sensitivity_manifest.json` and
`$OUT/published_variables.tsv`, 84 drug and holdout pairs.
Check: 532 published tasks are found (lineage 120, random 120, random_cluster
120, country 49, project 95, geography 15, temporal 13) and every one of the 84
pairs matches the committed tables to six decimals on the pooled holdout AUROC,
the comparator AUROC, the gap, the unseen mechanism fraction and the lineage
shift. The two correlations come back as 0.656653 and -0.181352, the published
values exactly. The stage stops here on any difference.

### 14.3 Derive each arm's plan, cohort and splits

```bash
.venv/bin/python bin/label_sensitivity.py tasks $COMMON $FITS
```

Output: `$OUT/plan_comparison.tsv` and, for each arm,
`$OUT/arms/<arm>/task_scope.tsv`.
Check: `excluded` gives 107,912 study-drug endpoints over 8,057 isolates and 513
tasks (country 39, project 86, lineage 120, random 120, random_cluster 120,
geography 15, temporal 13), 24 antimicrobials, no tier change, every task id
also present in the published run; 19 published ids are absent, all of them
project holdouts of the excluded project or country holdouts of Pakistan,
Thailand and Zambia. `original_labels` gives 113,143 endpoints over 8,194
isolates and 548 tasks, 25 antimicrobials, of which 532 are in the published run
and 16 are new. Each task passes the leakage checks and the cross-validation
reconciliation, and the split hashes are distinct bar the structural repeats
noted in stage 13.

### 14.4 Build the environment at the national facility

```bash
# on the workstation
GADI_DIR=/scratch/qn73/$USER/Projects/amrscan-ecoli-shift \
  scripts/gadi/label_sensitivity/sync_to_gadi.sh
# on Gadi, in $GADI_DIR
scripts/gadi/label_sensitivity/setup_env.sh
```

Output: the stage code, the config, the manifests and both task scopes at the
facility, and `.venv-gadi` reporting "environment ready".
Check: scikit-learn 1.7.2, the same version as the workstation. The published
presence matrix is already there from stage 10 and is not sent again.

### 14.5 Fit each arm

```bash
# on Gadi, in $GADI_DIR, once per arm
qsub -P qn73 -l storage=scratch/qn73 -v ARM=excluded,WORKERS=28,MEM_GB=256 \
  scripts/gadi/label_sensitivity/run.pbs
qsub -P qn73 -l storage=scratch/qn73 -v ARM=original_labels,WORKERS=28,MEM_GB=256 \
  scripts/gadi/label_sensitivity/run.pbs
```

Output: `$OUT/arms/<arm>/fits/tasks`, two files per task, and
`$OUT/arms/<arm>/run_record.json`.
Check: both jobs exit 0 with no failed fit. `excluded` 513 of 513, walltime
1 h 03 min, 22.3 core-hours, peak memory 137 GB of the 256 GB requested.
`original_labels` 548 of 548, walltime 1 h 10 min, 25.5 core-hours, peak memory
139 GB. Together about 660 SU. Each run record refuses to start unless the arm's
rebuilt task digests equal its task scope.

### 14.6 Copy the fits back

```bash
GADI_DIR=/scratch/qn73/$USER/Projects/amrscan-ecoli-shift \
  scripts/gadi/label_sensitivity/sync_from_gadi.sh
```

Output: 1,061 fit records and prediction tables under `$OUT/arms`, 34 MB.
Check: 513 and 548 records, each with status success.

### 14.7 Report

```bash
.venv/bin/python bin/label_sensitivity.py report $COMMON $FITS
```

Output: `$OUT/gap_comparison.tsv`, `$OUT/correlations.tsv` and
`$OUT/summary.json`.
Check: the published values are reproduced again before any comparison. The
`excluded` arm shares all 84 pairs with the published run, the
`original_labels` arm 84 of its 85. Gap shift on the shared pairs: median 0.000
and largest absolute 0.078 for `excluded`, median +0.007 and largest +0.325 for
`original_labels`.

### 14.8 Platform check

The run stage reads its task scope from its own output directory, so the plan
files are copied into the check directory first.

```bash
P=$OUT/platform_check
mkdir -p $P/arms/excluded $P/arms/original_labels
cp $OUT/label_sensitivity_manifest.json $OUT/plan_comparison.tsv \
   $OUT/published_variables.tsv $P/
for a in excluded original_labels; do cp $OUT/arms/$a/task_scope.tsv $P/arms/$a/; done
.venv/bin/python bin/label_sensitivity.py run --benchmark $DS/generalisation_v1 \
  --config $CFG --outdir $P --arm excluded --only ceftiofur --workers 3 $FITS
.venv/bin/python bin/label_sensitivity.py run --benchmark $DS/generalisation_v1 \
  --config $CFG --outdir $P --arm original_labels --only kanamycin --workers 3 $FITS
python3 -I scripts/runbook/compare_outputs.py $P/arms/excluded/fits $OUT/arms/excluded/fits
python3 -I scripts/runbook/compare_outputs.py $P/arms/original_labels/fits \
   $OUT/arms/original_labels/fits
```

Output: 31 fits repeated on the workstation, 15 per arm plus the single fit kept
from the smoke test.
Check: all 31 prediction tables are byte-identical to the facility's. The
metrics records differ only in `finished_at`, `seconds` and `max_rss_bytes`;
AUROC, C, the feature counts, the non-zero coefficients and the split hashes
agree.

### 14.9 Publish the tables

```bash
B=benchmark/cohorts/ecoli_research_v1/label_sensitivity_v1
mkdir -p $B
cp $OUT/gap_comparison.tsv $OUT/correlations.tsv $OUT/plan_comparison.tsv \
   $OUT/published_variables.tsv $OUT/summary.json \
   $OUT/label_sensitivity_manifest.json $B/
for a in excluded original_labels; do
  cp $OUT/arms/$a/task_scope.tsv $B/task_scope_$a.tsv
  cp $OUT/arms/$a/run_record.json $B/run_record_$a.json
done
gzip -nf $B/gap_comparison.tsv $B/published_variables.tsv \
  $B/task_scope_excluded.tsv $B/task_scope_original_labels.tsv \
  $B/run_record_excluded.json $B/run_record_original_labels.json
(cd $B && shasum -a 256 $(ls | grep -v SHA256SUMS) > SHA256SUMS)
```

Output: 11 files, 124 KB. The 1,061 fit records stay out of the repository.
Check: `(cd $B && shasum -a 256 -c SHA256SUMS)` reports every file as OK.
