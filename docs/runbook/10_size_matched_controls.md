# 10 Size-matched random training controls

How much of each common-cohort holdout gap a random split of the same training
size reproduces, on the holdout's own test isolates. Asked for by both round 1
reports. Decision: [0013](../decisions/0013-ecoli-size-matched-controls-v2.md),
which supersedes [0012](../decisions/0012-ecoli-size-matched-controls.md).

Status: the first design ran and was found degenerate (step 10.1); the second
design is frozen and every step of it has run, from the plan to the report and
the platform check.

Code: `bin/size_matched_controls.py` 2.0.0. Envs: `.venv` on the workstation
for the plan and the report; `.venv-gadi` on Gadi for the fits, built by
`scripts/gadi/size_matched_controls/setup_env.sh` from the same requirements as
stage 07 (scikit-learn 1.7.2).

```bash
cd "$REPO"
DS=datasets/ecoli_research_v1
OUT=$DS/size_matched_controls_v2
CFG=benchmark/cohorts/ecoli_research_v1/size_matched_controls_v2.json
COMMON="--benchmark $DS/generalisation_v1 --decomposition $DS/error_decomposition_v1
        --representation $DS/representation_sensitivity_v1 --outdir $OUT --config $CFG"
BUILDS="--population $DS/population_20261015 --baseline $DS/genotype_baseline_20261024"
```

### 10.1 The superseded first design

Kept because it ran and because its result is what made the second design
necessary. The first design drew a control training set from the drug's
eligible isolates minus the holdout's test isolates, and the commands were the
same five with `size_matched_controls_v1.json` and `$DS/size_matched_controls_v1`
in place of the paths above.

Output: 292 tasks, 20 draws each, a draw summary with SHA-256
`68d920bfdac688e614600991048f5772af7fd47c84233dfd9358fe513b8ac9e7`, and two
fits of the smallest task.
Finding: the pool left after removing a task's test isolates equals that task's
own training set, for all 292 tasks, so every draw reproduced the holdout and
the residual gap was zero by construction. Analysis log 10.3 and 10.4. Nothing
from this design is reported, and its outputs are left where they are.

### 10.2 Freeze the second design

The configuration is written and committed before any fit, with the upstream
hashes read from the frozen stages.

```bash
.venv/bin/python bin/size_matched_controls.py freeze $COMMON
```

Output: `benchmark/cohorts/ecoli_research_v1/size_matched_controls_v2.json`,
config 2.0.0, SHA-256
`d56c03018eda80e68d5da4788863457f9c19ac4669e7842b0ba8f614bc84150e`.
Check: the upstream entries it shares with `representation_sensitivity_v1.json`
are identical; the new ones cover the two drop tables, the fold metrics, the
representation config and the stage 07 fit pilot.

### 10.3 Check the inputs

```bash
.venv/bin/python bin/size_matched_controls.py check $COMMON $BUILDS
```

Output: `$OUT/size_matched_controls_manifest.json`.
Check: 292 common-cohort holdout tasks are found (120 lineage, 49 country, 95
project, 15 geography, 13 temporal) over 24 antimicrobials, their training
sizes run from 161 to 7,512 isolates, every drug has five random comparator
folds, and every task's split hash matches the benchmark manifest.

### 10.4 Plan the controls

No model is fitted here and no test phenotype is read. Each holdout task is
classified by its training-size deficit against its drug's random folds, and
the control targets are listed.

```bash
.venv/bin/python bin/size_matched_controls.py plan $COMMON $BUILDS
```

Output: `$OUT/task_scope.tsv` (SHA-256
`5f3287195f3ff33f2db27cbafc8d3859af1025fffeed7204d51fe4eba38fcbe4`) and
`$OUT/targets.tsv` (SHA-256
`09f6f3c1ea3bece438af5ed5aad72b8ad1129b50addf2e5eb2f1cf6cc36ca9f7`).
Check: 192 of the 292 tasks have no size deficit and are not fitted; 100 are
deficient, of which 41 can have both their size and their class balance
matched and 59 cannot; the plan holds 94 `size_only` and 41
`size_and_balance` targets, 13,500 fits in all.
Check: every rebuilt control training set holds exactly its target's isolate
count, and its resistant count where the variant matches balance, is drawn only
from its random fold's own training isolates, never reaches into that fold's
test isolates, and carries a distinct seed and a distinct split hash: 13,500
of each.

### 10.5 Copy code and inputs to Gadi

Gadi work goes in `/scratch/<project>/$USER/Projects/amrscan-ecoli-shift`;
`qn73` stands for the project.

The feature matrix is 972 MB and a copy of it from stage 07 is already on Gadi
in the earlier checkout, so it is copied there rather than sent again; the
upstream check then confirms it is the right one.

```bash
export GADI_HOST=$USER@gadi-dm.nci.org.au
export GADI_DIR=/scratch/qn73/$USER/Projects/amrscan-ecoli-shift
# on Gadi: start the checkout and take the feature matrix from the stage 07 one
ssh $USER@gadi.nci.org.au 'set -e
  D=/scratch/qn73/$USER/Projects/amrscan-ecoli-shift
  mkdir -p $D/datasets/ecoli_research_v1/generalisation_v1
  cp -a /scratch/qn73/$USER/Projects/amrscan-dev/datasets/ecoli_research_v1/generalisation_v1/matrix \
     $D/datasets/ecoli_research_v1/generalisation_v1/'
# back on the workstation
scripts/gadi/size_matched_controls/sync_to_gadi.sh
# on Gadi, in $GADI_DIR
scripts/gadi/size_matched_controls/setup_env.sh
```

Output: the checkout on Gadi, about 1.1 GB, and `.venv-gadi` with the stage 07
packages.
Check: `$OUT/targets.tsv`, `$OUT/task_scope.tsv` and the config arrive with the
SHA-256 they had on the workstation, and the copied
`matrix/feature_manifest.json` is `ec85fc5c1916e7894e1732851dccc79b600ea861c4df4531c97c1d6b05b9b15f`,
the hash the config pins.
Check: one fit repeated on Gadi before the jobs were submitted,
`size_and_balance__cefazolin__n161__r98__fold1__draw00`, gave a prediction file
byte for byte identical to the workstation's, with the same split hash, 73,937
features and 64 non-zero coefficients.

### 10.6 Fit the controls (Gadi)

The 13,500 fits are split by variant so that a failure does not cost the whole
run, and the finished fits of an earlier submission are reused. `MEM_GB` turns
on the memory packing of stage 07; the stage 07 fit pilot puts the largest
target at about 10 GB, so the fits pack 26 to a node.

```bash
# on Gadi, in $GADI_DIR
mkdir -p $OUT/logs
for v in size_only size_and_balance; do
  qsub -P qn73 -l storage=scratch/qn73 \
    -v VARIANT=$v,WORKERS=28,MEM_GB=256 \
    -o $OUT/logs/smc_$v.log \
    scripts/gadi/size_matched_controls/run.pbs
done
qstat -u $USER
```

Output: `$OUT/fits/tasks/` with one metrics record and one prediction file per
fit, 27,000 files and 445 MB, and one `$OUT/run_record_<variant>.json` per
variant with the per-fit status, peak memory and the config, plan and input
hashes.
Output: two jobs, one per variant, 28 cores and 256 GB each. `size_only` ran
12 h 03 m for 297.8 core-hours, `size_and_balance` 3 h 57 m for 103.6
core-hours, both at 2808% of the 28 cores, with 122 GB and 144 GB of the 256 GB
in use and the largest single fit at 7.9 GB. The project's quarterly use rose
from 24.09 to 24.23 KSU, which matches the 600 SU the decision record budgeted.
Check: both jobs exited 0, all 13,500 fits carry status `success`, none is
`failed` or `resource_failed`, every fit has its prediction file, and the split
hashes are distinct within each variant (9,400 and 4,100).
Note: the first submission wrote both variants' records to one
`run_record.json`, so only the variant that finished second survived. The stage
now writes one record per variant, and the two records were rebuilt from the
finished fits without refitting (`counts` reused 9,400 and 4,100).

### 10.7 Copy the results back

```bash
# back on the workstation
scripts/gadi/size_matched_controls/sync_from_gadi.sh
```

Output: 27,000 files and 445 MB under `$OUT/fits/tasks/`.
Check: both run records list the config SHA-256 of 10.2
(`d56c03018eda80e68d5da4788863457f9c19ac4669e7842b0ba8f614bc84150e`), the
targets SHA-256 of 10.4
(`09f6f3c1ea3bece438af5ed5aad72b8ad1129b50addf2e5eb2f1cf6cc36ca9f7`) and the
pinned feature manifest hash.

### 10.8 Report

```bash
.venv/bin/python bin/size_matched_controls.py report $COMMON $BUILDS
```

Output: `$OUT/matched_gap.tsv` (per task and pooled per drug and strategy, with
the matched-control AUROC, the matched gap, the residual gap and the size
share), `$OUT/residual_correlations.tsv` (the 84 pairs recomputed on the
residual gap) and `$OUT/summary.json`.
Check: the recomputed random and holdout AUROC of all 292 tasks and of every
complete pooled row equal the published `generalisation_drop.tsv` values to the
six decimals it is written to, so only the control is new; the 84 complete
`size_only` pooled rows cover the 84 published drug and strategy pairs; and the
published correlations come back unchanged on `delta_AUROC`.
Output: 292 fold rows, 84 complete `size_only` pooled rows, 8 complete and 28
partial `size_and_balance` pooled rows; 192 tasks with no size deficit and 100
complete. Over the 100 tasks with a deficit the median holdout gap is 0.0088,
the median matched gap 0.0004 and the median residual gap 0.0093. Recomputed on
the residual gap the correlation with the unseen-mechanism fraction is 0.627373
against the published 0.656653, and with lineage shift -0.181797 against
-0.181352.

### 10.9 Platform check

A sample of fits is repeated on the workstation and compared with the Gadi
fits, as stage 07 did for R0.

The plan is copied in first, because `run` reads the targets from its own
output directory.

```bash
mkdir -p $OUT/platform_check
cp $OUT/targets.tsv $OUT/task_scope.tsv $OUT/size_matched_controls_manifest.json \
  $OUT/platform_check/
.venv/bin/python bin/size_matched_controls.py run $COMMON $BUILDS --workers 3 \
  --variant size_and_balance --limit 20 --outdir $OUT/platform_check
python3 -I scripts/runbook/compare_outputs.py $OUT/platform_check/fits $OUT/fits
```

Output: 20 fits of `size_and_balance__amikacin__n2531__r37__fold1__draw00` to
`draw19`, all `success`.
Check: the 20 prediction files are byte for byte identical to the Gadi fits,
and the 20 metrics records differ only in `finished_at`, `seconds` and
`max_rss_bytes`; AUROC, C, features used, non-zero coefficients and the split
hash agree exactly.

### 10.10 Publish the tables

The fits stay on the local disk; the plan, the result tables and the two run
records are committed, as the earlier stages commit theirs.

```bash
B=benchmark/cohorts/ecoli_research_v1/size_matched_controls_v2
mkdir -p $B
cp $OUT/matched_gap.tsv $OUT/residual_correlations.tsv $OUT/summary.json \
  $OUT/targets.tsv $OUT/task_scope.tsv $OUT/size_matched_controls_manifest.json $B/
gzip -9 -c $OUT/run_record_size_only.json > $B/run_record_size_only.json.gz
gzip -9 -c $OUT/run_record_size_and_balance.json > $B/run_record_size_and_balance.json.gz
(cd $B && shasum -a 256 $(ls | grep -v SHA256SUMS) > SHA256SUMS)
```

Output: 9 files, 1.0 MB. The run records are gzipped because each holds one
entry per fit.
Check: `(cd $B && shasum -a 256 -c SHA256SUMS)` reports every file as OK.
