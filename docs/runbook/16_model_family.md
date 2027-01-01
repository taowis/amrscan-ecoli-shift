# Stage 16. A second and a third model family

The published study fits one model family. This stage fits two more, an
L2-penalised logistic regression and LightGBM gradient-boosted trees, on the
same frozen tasks, the same feature matrix and the same inner selection rule,
so that the generalisation gap can be compared across families rather than
read off one penalty. The published L1 family is refitted here as well and has
to reproduce its published numbers before any comparison is made.
Decision: [0018](../decisions/0018-ecoli-second-model-family.md).

Status: complete.

Code: `bin/model_family.py` 1.0.0, on top of `bin/generalisation_benchmark.py`
1.2.0, whose fitting block gained a family switch, and `bin/label_sensitivity.py`
1.0.0, whose gap and correlation code this stage reuses unchanged. Env:
`.venv-model-family`, the pins of the published benchmark environment plus
LightGBM 4.7.0, built on the workstation and again at the national facility.

```bash
cd "$REPO"
DS=datasets/ecoli_research_v1
OUT=$DS/model_family_v1
CFG=benchmark/cohorts/ecoli_research_v1/model_family_v1.json
```

### 16.1 Build the environment on the workstation

```bash
python3.12 -m venv .venv-model-family
.venv-model-family/bin/pip install --upgrade pip
.venv-model-family/bin/pip install -r environment/model-family.txt
.venv-model-family/bin/python -c "import sklearn, lightgbm; print(sklearn.__version__, lightgbm.__version__)"
```

Output: `1.7.2 4.7.0`.
Check: numpy, scipy, scikit-learn and sourmash are pinned to the versions the
published benchmark environment uses, so a difference in the refitted L1 family
cannot come from the solver stack.

### 16.2 Freeze the design

```bash
.venv-model-family/bin/python bin/model_family.py freeze \
  --benchmark $DS/generalisation_v1 --decomposition $DS/error_decomposition_v1 \
  --representation $DS/representation_sensitivity_v1 --outdir $OUT --config $CFG \
  --population $DS/population_20261015 --baseline $DS/genotype_baseline_20261024
```

Output: `$CFG`, config 1.0.0, SHA-256
`96c4a2590e10717557224817e41a74d791d81e30f9f938f7350eafc76f9b34a6`, holding the
hashes of the frozen inputs, the three family definitions and the published
values the stage must reproduce.
Check: nothing is computed by this step.

### 16.3 Check the inputs and the frozen task scope

```bash
.venv-model-family/bin/python bin/model_family.py check \
  --benchmark $DS/generalisation_v1 --decomposition $DS/error_decomposition_v1 \
  --representation $DS/representation_sensitivity_v1 --outdir $OUT --config $CFG \
  --population $DS/population_20261015 --baseline $DS/genotype_baseline_20261024
```

Output: `$OUT/model_family_manifest.json` and `$OUT/task_scope.tsv`, 532 rows.
Check: 532 published tasks across 24 antimicrobials (random 120, random_cluster
120, lineage 120, project 95, country 49, geography 15, temporal 13), training
sizes 161 to 7,512, and every split hash equal to the frozen manifest. The
stage stops on any difference.

### 16.4 Copy the stage to the national facility and build its environment

```bash
GADI_DIR=/scratch/qn73/$USER/Projects/amrscan-ecoli-shift \
  scripts/gadi/model_family/sync_to_gadi.sh
# on a login node, from the repository root there
scripts/gadi/model_family/setup_env.sh
.venv-model-family/bin/python bin/model_family.py check \
  --benchmark $DS/generalisation_v1 --decomposition $DS/error_decomposition_v1 \
  --representation $DS/representation_sensitivity_v1 --outdir $OUT --config $CFG \
  --population $DS/population_20261015 --baseline $DS/genotype_baseline_20261024
```

Output: `$OUT/logs/gadi_environment.txt`, and the same `task_scope.tsv`.
Check: `lightgbm==4.7.0`, `numpy==2.3.3`, `scikit-learn==1.7.2`,
`scipy==1.16.2`, the workstation pins exactly, and the same 532 tasks with the
same strategy counts. The published feature matrix is not copied again; the
upstream hashes confirm the one already there.

### 16.5 Measure the fit cost

```bash
qsub -P qn73 -l storage=scratch/qn73 scripts/gadi/model_family/pilot.pbs
```

Output: the job log, one line per fitted task with its wall time and peak
memory. The job reached the four-hour limit before the last two LightGBM tasks
were fitted and was killed, so no `fit_pilot.json` was written; the measured
lines are in the analysis log. Nothing else is left behind and the full runs
start from an empty fits directory.
Check: peak memory stays near 10.6 GiB per fit for the published family, which
is the quantity the full run has to be sized against.

### 16.6 Fit each family

One job per family, resumable: a task with a valid checkpoint is reused, so a
job that runs out of wall time is resubmitted unchanged. `MEM_GB` turns on the
memory pacing, which starts a task only while the memory estimated for the
running tasks stays under three quarters of the node.

```bash
qsub -P qn73 -l storage=scratch/qn73 -l walltime=05:00:00 -N mf-l1 \
  -v FAMILY=l1,WORKERS=28,MEM_GB=256 scripts/gadi/model_family/run.pbs
qsub -P qn73 -l storage=scratch/qn73 -l walltime=20:00:00 -N mf-l2 \
  -v FAMILY=l2,WORKERS=28,MEM_GB=256 scripts/gadi/model_family/run.pbs
qsub -P qn73 -l storage=scratch/qn73 -l walltime=36:00:00 -N mf-lgbm \
  -v FAMILY=lightgbm,WORKERS=28,MEM_GB=256 scripts/gadi/model_family/run.pbs
```

Output: `$OUT/families/<family>/fits/tasks/` and
`$OUT/families/<family>/run_record.json` for each family.
Check: 532 successful fits per family and no resource failure.

### 16.7 Copy the fits back

```bash
GADI_DIR=/scratch/qn73/$USER/Projects/amrscan-ecoli-shift \
  scripts/gadi/model_family/sync_from_gadi.sh
```

Output: 1,596 fit records and prediction tables under `$OUT/families`.
Check: 532 records for each of the three families, every one with status
success.

### 16.8 Report

```bash
.venv-model-family/bin/python bin/model_family.py report \
  --benchmark $DS/generalisation_v1 --decomposition $DS/error_decomposition_v1 \
  --representation $DS/representation_sensitivity_v1 --outdir $OUT --config $CFG \
  --population $DS/population_20261015 --baseline $DS/genotype_baseline_20261024
```

Output: `$OUT/gap_by_family.tsv` (252 rows), `$OUT/gap_comparison.tsv` (84),
`$OUT/family_contrast.tsv` (12), `$OUT/correlations.tsv` (6),
`$OUT/selected_parameters.tsv` (1,596) and `$OUT/summary.json`.
Check: the refitted published family reproduces all 84 pairs of
`generalisation_drop.tsv` on the pooled holdout AUROC and the gap to six
decimals, and returns both published correlations, 0.656653 and -0.181352. The
stage stops before any comparison on a difference.

### 16.9 Platform check

The three smallest tasks of each family are set aside, refitted on the
workstation and compared with the facility's copies.

```bash
W=$(mktemp -d)
RE='common__(cefazolin__country__USA|cefazolin__project__PRJNA809394|cefepime__country__USA)$'
for a in l1 l2 lightgbm; do
  mkdir -p $W/$a
  for t in cefazolin__country__USA cefazolin__project__PRJNA809394 cefepime__country__USA; do
    mv $OUT/families/$a/fits/tasks/common__$t.tsv $OUT/families/$a/fits/tasks/common__$t.json $W/$a/
  done
  .venv-model-family/bin/python bin/model_family.py run \
    --benchmark $DS/generalisation_v1 --decomposition $DS/error_decomposition_v1 \
    --representation $DS/representation_sensitivity_v1 --outdir $OUT --config $CFG \
    --population $DS/population_20261015 --baseline $DS/genotype_baseline_20261024 \
    --family $a --workers 3 --only "$RE"
  for t in cefazolin__country__USA cefazolin__project__PRJNA809394 cefepime__country__USA; do
    cmp $W/$a/common__$t.tsv $OUT/families/$a/fits/tasks/common__$t.tsv || echo "$a $t differs"
  done
done
```

Output: nine fits repeated, three per family.
Check: the published family and LightGBM are byte-identical on all six tables.
The L2 family is not: probabilities differ by at most 1.3e-3 and pooled AUROC
by at most 2.6e-5, with one predicted label changing out of 2,359 in one task.
The facility's copies are then put back so that every fit in the published
tables comes from one run, and the report is run again; only `finished_at`
changes.

### 16.10 Publish the tables

```bash
B=benchmark/cohorts/ecoli_research_v1/model_family_v1
mkdir -p $B
cp $OUT/gap_by_family.tsv $OUT/gap_comparison.tsv $OUT/correlations.tsv \
   $OUT/family_contrast.tsv $OUT/selected_parameters.tsv $OUT/task_scope.tsv \
   $OUT/summary.json $OUT/model_family_manifest.json $B/
for a in l1 l2 lightgbm; do cp $OUT/families/$a/run_record.json $B/run_record_$a.json; done
gzip -nf $B/gap_by_family.tsv $B/selected_parameters.tsv $B/task_scope.tsv \
  $B/run_record_l1.json $B/run_record_l2.json $B/run_record_lightgbm.json
(cd $B && shasum -a 256 $(ls | grep -v SHA256SUMS) > SHA256SUMS)
```

Output: 11 files, 144 KB. The 1,596 fit records stay out of the repository.
Check: `(cd $B && shasum -a 256 -c SHA256SUMS)` reports every file as OK.
