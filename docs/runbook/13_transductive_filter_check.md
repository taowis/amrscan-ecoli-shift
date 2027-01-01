# Stage 13. Refitting without the cohort-wide feature steps

Every common-cohort task refitted on a presence matrix built without the
cohort-wide prune and without the merge of identical presence patterns, to
measure whether either step changed a reported number.
Decision: [0016](../decisions/0016-ecoli-transductive-filter-check.md).

Status: complete.

Code: `bin/transductive_filter_check.py` 1.0.1. Env: `.venv` on the workstation
for the matrix, the pilot and the report; `.venv-gadi` at the national facility
for the fits. The frozen splits are reused unchanged and a task whose split hash
has moved stops the stage.

```bash
cd "$REPO"
DS=datasets/ecoli_research_v1
OUT=$DS/transductive_filter_check_v1
CFG=benchmark/cohorts/ecoli_research_v1/transductive_filter_check_v1.json
COMMON="--benchmark $DS/generalisation_v1 --representation $DS/representation_sensitivity_v1
        --outdir $OUT --config $CFG"
FITS="--population $DS/population_20261015 --baseline $DS/genotype_baseline_20261024"
```

### 13.1 Freeze the design

```bash
.venv/bin/python bin/transductive_filter_check.py freeze $COMMON
```

Output: `$CFG`, config 1.0.0, SHA-256
`6f9ba37204cdefa0ee362099c08a1f851ae51d028ddfe7ac74cd93f7b39201d7`, holding the
hashes of the eight frozen inputs it reads and the matrix rules: both prune
thresholds at zero and the merge of identical presence patterns switched off.
Check: nothing is computed by this step. A threshold of one would still drop the
features carried by all 10,521 genomes, so the prune is switched off with zero.

### 13.2 Check the inputs and the task scope

```bash
.venv/bin/python bin/transductive_filter_check.py check $COMMON $FITS
```

Output: `$OUT/task_scope.tsv` and `$OUT/transductive_filter_check_manifest.json`.
Check: 532 tasks over 24 antimicrobials, by strategy random 120,
random_cluster 120, lineage 120, project 95, country 49, geography 15,
temporal 13, which is every common-cohort row of `fold_metrics.tsv`; training
sizes from 161 to 7,512; every task has a successful frozen fit whose split hash
equals the one rebuilt here. The published matrix it is compared against holds
921,736 observed features, 419,872 kept and 271,797 columns over 252,981,846
non-zero entries.

### 13.3 Build the alternative presence matrix

Reads the frozen sketches again, so no genome is downloaded or sketched.

```bash
.venv/bin/python bin/transductive_filter_check.py matrix $COMMON
```

Output: `$OUT/matrix` (about 1.0 GB, not committed) and its
`feature_manifest.json`.
Check: 10,521 rows, all 921,736 observed features kept as 921,736 columns, so
nothing was pruned and nothing was merged, over 263,732,146 non-zero entries.
The stage stops unless the row count and the observed feature count equal the
published matrix's and the column count equals the kept feature count. Against
the published matrix this is 3.39 times the columns and 4.2% more non-zero
entries. Peak memory 13.7 GB, against 5.8 GB for the published build.

### 13.4 Copy code and inputs to Gadi

Gadi work goes in `/scratch/<project>/$USER/Projects/amrscan-ecoli-shift`;
`qn73` stands for the project. The alternative matrix is built on the
workstation and sent, because the fits read it and nothing else produces it.

```bash
export GADI_DIR=/scratch/qn73/$USER/Projects/amrscan-ecoli-shift
scripts/gadi/transductive_filter_check/sync_to_gadi.sh
# on Gadi, in $GADI_DIR
scripts/gadi/transductive_filter_check/setup_env.sh
```

Output: the checkout on Gadi, about 1.4 GB, and `.venv-gadi` with the stage 07
packages, scikit-learn 1.7.2 as on the workstation.
Check: the matrix arrives at 1,017 MB and `$OUT/task_scope.tsv` and the config
keep the SHA-256 they had on the workstation.

### 13.5 Measure what one fit needs (Gadi)

Four tasks spanning the training size range, fitted one at a time, each in its
own child process so that the record holds that fit's own peak memory.

```bash
# on Gadi, in $GADI_DIR
qsub -P qn73 -l storage=scratch/qn73 scripts/gadi/transductive_filter_check/pilot.pbs
```

Output: `$OUT/pilot/fit_pilot.json` and the four fits under `$OUT/pilot/tasks`.
Check: 7 cpus, 6 minutes, 0.92 SU. Peak memory rises from 1.14 GB at 161
training isolates to 11.20 GB at 7,512, and the fits take 3.4 s to 160 s. The
packing rate the run uses is the largest ratio of peak memory to training size
plus 10%, which is 7.95 MB per training isolate.

### 13.6 Refit every task (Gadi)

Resumable: a fit with a valid checkpoint is reused, so a job that runs out of
walltime is simply resubmitted.

```bash
# on Gadi, in $GADI_DIR
qsub -P qn73 -l storage=scratch/qn73 -v WORKERS=28,MEM_GB=256 \
  scripts/gadi/transductive_filter_check/run.pbs
```

Output: `$OUT/fits/tasks`, two files per task, and `$OUT/run_record.json`.
Check: exit status 0, 532 of 532 fits successful and none failed, walltime
3 h 14 min, 19.1 core-hours, peak memory 34.9 GB of the 256 GB requested,
114.91 SU. The run record pins the config, the task scope and the matrix
manifest of this stage.

### 13.7 Copy the fits back and compare

```bash
export GADI_DIR=/scratch/qn73/$USER/Projects/amrscan-ecoli-shift
scripts/gadi/transductive_filter_check/sync_from_gadi.sh
# the pilot record as well, which the sync script leaves on Gadi
rsync -a --relative "gadi-dm.nci.org.au:$GADI_DIR/./$OUT/pilot" ./
.venv/bin/python bin/transductive_filter_check.py report $COMMON $FITS
```

Output: `$OUT/auroc_comparison.tsv` (532 fold rows, 132 pooled rows, 84 gap
rows) and `$OUT/summary.json`. The fits are 17 MB over 1,064 files.
Check: the stage stops unless every recomputed published fold AUROC equals
`fold_metrics.tsv` and every recomputed published pooled holdout AUROC equals
`generalisation_drop.tsv`, both to six decimals; all 532 and all 84 agree.
Check: 532 successful fits, 522 distinct split hashes, the ten repeats being
the country and project holdouts that select the same isolates because a
country's isolates for that drug all come from one BioProject.
Check: the rebuilt fits keep 1.40 times as many features (p05 1.20, p95 1.49),
and the AUROC moves by a median of 0.000 (p05 -0.0029, p95 0.0026).

### 13.8 Publish the tables

```bash
B=benchmark/cohorts/ecoli_research_v1/transductive_filter_check_v1
mkdir -p $B
cp $OUT/auroc_comparison.tsv $OUT/task_scope.tsv $OUT/summary.json \
   $OUT/transductive_filter_check_manifest.json $OUT/run_record.json \
   $OUT/pilot/fit_pilot.json $B/
gzip -nf $B/auroc_comparison.tsv $B/task_scope.tsv $B/run_record.json
(cd $B && shasum -a 256 $(ls | grep -v SHA256SUMS) > SHA256SUMS)
```

Output: 7 files, 112 KB. The per-fit records under `$OUT/fits` and the
alternative matrix stay out of the repository.
Check: `(cd $B && shasum -a 256 -c SHA256SUMS)` reports every file as OK.
