# 07 Representation sensitivity

The frozen benchmark tasks refitted with k-mers four times denser (R1,
scaled 50), the known-mutation indicators on the original k-mers (R2, from
stage 06), both together (R3) and a permuted control (R3_permuted). Guide:
[docs/ecoli-representation-sensitivity.md](../ecoli-representation-sensitivity.md).
Decision: [0011](../decisions/0011-ecoli-representation-sensitivity.md).

Code: design frozen at amrscan-dev `518222c574df` (here `132aa8995112`),
R1 selected at `a00cd62bfe58` (here `a261cbf98cd8`), final code in
amrscan-dev PR #24 (here `aca759b`), builder
`bin/representation_sensitivity.py` 1.0.0. Envs: `.venv` on the workstation;
`.venv-gadi` on Gadi from `scripts/gadi/representation_sensitivity/setup_env.sh`
(same requirements, sourmash 4.9.4 and scikit-learn 1.7.2). Reconstructed
from `benchmark/cohorts/ecoli_research_v1/representation_sensitivity_v1/run_record.json`.

```bash
cd "$REPO"
DS=datasets/ecoli_research_v1
OUT=$DS/representation_sensitivity_v1
COMMON="--benchmark $DS/generalisation_v1 --decomposition $DS/error_decomposition_v1 --outdir $OUT"
```

### 7.1 Check the inputs (workstation)

```bash
.venv/bin/python bin/representation_sensitivity.py check $COMMON
```

Check: 1,069 tasks match the frozen benchmark manifest.

### 7.2 Denser sketches (workstation)

```bash
.venv/bin/python bin/representation_sensitivity.py sketch $COMMON \
  --cache $DS/genome_cache --baseline $DS/genotype_baseline_20261024 --workers 6
```

Sketches every genome at scaled 20, from which every coarser scale is
derived. Check: 10,521 genomes verified; downsampling to scaled 200
reproduces the stage 05 sketch hash for hash for all 10,521 genomes.

### 7.3 Capture pilot (workstation)

```bash
.venv/bin/python bin/representation_sensitivity.py pilot $COMMON \
  --cache $DS/genome_cache --workers 3
```

Measures, for scaled 200, 100, 50 and 20, how many called genes and mutations
the k-mers capture. Check: the scaled 200 feature space equals stage 05 and
there are 0 capture mismatches.

### 7.4 Fit pilot (Gadi)

Copy code and inputs to the Gadi checkout, then submit one job per scale.
Gadi work goes in `/scratch/<project>/$USER/Projects/amrscan-ecoli-shift`;
`qn73` stands for the project.

```bash
export GADI_DIR=/scratch/qn73/$USER/Projects/amrscan-ecoli-shift
scripts/gadi/representation_sensitivity/sync_to_gadi.sh
# on Gadi, in $GADI_DIR
scripts/gadi/representation_sensitivity/setup_env.sh
for s in 200 100 50 20; do
  qsub -P qn73 -l storage=scratch/qn73 -v SCALED=$s scripts/gadi/representation_sensitivity/fitpilot.pbs
done
# back on the workstation
scripts/gadi/representation_sensitivity/sync_from_gadi.sh
```

The first submission of the four jobs failed writing its JSON because
`pilot/` did not exist on the Gadi copy (79.5 SU spent, numbers lost); the
script was fixed and the jobs resubmitted. PBS job logs, with the project code
written as qn73, are in
`benchmark/cohorts/ecoli_research_v1/representation_sensitivity_v1/logs/`.
Memory used by the second submission: 11.6, 21.8, 41.4 and 104.2 GB for
scaled 200, 100, 50 and 20.

### 7.5 Select R1 (workstation)

```bash
.venv/bin/python bin/representation_sensitivity.py select $COMMON \
  --budget benchmark/cohorts/ecoli_research_v1/representation_sensitivity_v1/budget.json
```

Output: `$OUT/selection.json` (committed copy). Check: R1 at scaled 50,
budget 1,300 SU (revised to 1,600 SU in `budget_revision.json` before any R1
fit).

### 7.6 R1 feature matrix (Gadi)

```bash
scripts/gadi/representation_sensitivity/sync_to_gadi.sh     # sends selection.json and pilot/
# on Gadi
qsub -P qn73 -l storage=scratch/qn73 -l mem=32GB,ncpus=8 -v REP=matrix scripts/gadi/representation_sensitivity/run.pbs
```

### 7.7 Refits (Gadi)

```bash
qsub -P qn73 -l storage=scratch/qn73 -N rs-R1-common -v REP=R1,WORKERS=28,MEM_GB=256,ONLY='^common__' scripts/gadi/representation_sensitivity/run.pbs
qsub -P qn73 -l storage=scratch/qn73 -N rs-R1-maximal -v REP=R1,WORKERS=28,MEM_GB=256,ONLY='^maximal__' scripts/gadi/representation_sensitivity/run.pbs
qsub -P qn73 -l storage=scratch/qn73 -N rs-R3 -v REP=R3,WORKERS=28,MEM_GB=256 scripts/gadi/representation_sensitivity/run.pbs
qsub -P qn73 -l storage=scratch/qn73 -N rs-R3_permuted -v REP=R3_permuted,WORKERS=28,MEM_GB=256 scripts/gadi/representation_sensitivity/run.pbs
```

Nodes: normalbw, 28-core Broadwell, 256 GB. Check: R1 532 common and 537
maximal tasks, R3 262, R3_permuted 262, all exit 0.

### 7.8 Platform check (Gadi)

```bash
qsub -P qn73 -l storage=scratch/qn73 -l ncpus=8,mem=72GB,walltime=06:00:00 -v WORKERS=6 scripts/gadi/representation_sensitivity/r0_platform_check.pbs
```

Refits the 532 common-cohort tasks of stage 05 (R0) on Gadi, as a noise
baseline between the workstation and Gadi.

### 7.9 Copy back

```bash
scripts/gadi/representation_sensitivity/sync_from_gadi.sh
```

Matrices and sketches stay on Gadi scratch.

### 7.10 Report, pairwise comparisons and platform check (workstation)

```bash
.venv/bin/python bin/representation_sensitivity.py report $COMMON \
  --population $DS/population_20261015 --baseline $DS/genotype_baseline_20261024
.venv/bin/python bin/representation_sensitivity.py pairwise $COMMON \
  --population $DS/population_20261015 --baseline $DS/genotype_baseline_20261024
.venv/bin/python scripts/ecoli_research_v1/compare_platform_runs.py \
  $DS/generalisation_v1 $OUT/R0_gadi \
  --out benchmark/cohorts/ecoli_research_v1/representation_sensitivity_v1/r0_platform_check.tsv
.venv/bin/python scripts/runbook/compare_outputs.py \
  benchmark/cohorts/ecoli_research_v1/representation_sensitivity_v1 $OUT
```

Check: tasks completed R0 532, R1 532, R2 262, R2_permuted 262, R3 262,
R3_permuted 262; 272 pairwise rows; platform check 532 of 532 tasks with
identical predictions (largest absolute probability difference 0.0). Gadi
SU: 1,154.7 for the R1 matrix, the refits and the platform check, 1,296.2
including both fit pilot submissions. On the original outputs `compare_outputs.py` gives 56 files
the same, none different.
