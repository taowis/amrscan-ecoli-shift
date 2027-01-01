#!/bin/bash
# Run on the workstation from anywhere: copy the code, the frozen inputs the
# refits read, and the alternative feature matrix built here, to the repository
# checkout on Gadi, keeping repository-relative paths.
#   GADI_DIR=/scratch/qn73/$USER/Projects/amrscan-ecoli-shift scripts/gadi/transductive_filter_check/sync_to_gadi.sh
set -euo pipefail
: "${GADI_DIR:?set GADI_DIR to the repository checkout on Gadi}"
GADI_HOST="${GADI_HOST:-gadi-dm.nci.org.au}"
cd "$(dirname "$0")/../../.."
D=datasets/ecoli_research_v1
G=$D/generalisation_v1
T=$D/transductive_filter_check_v1
# code and committed records
rsync -a --relative --exclude __pycache__ --exclude .git bin benchmark environment scripts vendor "$GADI_HOST:$GADI_DIR/"
# frozen inputs the upstream check hashes, and the published matrix is not among
# them: the refits read this stage's own matrix instead
rsync -a --relative \
  $D/population_20261015 $D/genotype_baseline_20261024 \
  $G/benchmark_manifest.json $G/predictions.tsv.gz $G/genome_verification.tsv \
  $G/generalisation_drop.tsv $G/fold_metrics.tsv $G/tasks \
  $D/representation_sensitivity_v1/pilot/fit_pilot_scaled_200.json \
  "$GADI_HOST:$GADI_DIR/"
# this stage's manifest, scope, pilot and the alternative matrix (about 1.4 GB)
rsync -a --relative $T/transductive_filter_check_manifest.json $T/task_scope.tsv $T/matrix \
  "$GADI_HOST:$GADI_DIR/"
rsync -a --relative $T/pilot "$GADI_HOST:$GADI_DIR/" 2>/dev/null || true
echo "synced to $GADI_HOST:$GADI_DIR"
