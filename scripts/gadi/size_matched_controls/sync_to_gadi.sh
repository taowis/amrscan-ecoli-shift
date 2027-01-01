#!/bin/bash
# Run on the workstation from anywhere: copy the code and the inputs the fits
# read to the repository checkout on Gadi, keeping repository-relative paths.
# The drawn training sets are not copied; the fit stage rebuilds them from the
# config and checks them against targets.tsv.
#   GADI_DIR=/scratch/qn73/$USER/Projects/amrscan-ecoli-shift scripts/gadi/size_matched_controls/sync_to_gadi.sh
set -euo pipefail
: "${GADI_DIR:?set GADI_DIR to the repository checkout on Gadi}"
GADI_HOST="${GADI_HOST:-gadi-dm.nci.org.au}"
cd "$(dirname "$0")/../../.."
D=datasets/ecoli_research_v1
G=$D/generalisation_v1
E=$D/error_decomposition_v1
S=$D/size_matched_controls_v2
# code and committed records
rsync -a --relative --exclude __pycache__ --exclude .git bin benchmark environment scripts vendor "$GADI_HOST:$GADI_DIR/"
# frozen inputs: the PR #6 and PR #7 builds, the PR #14 manifest, predictions, result tables and
# feature matrix, and the PR #15 drop explanation, all of which the upstream check hashes
rsync -a --relative \
  $D/population_20261015 $D/genotype_baseline_20261024 \
  $G/benchmark_manifest.json $G/predictions.tsv.gz $G/genome_verification.tsv $G/matrix \
  $G/generalisation_drop.tsv $G/fold_metrics.tsv $E/explain_generalisation_drop.tsv \
  "$GADI_HOST:$GADI_DIR/"
# this stage's manifest and plan, and the stage 07 fit pilot the memory packing reads
rsync -a --relative $S/size_matched_controls_manifest.json $S/task_scope.tsv $S/targets.tsv \
  $D/representation_sensitivity_v1/pilot/fit_pilot_scaled_200.json "$GADI_HOST:$GADI_DIR/"
echo "synced to $GADI_HOST:$GADI_DIR"
