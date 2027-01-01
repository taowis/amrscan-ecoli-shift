#!/bin/bash
# Run on the workstation from anywhere: copy the code, the frozen inputs the
# fits read and this stage's frozen task scope to the repository checkout on
# Gadi, keeping repository-relative paths. The published feature matrix is not
# sent: the earlier stages already put it there and the upstream check confirms
# it is the right one.
#   GADI_DIR=/scratch/qn73/$USER/Projects/amrscan-ecoli-shift scripts/gadi/harmonised_breakpoints/sync_to_gadi.sh
set -euo pipefail
: "${GADI_DIR:?set GADI_DIR to the repository checkout on Gadi}"
GADI_HOST="${GADI_HOST:-gadi-dm.nci.org.au}"
cd "$(dirname "$0")/../../.."
D=datasets/ecoli_research_v1
G=$D/generalisation_v1
H=$D/harmonised_breakpoints_v1
rsync -a --relative --exclude __pycache__ --exclude .git bin benchmark environment scripts vendor "$GADI_HOST:$GADI_DIR/"
rsync -a --relative \
  $D/population_20261015 $D/genotype_baseline_20261024 \
  $G/benchmark_manifest.json $G/predictions.tsv.gz $G/genome_verification.tsv \
  $G/generalisation_drop.tsv $G/fold_metrics.tsv $G/tasks \
  $D/error_decomposition_v1/explain_generalisation_drop.tsv \
  $D/representation_sensitivity_v1/pilot/fit_pilot_scaled_200.json \
  "$GADI_HOST:$GADI_DIR/"
rsync -a --relative $H/harmonised_breakpoints_manifest.json $H/published_variables.tsv \
  $H/endpoint_labels.tsv $H/label_concordance.tsv $H/plan_comparison.tsv $H/arms \
  "$GADI_HOST:$GADI_DIR/"
echo "synced to $GADI_HOST:$GADI_DIR"
