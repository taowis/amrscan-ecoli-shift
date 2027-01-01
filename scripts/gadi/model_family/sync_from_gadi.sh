#!/bin/bash
# Run on the workstation: copy every family's fits, run records and the pilot back.
set -euo pipefail
: "${GADI_DIR:?set GADI_DIR to the repository checkout on Gadi}"
GADI_HOST="${GADI_HOST:-gadi-dm.nci.org.au}"
cd "$(dirname "$0")/../../.."
M=datasets/ecoli_research_v1/model_family_v1
rsync -a --relative "$GADI_HOST:$GADI_DIR/./$M/families" ./
rsync -a --relative "$GADI_HOST:$GADI_DIR/./$M/fit_pilot.json" ./ 2>/dev/null || true
rsync -a --relative "$GADI_HOST:$GADI_DIR/./$M/logs" ./ 2>/dev/null || true
echo "copied back into $M"
