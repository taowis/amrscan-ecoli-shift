#!/bin/bash
# Run on the workstation: copy both arms' fits and run records back.
set -euo pipefail
: "${GADI_DIR:?set GADI_DIR to the repository checkout on Gadi}"
GADI_HOST="${GADI_HOST:-gadi-dm.nci.org.au}"
cd "$(dirname "$0")/../../.."
H=datasets/ecoli_research_v1/harmonised_breakpoints_v1
rsync -a --relative "$GADI_HOST:$GADI_DIR/./$H/arms" ./
rsync -a --relative "$GADI_HOST:$GADI_DIR/./$H/logs" ./ 2>/dev/null || true
echo "copied back into $H"
