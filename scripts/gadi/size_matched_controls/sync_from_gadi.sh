#!/bin/bash
# Run on the workstation: copy the fits and the run record back. The feature
# matrix stays on Gadi.
set -euo pipefail
: "${GADI_DIR:?set GADI_DIR to the repository checkout on Gadi}"
GADI_HOST="${GADI_HOST:-gadi-dm.nci.org.au}"
cd "$(dirname "$0")/../../.."
S=datasets/ecoli_research_v1/size_matched_controls_v2
rsync -a --relative "$GADI_HOST:$GADI_DIR/./$S/fits" "$GADI_HOST:$GADI_DIR/./$S/run_record.json" ./
rsync -a --relative "$GADI_HOST:$GADI_DIR/./$S/logs" ./ 2>/dev/null || true
echo "copied back into $S"
