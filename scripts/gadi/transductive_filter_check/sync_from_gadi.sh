#!/bin/bash
# Run on the workstation: copy the refits and the run record back. The
# alternative feature matrix stays on Gadi.
set -euo pipefail
: "${GADI_DIR:?set GADI_DIR to the repository checkout on Gadi}"
GADI_HOST="${GADI_HOST:-gadi-dm.nci.org.au}"
cd "$(dirname "$0")/../../.."
T=datasets/ecoli_research_v1/transductive_filter_check_v1
rsync -a --relative "$GADI_HOST:$GADI_DIR/./$T/fits" "$GADI_HOST:$GADI_DIR/./$T/run_record.json" ./
rsync -a --relative "$GADI_HOST:$GADI_DIR/./$T/logs" ./ 2>/dev/null || true
echo "copied back into $T"
