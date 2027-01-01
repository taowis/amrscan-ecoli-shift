#!/bin/bash
# Run once on a Gadi login node (internet access) from the repository root.
# A separate environment from the other stages: the same pins plus LightGBM,
# so the published benchmark environment is left as it is and this stage has to
# reproduce the published numbers from its own packages.
set -euo pipefail
module load python3/3.12.1
# keep pip's cache and temporary files off the home quota
export PIP_CACHE_DIR="${PIP_CACHE_DIR:-$PWD/.pip-cache}" TMPDIR="${TMPDIR_SETUP:-$PWD/.tmp}"
mkdir -p "$TMPDIR"
[ -x .venv-model-family/bin/python ] || python3 -m venv .venv-model-family
.venv-model-family/bin/pip install --quiet --upgrade pip
.venv-model-family/bin/pip install --quiet -r environment/model-family.txt
mkdir -p datasets/ecoli_research_v1/model_family_v1/logs
{ .venv-model-family/bin/python --version; .venv-model-family/bin/pip freeze; } \
  > datasets/ecoli_research_v1/model_family_v1/logs/gadi_environment.txt
.venv-model-family/bin/python -c "
import sklearn, lightgbm
assert sklearn.__version__ == '1.7.2', sklearn.__version__
assert lightgbm.__version__ == '4.7.0', lightgbm.__version__"
echo "environment ready"
