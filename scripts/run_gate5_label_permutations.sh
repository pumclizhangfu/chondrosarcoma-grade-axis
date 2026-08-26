#!/bin/sh
set -eu

PROJECT_ROOT=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
export DYLD_LIBRARY_PATH="$PROJECT_ROOT/environment/gate5-libomp-runtime/lib${DYLD_LIBRARY_PATH:+:$DYLD_LIBRARY_PATH}"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

exec "$PROJECT_ROOT/.venv-gate2/bin/python" \
  "$PROJECT_ROOT/scripts/gate5_label_permutation_benchmark.py" \
  --project-root "$PROJECT_ROOT" \
  "$@"
