#!/bin/sh
set -eu

PROJECT_ROOT=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
export DYLD_LIBRARY_PATH="$PROJECT_ROOT/environment/gate5-libomp-runtime/lib${DYLD_LIBRARY_PATH:+:$DYLD_LIBRARY_PATH}"

exec "$PROJECT_ROOT/.venv-gate2/bin/python" \
  "$PROJECT_ROOT/scripts/gate5_implementation_dryrun.py" \
  --project-root "$PROJECT_ROOT"
