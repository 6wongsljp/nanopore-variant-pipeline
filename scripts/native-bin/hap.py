#!/bin/bash
# Native pilot wrapper retains the hap.py / RTG environment without leaking Python 2 into other tasks.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd -P)"
prefix="$root/.tools/compare"
unset PYTHONPATH PYTHONHOME
export PATH="$prefix/bin:$PATH" RTG_MEM=2g OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export JAVA_HOME="$prefix"
exec "$prefix/bin/hap.py" "$@"
