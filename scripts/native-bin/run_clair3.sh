#!/bin/bash
# Native pilot wrapper used for this evidence, not a Docker claim.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd -P)"
prefix="$root/.tools/caller"
export PATH="$prefix/bin:$PATH" CONDA_PREFIX="$prefix" CUDA_VISIBLE_DEVICES=-1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1
exec "$prefix/bin/run_clair3.sh" "$@"
