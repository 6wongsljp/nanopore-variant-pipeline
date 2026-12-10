#!/usr/bin/env bash
# Wrapper: run Nextflow once, then finalize observed run accounting from
# the trace. No sleep/poll loops. The wrapper's exit code is the
# Nextflow exit code when the workflow failed; finalize-run never turns
# a failed workflow into success.
#
# Usage:
#   bin/run_with_finalize.sh <fresh-outdir> <nextflow args...>
# See docs/HG002_NATIVE_LINUX.md for the verified runtime and native launcher.
# The output directory must not exist: stale or partial runs are never reused.
set -uo pipefail
if [ $# -lt 2 ]; then
  echo "usage: $0 <fresh-outdir> <nextflow args...>" >&2
  exit 2
fi
OUTDIR="$1"; shift
# Fail rather than reusing a partial or completed output directory.
mkdir -p "$(dirname "$OUTDIR")" || exit 3
if ! mkdir "$OUTDIR"; then
  echo "BLOCKED: cannot create a fresh run directory at $OUTDIR." >&2
  exit 3
fi
TRACE="$OUTDIR/trace.tsv"
VERSIONS="$OUTDIR/versions.json"
PARAMS_JSON="$OUTDIR/run_params.json"
# Capture tool versions (unavailable entries stay null, never invented)
python3 - "$VERSIONS" <<'PY'
import json, shutil, subprocess, sys
tools = {}
for t in ("minimap2", "samtools", "bcftools", "java", "nextflow", "hap.py"):
    p = shutil.which(t)
    ver = None
    if p:
        try:
            version_args = ['-version'] if t == 'nextflow' else ['--version']
            out = subprocess.run([p, *version_args], capture_output=True, text=True, timeout=15)
            lines = (out.stdout or out.stderr or '').strip().splitlines()
            if out.returncode == 0 and lines:
                ver = next((line.strip() for line in lines if 'version ' in line.lower()), lines[0])
        except Exception:
            ver = None
    tools[t] = {"path": p, "version": ver}
with open(sys.argv[1], "w") as fh:
    json.dump(tools, fh, indent=2)
PY
echo "$@" > "$OUTDIR/nextflow-command.txt"
nextflow "$@" -with-trace "$TRACE" --outdir "$OUTDIR"
NF_EXIT=$?
echo "$NF_EXIT" > "$OUTDIR/nextflow-exit.txt"
# Benchmark requested? (truth flag present in the Nextflow args)
BENCH_FLAG=""
case " $* " in
  *" --truth_vcf "*) BENCH_FLAG="--benchmark_requested" ;;
esac
# Sample/model/seed are parsed from args for the manifest header when present
SAMPLE=""; MODEL=""; SEED="42"; REF=""
prev=""
for a in "$@"; do
  case "$prev" in
    --sample) SAMPLE="$a" ;;
    --clair3_model) MODEL="$a" ;;
    --seed) SEED="$a" ;;
    --reference) REF="$a" ;;
  esac
  prev="$a"
done
nanopipe finalize-run --trace "$TRACE" --output "$OUTDIR/run_manifest.json" \
  --sample "$SAMPLE" --model "$MODEL" --seed "$SEED" --reference "$REF" \
  --versions_json "$VERSIONS" $BENCH_FLAG --workflow_exit_code "$NF_EXIT"
FIN_EXIT=$?
if [ "$NF_EXIT" -ne 0 ]; then
  echo "Workflow FAILED (nextflow exit $NF_EXIT); manifest records observed failures. No successful report is claimed." >&2
  exit "$NF_EXIT"
fi
exit "$FIN_EXIT"
