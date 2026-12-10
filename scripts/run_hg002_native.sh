#!/bin/bash
# Run the pinned HG002 regional condition; no downloads or publication.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
cd "$root"
if [[ "$(uname -s)/$(uname -m)" != Linux/x86_64 ]]; then
  echo 'This benchmark recipe requires Linux x86_64.' >&2; exit 3
fi
inputs="$root/data/hg002"
model=r1041_e82_400bps_sup_v500
out="$root/results/hg002-chr20-run-001"
[[ ! -e "$out" && ! -L "$out" ]] || { echo "Run output already exists: $out" >&2; exit 3; }
[[ -s "$inputs/prepared.json" ]] || { echo 'Run scripts/prepare_hg002.py first.' >&2; exit 3; }
for path in .tools/tools/bin/samtools .tools/tools/bin/bcftools .tools/tools/bin/minimap2 .tools/caller/bin/run_clair3.sh .tools/compare/bin/hap.py .tools/compare/bin/rtg .tools/workflow/bin/java .tools/workflow/bin/nextflow; do
  [[ -x "$path" ]] || { echo "Missing locked runtime: $path" >&2; exit 3; }
done
export PATH="$root/bin:$root/scripts/native-bin:$root/.tools/tools/bin:$root/.tools/workflow/bin:$PATH"
export JAVA_HOME="$root/.tools/workflow" NXF_HOME="$root/.tools/nxf-home" NXF_OFFLINE=true NXF_ANSI_LOG=false
export NXF_OPTS='-Xms128m -Xmx768m -XX:ActiveProcessorCount=3'
export PYTHONPATH="$root/src" PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export REF_PATH="$inputs/local-ref-only/%s" REF_CACHE="$inputs/local-ref-only/%s"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 - "$inputs" <<'PY'
from pathlib import Path
import hashlib, json, sys
root=Path(sys.argv[1])
receipt=json.loads((root/'prepared.json').read_text())
expected={'reads.dedup.fq','reference.fa','reference.fa.fai','truth.chr20.vcf.gz',
          'truth.chr20.vcf.gz.tbi','HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed','calling.bed'}
if set(receipt['inputs']) != expected or receipt['reference_contigs_SN_LN_M5_match'] != 195:
    raise SystemExit('Incomplete preparation receipt')
for name, pin in receipt['inputs'].items():
    with (root/name).open('rb') as f:
        if hashlib.file_digest(f,'sha256').hexdigest() != pin:
            raise SystemExit(f'Input changed after preparation: {name}')
PY
nanopipe preflight --sample HG002 --fastq "$inputs/reads.dedup.fq" --reference "$inputs/reference.fa" \
  --clair3_model "$model" --model_dir "$inputs/models" --benchmark_requested
exec "$root/bin/run_with_finalize.sh" "$out" \
  -c "$root/conf/hg002-native.config" -log "$root/.nextflow.log.hg002" run "$root/main.nf" -profile local \
  -work-dir "$root/pilot-work" --sample HG002 --fastq "$inputs/reads.dedup.fq" --reference "$inputs/reference.fa" \
  --clair3_model "$model" --clair3_models_dir "$inputs/models" --require_model_checkpoints true \
  --truth_vcf "$inputs/truth.chr20.vcf.gz" \
  --confident_bed "$inputs/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed" \
  --region chr20:10000000-12000000 --calling_bed "$inputs/calling.bed" --map_index_batch 500M \
  --benchmark_location chr20 --threads 3 --seed 42 --downsample_fraction 1.0
