nextflow.enable.dsl = 2

// Containers are pinned per-process in nextflow.config (process.withName).
// Every script uses `set -euo pipefail` so upstream failures propagate.
// BENCHMARK runs only hap.py (upstream image); PARSE_BENCHMARK runs the
// project helper (nanopipe image) as a separate staged task.

process VALIDATE {
  input: val sample; path fastq; path ref; val model; val chem; val bc; path model_dir
  output: path "validate.ok", emit: ok
  script:
  """
  set -euo pipefail
  (samtools faidx "${ref}" 2>/dev/null || nanopipe faidx "${ref}")
  test -s "${ref}.fai"
  if [ "${params.require_model_checkpoints}" = "true" ]; then
    nanopipe validate --sample "${sample}" --fastq "${fastq}" --reference "${ref}" --clair3_model "${model}" --chemistry "${chem}" --basecaller "${bc}" --model_dir "${model_dir}"
  else
    nanopipe validate --sample "${sample}" --fastq "${fastq}" --reference "${ref}" --clair3_model "${model}" --chemistry "${chem}" --basecaller "${bc}"
  fi
  echo ok > validate.ok
  """
  stub:
  """
  echo ok > validate.ok
  """
}

process READ_QC {
  publishDir "${params.outdir}/qc", mode: 'copy'
  input: path fastq
  output: path "fastq_qc.json", emit: json
  script:
  """
  set -euo pipefail
  nanopipe qc --fastq "${fastq}" > fastq_qc.json
  test -s fastq_qc.json
  """
  stub:
  """
  echo '{"reads":0}' > fastq_qc.json
  """
}

process DOWNSAMPLE {
  publishDir "${params.outdir}/qc", mode: 'copy'
  input: path fastq; val fraction; val seed; path gate
  output: path "downsampled.fq.gz", emit: fastq; path "downsample.json", emit: json
  script:
  """
  set -euo pipefail
  nanopipe downsample --input "${fastq}" --output downsampled.fq.gz --fraction ${fraction} --seed ${seed} > downsample.json
  test -s downsampled.fq.gz
  """
  stub:
  """
  echo x | gzip > downsampled.fq.gz; echo '{}' > downsample.json
  """
}

process MINIMAP2_ALIGN {
  publishDir "${params.outdir}/align", mode: 'copy'
  cpus params.threads
  input: path fastq; path ref; path gate
  output:
    tuple path("sorted.bam"), path("sorted.bam.bai"), emit: bam
    path "flagstat.txt", emit: flagstat
    path "depth.txt", emit: depth
  script:
  def batch = params.map_index_batch
  if (batch && !(batch ==~ /[1-9][0-9]*[kKmMgG]?/)) error 'map_index_batch must be a positive integer, optionally with a unit suffix'
  def batchArg = batch ? "-I ${batch} --split-prefix align_split" : ""
  def mapThreads = Math.max(1, task.cpus as int)
  """
  set -euo pipefail
  samtools faidx "${ref}"
  minimap2 -ax map-ont -t ${mapThreads} ${batchArg} "${ref}" "${fastq}" | samtools sort -o sorted.bam -
  samtools index sorted.bam
  samtools flagstat sorted.bam > flagstat.txt
  samtools depth -a sorted.bam | awk '{s+=\$3;n++} END{print "mean_depth", (n?s/n:0)}' > depth.txt
  test -s sorted.bam
  test -s sorted.bam.bai
  """
  stub:
  """
  touch sorted.bam sorted.bam.bai flagstat.txt depth.txt
  """
}

process CLAIR3_CALL {
  publishDir "${params.outdir}/clair3", mode: 'copy'
  cpus params.threads
  // Model directory is staged as a Nextflow path input so it is mounted
  // correctly across containers; no docker -v string is interpolated.
  input: tuple path(bam), path(bai); path ref; val model; val platform; path gate; path model_dir; path caller_regions
  output: path "output/merge_output.vcf.gz", emit: vcf
  script:
  def callerBedArg = caller_regions ? "--bed_fn=${caller_regions instanceof List ? caller_regions[0] : caller_regions}" : ""
  """
  set -euo pipefail
  samtools faidx "${ref}"
  if [ -d "${model_dir}/${model}" ]; then MODEL_PATH="${model_dir}/${model}"; else MODEL_PATH="${model_dir}"; fi
  test -d "\$MODEL_PATH" || { echo "BLOCKED: Clair3 model files not staged at ${model_dir}/${model}" >&2; exit 3; }
  # Checkpoint content verification runs in VALIDATE (helper image has
  # nanopipe); this Clair3 image intentionally has no helper package.
  run_clair3.sh --bam_fn="${bam}" --ref_fn="${ref}" --threads=${task.cpus} --platform=${platform} --model_path="\$MODEL_PATH" --output=output --sample_name="${params.sample}" ${callerBedArg}
  test -s output/merge_output.vcf.gz
  """
  stub:
  """
  mkdir -p output; touch output/merge_output.vcf.gz
  """
}

process NORMALIZE_VCF {
  publishDir "${params.outdir}/vcf", mode: 'copy'
  input: path vcf; path ref
  output:
    path "normalized.vcf.gz", emit: vcf
    path "normalized.vcf.gz.tbi", emit: index
  script:
  """
  set -euo pipefail
  samtools faidx "${ref}"
  bcftools norm -f "${ref}" -m -both "${vcf}" -Oz -o normalized.vcf.gz
  bcftools index -t normalized.vcf.gz
  test -s normalized.vcf.gz
  test -s normalized.vcf.gz.tbi
  """
  stub:
  """
  touch normalized.vcf.gz normalized.vcf.gz.tbi
  """
}

process EFFECTIVE_BED {
  publishDir "${params.outdir}/benchmark", mode: 'copy'
  // Build effective_eval.bed = requested region (1-based) intersected with
  // the GIAB confident BED, merged without double-counting. Runs in the
  // helper image; fails closed on empty intersection.
  input: val region; path bed; path ref
  output:
    path "effective_eval.bed", emit: bed
    path "effective_eval.json", emit: json
  script:
  def regionArg = region ? "--region \"${region}\"" : ""
  """
  set -euo pipefail
  samtools faidx "${ref}" 2>/dev/null || nanopipe faidx "${ref}"
  nanopipe effective-bed ${regionArg} --confident_bed "${bed}" --reference "${ref}" --output effective_eval.bed --metadata effective_eval.json
  test -s effective_eval.bed
  test -s effective_eval.json
  """
  stub:
  """
  printf 'chr20\\t0\\t10\\n' > effective_eval.bed; echo '{"evaluable_bases":10}' > effective_eval.json
  """
}

process BENCHMARK {
  publishDir "${params.outdir}/benchmark", mode: 'copy'
  // Real benchmarking: hap.py + RTG vcfeval ONLY. No Python fallback.
  // Runs in the upstream hap.py image; emits raw outputs only. Parsing
  // into the report schema happens in PARSE_BENCHMARK (helper image).
  // The -f argument is the EFFECTIVE bed, not the raw confident BED.
  input: path query; path query_index; path truth; path truth_index; path eff_bed; path ref
  output:
    path "happy_out.extended.csv", emit: summary
    path "happy_out.*", emit: happy_files
  script:
  def location = params.benchmark_location
  if (location && !(location ==~ /[A-Za-z0-9_.:,-]+/)) error 'benchmark_location contains unsupported characters'
  def locationArg = location ? "--location ${location}" : ""
  """
  set -euo pipefail
  command -v hap.py >/dev/null || { echo "BLOCKED: hap.py/vcfeval not available; real benchmark cannot run" >&2; exit 3; }
  samtools faidx "${ref}"
  hap.py "${truth}" "${query}" -f "${eff_bed}" -r "${ref}" --engine=vcfeval --no-roc --threads ${task.cpus} ${locationArg} -o happy_out
  test -s happy_out.summary.csv
  test -s happy_out.extended.csv
  """
  stub:
  """
  echo 'Type,Filter,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.TP,QUERY.FP,METRIC.Recall,METRIC.Precision,METRIC.F1_Score' > happy_out.extended.csv
  echo 'SNP,PASS,0,0,0,0,0,0,0,0,0' >> happy_out.extended.csv
  echo 'INDEL,PASS,0,0,0,0,0,0,0,0,0' >> happy_out.extended.csv
  cp happy_out.extended.csv happy_out.summary.csv
  touch happy_out.vcf.gz
  """
}

process PARSE_BENCHMARK {
  publishDir "${params.outdir}/benchmark", mode: 'copy'
  // Helper-image task: strict hap.py summary -> schema-2.0 benchmark.json.
  // Malformed output fails the requested benchmark (BLOCKED/FAILED).
  input: path summary; path eff_json; path eff_bed
  output: path "benchmark.json", emit: json
  script:
  """
  set -euo pipefail
  nanopipe happy2json "${summary}" benchmark.json --evaluation_json "${eff_json}" --effective_bed "${eff_bed}"
  test -s benchmark.json
  """
  stub:
  """
  echo '{"benchmark_status":"completed","metrics":{}}' > benchmark.json
  """
}

process REPORT {
  publishDir "${params.outdir}/report", mode: 'copy'
  // A successful calling report depends on the actual final calls/index,
  // even when benchmarking is not requested. If alignment/calling failed,
  // this task never runs and no successful report is published.
  input: val bench; path qc; val bench_status; path norm_vcf; path norm_index
  output:
    path "report.html", emit: html
    path "report.json", emit: json
    path "report.tsv", emit: tsv
  script:
  """
  set -euo pipefail
  test -s "${norm_vcf}"
  test -s "${norm_index}"
  if [ "${bench_status}" = "completed" ]; then
    test -s "${bench}"
    nanopipe report --benchmark_json "${bench}" --qc_json "${qc}" --out_html report.html --out_json report.json --out_tsv report.tsv
  else
    echo '{"benchmark_status":"not_requested","metrics":null}' > bench_stub.json
    nanopipe report --benchmark_json bench_stub.json --qc_json "${qc}" --out_html report.html --out_json report.json --out_tsv report.tsv
  fi
  test -s report.html
  test -s report.json
  """
  stub:
  """
  touch report.html report.json report.tsv
  """
}

process MANIFEST {
  publishDir "${params.outdir}", mode: 'copy'
  // Depends on REPORT + normalized calls, so a failed alignment/calling
  // chain publishes no manifest. Stage exits here are placeholders
  // (NOT_RUN/null); the authoritative observed accounting is written
  // post-run by `nanopipe finalize-run` from the Nextflow trace.
  // This in-workflow file is therefore a provisional inventory, never
  // claimed as observed success. Writes are atomic via the helper.
  input: val sample; path ref; val model; val seed; path report_html; path norm_vcf; val bench_status
  output: path "run_manifest.json", emit: manifest
  script:
  """
  set -euo pipefail
  test -s "${report_html}"
  test -s "${norm_vcf}"
  nanopipe manifest --sample "${sample}" --reference "${ref}" --model "${model}" --seed ${seed} --inputs "${ref}" --benchmark_status "${bench_status}" --output run_manifest.json
  test -s run_manifest.json
  """
  stub:
  """
  echo '{}' > run_manifest.json
  """
}
