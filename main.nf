nextflow.enable.dsl = 2
include { VALIDATE; READ_QC; DOWNSAMPLE; MINIMAP2_ALIGN; CLAIR3_CALL; NORMALIZE_VCF; EFFECTIVE_BED; BENCHMARK; PARSE_BENCHMARK; REPORT; MANIFEST } from './modules/local'

workflow {
  if (!params.sample || !params.fastq || !params.reference || !params.clair3_model)
    error "Required: --sample --fastq --reference --clair3_model (no silent model selection)"

  // Validation gates downstream work: alignment/calling consume VALIDATE.out.ok.
  // The models directory is staged as a path so containers see it without
  // any interpolated docker -v string.
  def models_dir = file(params.clair3_models_dir)
  def caller_regions = params.calling_bed ? [file(params.calling_bed)] : []
  VALIDATE(params.sample, file(params.fastq), file(params.reference), params.clair3_model, params.chemistry, params.basecaller, models_dir)
  READ_QC(file(params.fastq))

  // Deterministic downsampling is part of the graph (fraction=1.0 keeps all reads).
  DOWNSAMPLE(file(params.fastq), params.downsample_fraction, params.seed, VALIDATE.out.ok)

  MINIMAP2_ALIGN(DOWNSAMPLE.out.fastq, file(params.reference), VALIDATE.out.ok)
  CLAIR3_CALL(MINIMAP2_ALIGN.out.bam, file(params.reference), params.clair3_model, params.clair3_platform, VALIDATE.out.ok, models_dir, caller_regions)
  NORMALIZE_VCF(CLAIR3_CALL.out.vcf, file(params.reference))

  // Report always depends on the final normalized calls/index, even
  // without a truth VCF. Benchmarking only when truth is supplied; the
  // comparator receives the effective BED (region ∩ confident BED).
  if (params.truth_vcf) {
    EFFECTIVE_BED(params.region, file(params.confident_bed), file(params.reference))
    BENCHMARK(NORMALIZE_VCF.out.vcf, NORMALIZE_VCF.out.index, file(params.truth_vcf), file(params.truth_vcf + '.tbi'), EFFECTIVE_BED.out.bed, file(params.reference))
    PARSE_BENCHMARK(BENCHMARK.out.summary, EFFECTIVE_BED.out.json, EFFECTIVE_BED.out.bed)
    bench_ch = PARSE_BENCHMARK.out.json
    bench_status = Channel.value('completed')
  } else {
    bench_ch = Channel.value('NONE')
    bench_status = Channel.value('not_requested')
  }
  REPORT(bench_ch, READ_QC.out.json, bench_status, NORMALIZE_VCF.out.vcf, NORMALIZE_VCF.out.index)
  MANIFEST(params.sample, file(params.reference), params.clair3_model, params.seed, REPORT.out.html, NORMALIZE_VCF.out.vcf, bench_status)
}
