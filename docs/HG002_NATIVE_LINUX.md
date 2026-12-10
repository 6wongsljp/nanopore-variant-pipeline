# Repeat the regional HG002 benchmark on Linux

**Verified run:** December 10, 2026, native Linux x86_64, Nextflow 24.04.4, one HG002 region and one depth condition. The original run performed setup and input preparation as individual steps; the scripts below package those steps with the same pins and execution options. The consolidated bootstrap has not been rerun from scratch. Docker and Apptainer are unverified.

## 1. Install the locked environments

Use Linux x86_64, Python 3.11+, Bash, and micromamba. Allow at least three CPUs, 8 GiB RAM, and 20 GiB free disk for environments, input files, and work. Run from the repository root (`pwd` should end in `nanopore-variant-pipeline`). Install [micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html) if it is not already on your PATH.

```bash
export MAMBA_ROOT_PREFIX="$PWD/.tools/mamba-root"
for role in tools caller compare workflow; do
  micromamba create --yes --prefix "$PWD/.tools/$role" \
    --file "env/locks/$role-linux-64.txt" || break
done
```

The locks record exact public package artifact URLs from the tested environment, not cryptographic checksums of every package. Separate environments are intentional: the older caller and comparator have incompatible runtime dependencies. Use your normal approved HTTPS access and keep certificate validation enabled.

## 2. Prepare public inputs, then verify the real checkpoint

```bash
python3 scripts/prepare_hg002.py
```

The script checks SHA-256 pins on the NCBI GRCh38 no-alt reference, GIAB truth files, index and model archive. It verifies all 195 CRAM reference names, lengths and sequence MD5s before decoding regional data. It requests only the needed byte ranges, validates physical CRAM container checksums, and enforces a 10 GiB HTTP response-payload cap. A full CRAM transfer is not a fallback. For this exact source object, the public CRAI offsets are 63 bytes ahead of the validated container positions; the expected SHA-256/ETag, offset relationship and container boundaries must all match. The resulting FASTQ must match the recorded input hash and read count. An error leaves `data/hg002.incomplete/` rather than a prepared receipt.

Then load both real checkpoint heads with the same model settings used by the caller. A hash match alone is not a load test.

```bash
env CUDA_VISIBLE_DEVICES=-1 TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1 \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  .tools/caller/bin/python scripts/check_clair3_native.py \
  data/hg002/models/r1041_e82_400bps_sup_v500
```

## 3. Run the benchmark

```bash
bash scripts/run_hg002_native.sh
```

The launcher verifies the input hashes and checkpoint evidence before invoking Nextflow. It writes to the fresh `results/hg002-chr20-run-001/` directory; it refuses to mix new results with an earlier run. Inspect `report/report.html`, `benchmark/happy_out.summary.csv`, `benchmark/happy_out.extended.csv`, `trace.tsv`, and `run_manifest.json`. Benchmarked VCF and index outputs are under `vcf/`. The project copies no reads, BAMs, VCFs, checkpoint weights, or private logs into Git.

## How to interpret the evidence

| Item | Observed result |
|---|---|
| Read source | ONT GIAB 2025.01 HG002 SUP, R10.4.1/E8.2 400 bps, Dorado model family v5.0.0 |
| Retrieval and calling | chr20:9,900,000–12,100,000; primary mapped nonduplicate reads, name-deduplicated; re-aligned against the full matching reference |
| Scoring | chr20:10,000,000–12,000,000 (1-based inclusive) ∩ GIAB v4.2.1 confident BED; 1,966,225 evaluable bases |
| Coverage | 6,274 reads; 50.28× mean / 50× median over the scored BED; 71 bases at zero depth |
| Execution | 11 observed successful Nextflow stages; 17m 48s elapsed excluding setup and input prep on the pilot host; alignment peak RSS ≈4.8 GB |

Precision uses `QUERY.TP / (QUERY.TP + QUERY.FP)`; recall uses `TRUTH.TP / (TRUTH.TP + TRUTH.FN)`. The truth-side and query-side true-positive counts can differ for equivalent representations. `QUERY.UNK` calls are not precision errors and are not counted as true positives. The short hap.py summary omits `QUERY.TP`; the workflow parses the unstratified PASS rows in the extended CSV. See the [saved comparator output](../benchmarks/hg002-chr20/hap-py-summary.csv) and [verified receipt](../benchmarks/hg002-chr20/verified-result.json). This is an alignment-selected regional integration result, not a population or whole-genome estimate. Whether Clair3 training overlapped HG002 is unknown.

## Upstream sources

- [ONT EPI2ME public GIAB sequencing release](https://epi2me.nanoporetech.com/giab-2025.01/)
- [GIAB HG002 v4.2.1 GRCh38 benchmark](https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/)
- [NCBI GRCh38 analysis-set reference](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/)
- [Clair3 v1.0.10](https://github.com/HKU-BAL/Clair3/tree/v1.0.10), [pinned ONT Rerio TensorFlow model pointer](https://github.com/nanoporetech/rerio/blob/8c1cca7280e5b44de545e12e55f8a2978547f3dc/clair3_models/r1041_e82_400bps_sup_v500_model), [hap.py](https://github.com/Illumina/hap.py), and [RTG Tools](https://github.com/RealTimeGenomics/rtg-tools)

The published metrics describe the native TensorFlow run, not the older proposed container plan or the same-name PyTorch model.
