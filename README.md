# nanopore-variant-pipeline

Call human germline SNPs and indels from **basecalled Oxford Nanopore FASTQ**, then benchmark them against Genome in a Bottle (GIAB) truth. Nextflow runs read validation and QC, full-reference minimap2 alignment, Clair3 calling, VCF normalization and indexing, and hap.py/RTG vcfeval scoring. It produces a VCF, an HTML/JSON/TSV report, and a trace-backed run manifest.

## Verified HG002 benchmark

One public ONT HG002 SUP dataset, scored on **GRCh38 chr20:10,000,000–12,000,000** within the GIAB v4.2.1 confident regions. The run used 6,274 reads, with **50.28× mean depth** over **1,966,225 evaluable bases**. All 11 Nextflow stages completed on native Linux x86_64.

| PASS variants | Precision | Recall | F1 | FP | FN |
|---|---:|---:|---:|---:|---:|
| SNP | 99.88% | 99.81% | 99.85% | 3 | 5 |
| Indel | 93.98% | 91.31% | 92.63% | 25 | 37 |

The F1 scores are independently checked against the raw comparator CSVs. Only one region and one depth condition were tested. The input reads were selected from an existing alignment and realigned before calling; the scores are **not** whole-genome accuracy or held-out model performance. [Methods, metrics, and reproduction steps](docs/HG002_NATIVE_LINUX.md) · [Machine-readable results](benchmarks/hg002-chr20/verified-result.json).

## Start here

- **Inspect or develop locally:** run the offline Python tests below with Python 3.11 or newer. No sequencing data are needed.
- **Repeat the benchmark:** follow [the native Linux recipe](docs/HG002_NATIVE_LINUX.md). The real run used separate pinned Bioconda environments: Nextflow 24.04.4, Clair3 1.0.10 with TensorFlow 2.8.0, and hap.py 0.3.15 with RTG vcfeval 3.12.1. The Docker/Apptainer profiles and macOS calling were **not** validated.

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -e '.[dev]'
.venv/bin/python -m pytest -q
```

Benchmarking requires a reference, a truth VCF plus index, and a confident-region BED. The real workflow does not substitute the Python fixture comparator for hap.py. Truth variants are used only for scoring. POD5/Dorado basecalling, structural variants, and clinical interpretation are out of scope.

The initial implementation was developed with Muse Code; subsequent review, independent tests, and the real Linux pilot identified the fixes that made the benchmark run.

## License

Original project code is available under the [MIT License](LICENSE). Third-party tools, public data, and ONT model checkpoints retain their upstream terms and are fetched from their original sources, not redistributed here. See the [reproduction notes](docs/HG002_NATIVE_LINUX.md) for attribution.
