import sys; sys.path.insert(0, "src")
import pytest
from nanopipe.coords import parse_region, one_based_to_bed, bed_to_one_based, load_bed, intersect, total_bases
from nanopipe.validate import validate_sample_id, check_model_compat, ValidationError, load_fai, check_contigs_in_ref
from nanopipe.fastq_qc import fastq_qc
from nanopipe.downsample import downsample_fastq
from nanopipe.benchmark import compare
from nanopipe.vcf import trim

def test_coords():
    iv = parse_region("chr20:10000000-12000000")
    assert (iv.start, iv.end) == (9999999, 12000000)  # BED 0-based half-open
    assert bed_to_one_based(iv) == (10000000, 12000000)
    assert total_bases(load_bed("tests/fixtures/confident.bed")) == 80

def test_sample_id():
    validate_sample_id("HG002")
    with pytest.raises(ValidationError): validate_sample_id("bad sample!")

def test_model_mismatch_refused():
    ok, _ = check_model_compat("R10.4.1", "sup", "r941_prom_sup_g5014")
    assert ok is False
    ok2, _ = check_model_compat("R10.4.1", "sup", "r1041_e82_400bps_sup_v500")
    assert ok2 is True

def test_contig_mismatch():
    d = load_fai("tests/fixtures/ref.fa")
    with pytest.raises(ValidationError): check_contigs_in_ref(["chrZ"], d)

def test_qc():
    q = fastq_qc("tests/fixtures/reads.fq"); assert q["reads"] == 3 and q["bases"] == 36

def test_downsample_seed_reproducible(tmp_path):
    a, b = str(tmp_path/"a.fq"), str(tmp_path/"b.fq")
    r1 = downsample_fastq("tests/fixtures/reads.fq", a, 0.5, seed=7)
    r2 = downsample_fastq("tests/fixtures/reads.fq", b, 0.5, seed=7)
    assert r1 == r2 and open(a).read() == open(b).read()
    with pytest.raises(ValueError): downsample_fastq("tests/fixtures/reads.fq", a, 1.5)

def test_trim():
    assert trim("AC", "A", 10) == (10, "AC", "A")

def test_benchmark_zero_denominator(tmp_path):
    # truth only, empty query -> precision undefined (None), not 1.0
    empty = tmp_path/"e.vcf"; empty.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")
    m = compare("tests/fixtures/truth.vcf", str(empty), "tests/fixtures/confident.bed")
    assert m["metrics"]["SNP"]["precision"] is None

def test_benchmark_counts():
    m = compare("tests/fixtures/truth.vcf", "tests/fixtures/query.vcf", "tests/fixtures/confident.bed")
    assert m["metrics"]["SNP"]["TP"] == 1 and m["metrics"]["SNP"]["FP"] == 1 and m["metrics"]["SNP"]["FN"] == 1
    assert m["metrics"]["INDEL"]["TP"] == 1
    assert m["evaluable_bases"] == 80

# --- Repair regression tests (fail on first-attempt behavior) ---
from nanopipe.vcf import parse_vcf, extract_gt, VcfError
from nanopipe.validate import verify_fai_against_fasta, check_model_compat as cmc
from nanopipe.fastq_qc import FastqError
from nanopipe.coords import merge_intervals, Interval, total_bases as tb
from nanopipe.benchmark import parse_happy_summary
import nanopipe.fastq_qc as fqc_mod

HDR = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"

def _vcf(tmp_path, name, body):
    p = tmp_path / name; p.write_text(HDR + body); return str(p)

def test_gt_order_equivalent(tmp_path):
    # Witness 1: 0/1 vs 1/0 must be TP, not FP+FN.
    bed = tmp_path / "c.bed"; bed.write_text("chrT\t0\t100\n")
    t = _vcf(tmp_path, "t.vcf", "chrT\t5\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n")
    q = _vcf(tmp_path, "q.vcf", "chrT\t5\t.\tA\tG\t50\tPASS\t.\tGT\t1/0\n")
    m = compare(t, q, str(bed))
    s = m["metrics"]["SNP"]
    assert (s["TP"], s["FP"], s["FN"]) == (1, 0, 0)
    assert m["smoke_only"] is True

def test_repeat_deletion_with_reference(tmp_path):
    # Witness 2: equivalent deletions in an A-repeat match with a reference.
    ref = tmp_path / "ref.fa"; ref.write_text(">chrT\n" + "A" * 40 + "\n")
    bed = tmp_path / "c.bed"; bed.write_text("chrT\t0\t40\n")
    t = _vcf(tmp_path, "t.vcf", "chrT\t10\t.\tAA\tA\t50\tPASS\t.\tGT\t0/1\n")
    q = _vcf(tmp_path, "q.vcf", "chrT\t11\t.\tAA\tA\t50\tPASS\t.\tGT\t0/1\n")
    m = compare(t, q, str(bed), reference=str(ref))
    s = m["metrics"]["INDEL"]
    assert (s["TP"], s["FP"], s["FN"]) == (1, 0, 0)

def test_repeat_deletion_without_reference_unsupported(tmp_path):
    # Without a reference the smoke comparator must not claim discordance.
    bed = tmp_path / "c.bed"; bed.write_text("chrT\t0\t40\n")
    t = _vcf(tmp_path, "t.vcf", "chrT\t10\t.\tAA\tA\t50\tPASS\t.\tGT\t0/1\n")
    q = _vcf(tmp_path, "q.vcf", "chrT\t11\t.\tAA\tA\t50\tPASS\t.\tGT\t0/1\n")
    m = compare(t, q, str(bed))
    s = m["metrics"]["INDEL"]
    assert (s["FP"], s["FN"]) == (0, 0) and m["unsupported_indel_pairs"] == 1

def test_f1_zero_not_null(tmp_path):
    bed = tmp_path / "c.bed"; bed.write_text("chrT\t0\t100\n")
    t = _vcf(tmp_path, "t.vcf", "chrT\t5\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n")
    q = _vcf(tmp_path, "q.vcf", "chrT\t9\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n")
    s = compare(t, q, str(bed))["metrics"]["SNP"]
    assert s["precision"] == 0.0 and s["recall"] == 0.0 and s["F1"] == 0.0

def test_model_r_rejected():
    # Witness 3: 'r' is not a model; prefixes/substrings are not evidence.
    for bad in ("r", "r1041", "r1041_e82_400bps_sup", "unknown_v999"):
        ok, _ = cmc("R10.4.1", "sup", bad)
        assert ok is False, bad
    ok, _ = cmc("R10.4.1", "sup", "r1041_e82_400bps_sup_v500")
    assert ok is True
    ok, _ = cmc("R10.4.1", "hac", "r1041_e82_400bps_sup_v500")
    assert ok is False  # chemistry/basecaller mismatch

def test_model_files_missing_rejected(tmp_path):
    ok, ev = cmc("R10.4.1", "sup", "r1041_e82_400bps_sup_v500", model_dir=str(tmp_path / "nope"))
    assert ok is False and "not found" in ev

def test_fastq_malformed_rejected(tmp_path):
    # Witness 4 + truncated/bad-separator/empty rejection.
    cases = {
        "mismatch.fq": "@bad\nACGT\n+\nI\n",
        "truncated.fq": "@bad\nACGT\n+\n",
        "badsep.fq": "@bad\nACGT\n-\nIIII\n",
        "badheader.fq": "bad\nACGT\n+\nIIII\n",
        "empty.fq": "",
    }
    for name, text in cases.items():
        p = tmp_path / name; p.write_text(text)
        with pytest.raises(FastqError):
            fqc_mod.fastq_qc(str(p))

def test_gt_extracted_by_format(tmp_path):
    assert extract_gt("DP:GT", "5:0/1") == "0/1"
    assert extract_gt("GT:DP", "1/1:9") == "1/1"
    p = _vcf(tmp_path, "g.vcf", "")
    p2 = tmp_path / "g2.vcf"
    p2.write_text(HDR.replace("\tS\n", "\tS\n") + "chrT\t5\t.\tA\tG\t50\tPASS\t.\tDP:GT\t7:1/0\n")
    assert parse_vcf(str(p2))[0]["gt"] == "1/0"

def test_multiallelic_and_multisample_rejected(tmp_path):
    p = _vcf(tmp_path, "m.vcf", "chrT\t5\t.\tA\tG,T\t50\tPASS\t.\tGT\t0/1\n")
    with pytest.raises(VcfError):
        parse_vcf(p)
    ms = tmp_path / "ms.vcf"
    ms.write_text(HDR.replace("\tS\n", "\tS1\tS2\n") + "chrT\t5\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/1\n")
    with pytest.raises(VcfError):
        parse_vcf(str(ms))

def test_ref_allele_mismatch_rejected(tmp_path):
    ref = tmp_path / "ref.fa"; ref.write_text(">chrT\n" + "A" * 40 + "\n")
    bed = tmp_path / "c.bed"; bed.write_text("chrT\t0\t40\n")
    t = _vcf(tmp_path, "t.vcf", "chrT\t5\t.\tC\tG\t50\tPASS\t.\tGT\t0/1\n")
    q = _vcf(tmp_path, "q.vcf", "chrT\t5\t.\tC\tG\t50\tPASS\t.\tGT\t0/1\n")
    with pytest.raises(VcfError):
        compare(t, q, str(bed), reference=str(ref))

def test_truth_outside_region_not_fn(tmp_path):
    bed = tmp_path / "c.bed"; bed.write_text("chr20\t0\t80\n")
    t = _vcf(tmp_path, "t.vcf", "chr20\t5\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\nchr20\t500\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n")
    q = _vcf(tmp_path, "q.vcf", "chr20\t5\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\nchr20\t600\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n")
    m = compare(t, q, str(bed))
    s = m["metrics"]["SNP"]
    assert (s["TP"], s["FP"], s["FN"]) == (1, 0, 0)
    assert m["non_evaluated_truth_variants"] == 1 and m["non_evaluated_query_calls"] == 1

def test_interval_merge_and_clipping():
    ivs = [Interval("chr1", 0, 10), Interval("chr1", 5, 20), Interval("chr1", 30, 40), Interval("chr2", 0, 5)]
    merged = merge_intervals(ivs)
    assert tb(merged) == 20 + 10 + 5
    from nanopipe.coords import intersect, parse_region
    r = parse_region("chr20:10000000-12000000")  # 1-based inclusive
    assert (r.start, r.end) == (9999999, 12000000) and r.length() == 2000001

def test_fixture_fai_describes_bytes(tmp_path):
    d = verify_fai_against_fasta("tests/fixtures/ref.fa")
    assert d["chr20"] == 80 and d["chr1"] == 32
    bad = tmp_path / "bad.fa"; bad.write_text(">chrX\nACGT\n")
    (tmp_path / "bad.fa.fai").write_text("chrX\t999\t0\t4\t5\n")
    with pytest.raises(Exception):
        verify_fai_against_fasta(str(bad))

REP_CSV = (
    "Type,Filter,TRUTH.TOTAL,TRUTH.TP,TRUTH.FN,QUERY.TOTAL,QUERY.TP,QUERY.FP,METRIC.Recall,METRIC.Precision,METRIC.F1_Score\n"
    "SNP,PASS,10,8,2,9,8,1,0.8,0.8888888889,0.8421052632\n"
    "INDEL,PASS,4,3,1,4,3,1,0.75,0.75,0.75\n"
)


def test_happy_summary_parse_and_malformed(tmp_path):
    good = tmp_path / "happy_out.summary.csv"
    good.write_text(REP_CSV)
    out = parse_happy_summary(str(good))
    assert out["engine"] == "hap.py/vcfeval" and out["schema_version"] == "2.0"
    assert out["metrics"]["SNP"]["TP_truth"] == 8 and out["metrics"]["SNP"]["TP_query"] == 8
    assert out["metrics"]["INDEL"]["precision"] == 0.75
    bad = tmp_path / "bad.csv"; bad.write_text("")
    with pytest.raises(Exception):
        parse_happy_summary(str(bad))
    # Any non-empty CSV with unrelated headers must be rejected
    wrong = tmp_path / "wrong.csv"; wrong.write_text("not_a_metric,another_field\nhello,world\n")
    with pytest.raises(Exception):
        parse_happy_summary(str(wrong))

def test_report_without_benchmark(tmp_path):
    from nanopipe.report import write_reports
    h, j, t = str(tmp_path / "r.html"), str(tmp_path / "r.json"), str(tmp_path / "r.tsv")
    write_reports({}, {"reads": 3}, h, j, t)
    import json as _json
    assert _json.load(open(j))["benchmark_status"] == "not_requested"
    assert open(h).read() and open(t).read()

def test_manifest_schema(tmp_path):
    from nanopipe.manifest import build_manifest, write_manifest, sha256_file
    m = build_manifest(sample="HG002", model="r1041_e82_400bps_sup_v500", seed=42,
                       stages=[{"name": "qc", "exit": 0, "peak_memory_bytes": None, "peak_memory_note": "unavailable on this host"}])
    out = tmp_path / "run_manifest.json"; write_manifest(m, str(out))
    import json as _json
    loaded = _json.load(open(out))
    assert loaded["stages"][0]["peak_memory_bytes"] is None

def test_trace_manifest_observed_vs_unavailable(tmp_path):
    from nanopipe.manifest import parse_nextflow_trace, merge_trace_into_manifest
    trace = tmp_path / "trace.txt"
    trace.write_text("task_id\thash\tnative_id\tname\tstatus\texit\tsubmit\tduration\trealtime\t%cpu\tpeak_rss\tattempts\n"
                     "1\tabc\t1\tVALIDATE\tCOMPLETED\t0\t2026-01-01 00:00:00\t1s\t900ms\t50.0%\t10 MB\t1\n"
                     "2\tdef\t2\tMINIMAP2_ALIGN\tCOMPLETED\t0\t2026-01-01 00:00:01\t2s\t1.9s\t-\t-\t1\n")
    stages = parse_nextflow_trace(str(trace))
    assert stages[0]["name"] == "VALIDATE" and stages[0]["exit"] == 0
    assert stages[0]["observed_cpu_percent"] == 50.0 and stages[0]["observed_peak_rss"] == "10 MB"
    assert stages[1]["observed_cpu_percent"] is None  # unavailable stays null, never estimated
    m = merge_trace_into_manifest({"sample": "HG002"}, str(trace))
    assert m["stages"][1]["source"].startswith("nextflow-trace")


# --- Gate-1 regression tests (repair attempt 3) ---

def test_happy_representative_populates_report(tmp_path):
    # Independent-review representative CSV must populate SNP/INDEL rows end to end.
    from nanopipe.report import write_reports
    csv_path = tmp_path / "happy_out.summary.csv"
    csv_path.write_text(REP_CSV)
    parsed = parse_happy_summary(str(csv_path))
    h, j, t = str(tmp_path / "r.html"), str(tmp_path / "r.json"), str(tmp_path / "r.tsv")
    write_reports(parsed, {"reads": 3}, h, j, t)
    lines = open(t).read().splitlines()
    assert len(lines) == 3  # header + SNP + INDEL
    assert lines[1].startswith("SNP\t8\t8\t1\t2")
    assert lines[2].startswith("INDEL\t3\t3\t1\t1")
    import json as _json
    data = _json.load(open(j))
    assert data["benchmark_status"] == "completed"
    assert data["benchmark"]["metrics"]["SNP"]["recall"] == 0.8


def test_happy_wrong_numeric_and_totals_rejected(tmp_path):
    hdr = REP_CSV.splitlines()[0] + "\n"
    # non-integer count
    p = tmp_path / "a.csv"; p.write_text(hdr + "SNP,PASS,10,abc,2,9,8,1,0.8,0.9,0.84\nINDEL,PASS,4,3,1,4,3,1,0.75,0.75,0.75\n")
    with pytest.raises(Exception):
        parse_happy_summary(str(p))
    # total != TP+FN
    p = tmp_path / "b.csv"; p.write_text(hdr + "SNP,PASS,99,8,2,9,8,1,0.8,0.8888888889,0.8421052632\nINDEL,PASS,4,3,1,4,3,1,0.75,0.75,0.75\n")
    with pytest.raises(Exception):
        parse_happy_summary(str(p))
    # reported metric disagrees with counts
    p = tmp_path / "c.csv"; p.write_text(hdr + "SNP,PASS,10,8,2,9,8,1,0.1,0.8888888889,0.8421052632\nINDEL,PASS,4,3,1,4,3,1,0.75,0.75,0.75\n")
    with pytest.raises(Exception):
        parse_happy_summary(str(p))


def test_happy_missing_and_duplicate_rows_rejected(tmp_path):
    hdr = REP_CSV.splitlines()[0] + "\n"
    only_snp = tmp_path / "only.csv"; only_snp.write_text(hdr + "SNP,PASS,10,8,2,9,8,1,0.8,0.8888888889,0.8421052632\n")
    with pytest.raises(Exception):
        parse_happy_summary(str(only_snp))
    dup = tmp_path / "dup.csv"
    dup.write_text(hdr + "SNP,PASS,10,8,2,9,8,1,0.8,0.8888888889,0.8421052632\nSNP,PASS,10,8,2,9,8,1,0.8,0.8888888889,0.8421052632\nINDEL,PASS,4,3,1,4,3,1,0.75,0.75,0.75\n")
    with pytest.raises(Exception):
        parse_happy_summary(str(dup))


def test_happy_zero_denominators(tmp_path):
    hdr = REP_CSV.splitlines()[0] + "\n"
    # Defined zeros: P=R=0 -> F1=0.0 (not null)
    p = tmp_path / "z.csv"
    p.write_text(hdr + "SNP,PASS,5,0,5,5,0,5,0.0,0.0,0.0\nINDEL,PASS,0,0,0,0,0,0,0,0,0\n")
    out = parse_happy_summary(str(p))
    assert out["metrics"]["SNP"]["precision"] == 0.0 and out["metrics"]["SNP"]["recall"] == 0.0
    assert out["metrics"]["SNP"]["F1"] == 0.0
    # Genuinely undefined: no query calls and no truth variants for INDEL
    assert out["metrics"]["INDEL"]["precision"] is None and out["metrics"]["INDEL"]["recall"] is None
    assert out["metrics"]["INDEL"]["F1"] is None
    # Truth/query TP distinction: different TPs must drive P and R separately
    p2 = tmp_path / "z2.csv"
    p2.write_text(hdr + "SNP,PASS,10,8,2,12,6,6,0.8,0.5,0.6153846154\nINDEL,PASS,4,3,1,4,3,1,0.75,0.75,0.75\n")
    out2 = parse_happy_summary(str(p2))
    assert out2["metrics"]["SNP"]["TP_truth"] == 8 and out2["metrics"]["SNP"]["TP_query"] == 6
    assert out2["metrics"]["SNP"]["precision"] == 0.5 and out2["metrics"]["SNP"]["recall"] == 0.8


def test_effective_bed_region_intersection(tmp_path):
    from nanopipe.coords import build_effective_intervals, Interval
    bed = tmp_path / "conf.bed"; bed.write_text("chr20\t0\t80\n")
    merged, bases = build_effective_intervals("chr20:1-10", str(bed))
    assert merged == [Interval("chr20", 0, 10)] and bases == 10
    # Overlapping confident entries must not double-count
    bed2 = tmp_path / "conf2.bed"; bed2.write_text("chr20\t0\t50\nchr20\t40\t80\n")
    merged2, bases2 = build_effective_intervals("chr20:1-100", str(bed2))
    # chr20:1-100 -> BED 0-100 clipped to union 0-80
    assert bases2 == 80 and len(merged2) == 1
    # No region -> merged confident BED itself
    merged3, bases3 = build_effective_intervals(None, str(bed2))
    assert bases3 == 80
    # Empty intersection fails closed
    with pytest.raises(Exception):
        build_effective_intervals("chr20:500-600", str(bed))
    # Coordinate edges: single-base region and BED boundary
    merged4, bases4 = build_effective_intervals("chr20:80-80", str(bed))
    assert bases4 == 1 and merged4[0].start == 79 and merged4[0].end == 80


def test_effective_bed_rejects_bad_inputs(tmp_path):
    from nanopipe.coords import build_effective_intervals
    bad = tmp_path / "bad.bed"; bad.write_text("chr20\t50\t40\n")
    with pytest.raises(Exception):
        build_effective_intervals(None, str(bad))
    empty = tmp_path / "empty.bed"; empty.write_text("# only a comment\n")
    with pytest.raises(Exception):
        build_effective_intervals(None, str(empty))


def test_manifest_from_trace_never_invents_success(tmp_path):
    from nanopipe.manifest import build_manifest_from_trace
    trace = tmp_path / "trace.tsv"
    trace.write_text("task_id\thash\tnative_id\tname\tstatus\texit\tsubmit\tduration\trealtime\t%cpu\tpeak_rss\tattempts\n"
                     "1\ta\t1\tVALIDATE\tCOMPLETED\t0\t2026-01-01 00:00:00\t1s\t1s\t10%\t1 MB\t1\n"
                     "2\tb\t2\tMINIMAP2_ALIGN\tFAILED\t42\t2026-01-01 00:00:01\t1s\t1s\t-\t-\t1\n")
    m = build_manifest_from_trace(str(trace), sample="HG002", workflow_exit_code=1, benchmark_requested=False)
    by = {s["name"]: s for s in m["stages"]}
    assert by["MINIMAP2_ALIGN"]["exit"] == 42 and by["MINIMAP2_ALIGN"]["status"] == "FAILED"
    # Skipped downstream stages are NOT_RUN with null exit, never 0
    assert by["CLAIR3_CALL"]["status"] == "NOT_RUN" and by["CLAIR3_CALL"]["exit"] is None
    assert m["benchmark_status"] == "not_requested" and m["workflow_success"] is False
    # Requested but failed benchmark
    m2 = build_manifest_from_trace(str(trace), sample="HG002", workflow_exit_code=1, benchmark_requested=True)
    assert m2["benchmark_status"] == "failed"
    # Requested and completed benchmark
    trace2 = tmp_path / "trace2.tsv"
    trace2.write_text("task_id\thash\tnative_id\tname\tstatus\texit\tsubmit\tduration\trealtime\t%cpu\tpeak_rss\tattempts\n"
                      "1\ta\t1\tBENCHMARK\tCOMPLETED\t0\t2026-01-01 00:00:00\t1s\t1s\t10%\t1 MB\t1\n"
                      "2\tb\t2\tPARSE_BENCHMARK\tCOMPLETED\t0\t2026-01-01 00:00:01\t1s\t1s\t10%\t1 MB\t1\n")
    m3 = build_manifest_from_trace(str(trace2), sample="HG002", workflow_exit_code=0, benchmark_requested=True)
    assert m3["benchmark_status"] == "completed" and m3["workflow_success"] is True


def test_model_checkpoint_verification(tmp_path):
    # Attempt-4 regression: the old size/suffix gate accepted two million x
    # bytes as a passing checkpoint. Inventory listing is now distinct from
    # provenance and load evidence, so real mode must refuse it.
    from nanopipe.validate import (verify_model_checkpoints, check_model_compat,
                                   verify_model_provenance, check_model_load_evidence,
                                   MODEL_SHA256_PINS)
    mdir = tmp_path / "models" / "r1041_e82_400bps_sup_v500"
    mdir.mkdir(parents=True)
    (mdir / "SIMULATED-NOT-A-MODEL").write_text("dummy")
    ok, ev, _ = verify_model_checkpoints(str(mdir))
    assert ok is False and "simulated" in ev.lower()
    (mdir / "SIMULATED-NOT-A-MODEL").unlink()
    (mdir / "pileup.pt").write_bytes(b"x" * 100)
    ok, ev, _ = verify_model_checkpoints(str(mdir))
    assert ok is False  # implausibly small
    # Two million x bytes passes the inventory only (not an obvious fake)...
    (mdir / "pileup.pt").write_bytes(b"x" * 2_000_000)
    ok, ev, details = verify_model_checkpoints(str(mdir))
    assert ok is True and details["total_bytes"] >= 2_000_000
    # Published genuine pins must never let the synthetic .pt stand in for the expected TensorFlow files.
    assert "r1041_e82_400bps_sup_v500" in MODEL_SHA256_PINS
    ok_prov, ev_prov = verify_model_provenance("r1041_e82_400bps_sup_v500", details["files"])
    assert ok_prov is False and "SHA-256 mismatch" in ev_prov
    # ...and no load in the compatible image/backend has been observed.
    ok_load, ev_load = check_model_load_evidence(str(tmp_path / "models"), "r1041_e82_400bps_sup_v500")
    assert ok_load is False and "NOT RUN" in ev_load
    ok2, ev2 = check_model_compat("R10.4.1", "sup", "r1041_e82_400bps_sup_v500", model_dir=str(tmp_path / "models"))
    assert ok2 is False and "SHA-256 mismatch" in ev2


def test_doctor_and_preflight_reject_stubs(tmp_path, monkeypatch):
    # Doctor returns nonzero when mandatory tools are missing (empty PATH dir)
    import subprocess, os
    empty = tmp_path / "emptybin"; empty.mkdir()
    env = dict(os.environ); env["PATH"] = str(empty)
    proc = subprocess.run([sys.executable, "-m", "nanopipe.cli", "doctor"],
                          cwd=".", env={**env, "PYTHONPATH": "src"}, capture_output=True, text=True)
    assert proc.returncode != 0
    from nanopipe.data_prep import download_bounded, is_html_bytes
    assert is_html_bytes(b"<!DOCTYPE html><html>") is True
    assert is_html_bytes(b"ACGTACGT") is False


# --- Attempt-4 fail-closed CRAM preparation regressions (all offline/mocked) ---

class _FakeHeaders(dict):
    pass


class _FakeHTTPResp:
    """Mocked HTTP response that tracks whether the body was consumed."""
    def __init__(self, status=206, crange="bytes 0-1023/98734033761", body=b"r" * 1024):
        self._status = status
        self.headers = _FakeHeaders({"Content-Range": crange} if crange is not None else {})
        self._body = body
        self.read_calls = 0
        self.bytes_served = 0

    def getcode(self):
        return self._status

    def read(self, n=-1):
        self.read_calls += 1
        chunk = self._body[:n] if n is not None and n >= 0 else self._body
        self._body = self._body[len(chunk):]
        self.bytes_served += len(chunk)
        return chunk

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


def _opener_for(mapping, seen):
    """Build a fake urlopen: mapping url-substring -> _FakeHTTPResp factory."""
    def fake(req, timeout=None):
        url = req.full_url if hasattr(req, "full_url") else str(req)
        seen.append(url)
        for key, factory in mapping.items():
            if key in url:
                return factory()
        raise AssertionError(f"unexpected URL in offline test: {url}")
    return fake


def _good_cram_pair(body=b"r" * 1024):
    return {
        "cram": lambda: _FakeHTTPResp(206, "bytes 0-1023/98734033761", body),
        "crai": lambda: _FakeHTTPResp(206, "bytes 0-1023/12345", body),
    }


def _tiny_ref(tmp_path):
    from nanopipe.validate import write_fai
    ref = tmp_path / "ref.fa"
    ref.write_text(">chrT\nACGTACGT\n")
    write_fai(str(ref))
    return str(ref)


class _RunResult:
    def __init__(self, returncode=0, stdout="", stderr=""):
        self.returncode = returncode
        self.stdout = stdout
        self.stderr = stderr


def test_range_ignored_rejects_before_body_consumed():
    # Probe defect: Range checked on the index while the CRAM ignored Range.
    # An ignored Range (200, no Content-Range) must refuse BEFORE any
    # unbounded body is consumed.
    from nanopipe.data_prep import check_range_support
    resp = _FakeHTTPResp(status=200, crange=None, body=b"y" * 100000)
    ok, detail, nbytes = check_range_support("https://example.invalid/x.cram", _open=lambda req, timeout=None: resp)
    assert ok is False and nbytes == 0
    assert resp.read_calls == 0 and resp.bytes_served == 0  # body never touched


def test_range_malformed_and_overread_rejected(tmp_path):
    from nanopipe.data_prep import check_range_support
    bad = _FakeHTTPResp(status=206, crange="bytes 0-99/50", body=b"z" * 100)
    ok, _, _ = check_range_support("https://example.invalid/x", _open=lambda req, timeout=None: bad)
    assert ok is False and bad.read_calls == 0
    over = _FakeHTTPResp(status=206, crange="bytes 0-1023/99999", body=b"z" * 2048)
    ok2, _, _ = check_range_support("https://example.invalid/x", _open=lambda req, timeout=None: over)
    assert ok2 is False  # more than the requested 1024 bytes


def test_cram_range_required_not_just_crai(tmp_path):
    # CRAI honours Range but the CRAM object ignores it -> BLOCKED, and the
    # CRAM URL itself must have been probed.
    import nanopipe.data_prep as dp
    seen = []
    mapping = {
        "cram.crai": lambda: _FakeHTTPResp(206, "bytes 0-1023/12345", b"r" * 1024),
        "cram": lambda: _FakeHTTPResp(200, None, b"y" * 100000),
    }
    rec = dp.prepare_hg002_region(str(tmp_path / "prep"), reference=_tiny_ref(tmp_path),
                                  execute=False, _samtools="/usr/bin/samtools",
                                  _opener=_opener_for(mapping, seen))
    assert rec["status"] == "BLOCKED"
    assert any("cram" in u and "crai" not in u for u in seen)  # CRAM itself probed
    assert "CRAM range access unverified" in rec["reason"]
    assert "fastq" not in rec


def test_header_nonzero_execute_fails_no_fastq_no_zero_bytes(tmp_path):
    # Independent-probe defect: header exit nonzero after retrieval produced
    # FASTQ + VERIFIED + zero bytes. Header must come first and fail closed.
    import hashlib as _hl
    import nanopipe.data_prep as dp
    seen = []
    calls = []

    def fake_run(cmd, **kw):
        calls.append(cmd)
        return _RunResult(returncode=1, stdout="", stderr="server hiccup")

    rec = dp.prepare_hg002_region(str(tmp_path / "prep"), reference=_tiny_ref(tmp_path),
                                  execute=True, _samtools="/usr/bin/samtools",
                                  _opener=_opener_for(_good_cram_pair(), seen),
                                  _run=fake_run,
                                  _fetch_region=lambda cmd, dest, budget: (_ for _ in ()).throw(
                                      AssertionError("regional decode must not run after bad header")))
    assert rec["status"] == "FAILED" and "exited 1" in rec["reason"]
    assert "reference_identity" not in rec  # identity unknown, never claimed
    assert "fastq" not in rec and not (tmp_path / "prep" / "reads.dedup.fq").exists()
    assert rec["transferred_bytes"] == 2048  # metered probe bytes, not zero
    assert all("region.bam" not in " ".join(c) for c in calls)  # no regional decode


def test_header_missing_and_mismatch_execute_fail(tmp_path):
    import hashlib as _hl
    import nanopipe.data_prep as dp
    m5 = _hl.md5(b"ACGTACGT").hexdigest()
    for stdout, needle in (("", "no @SQ"),  # empty header
                           ("@HD\tVN:1.6\n@SQ\tSN:chrT\tLN:8\n", "M5"),  # name/length only
                           (f"@HD\tVN:1.6\n@SQ\tSN:chrT\tLN:9\tM5:{m5}\n", "length")):  # length mismatch
        seen = []
        def fake_run(cmd, _out=stdout, **kw):
            return _RunResult(returncode=0, stdout=_out, stderr="")
        rec = dp.prepare_hg002_region(str(tmp_path / "prep"), reference=_tiny_ref(tmp_path),
                                      execute=True, _samtools="/usr/bin/samtools",
                                      _opener=_opener_for(_good_cram_pair(), seen),
                                      _run=fake_run)
        assert rec["status"] == "FAILED", stdout
        assert needle in rec["reason"] or needle in rec.get("reference_identity", "")
        assert "fastq" not in rec and rec["status"] != "VERIFIED"


def test_unmetered_execute_refused_before_regional_data(tmp_path):
    # Raw htslib retrieval cannot be metered/stopped here, so --execute with
    # no metered path must refuse BEFORE reading regional data.
    import hashlib as _hl
    import nanopipe.data_prep as dp
    m5 = _hl.md5(b"ACGTACGT").hexdigest()
    header = f"@HD\tVN:1.6\n@SQ\tSN:chrT\tLN:8\tM5:{m5}\n"
    seen, calls = [], []

    def fake_run(cmd, **kw):
        calls.append(cmd)
        return _RunResult(returncode=0, stdout=header, stderr="")

    rec = dp.prepare_hg002_region(str(tmp_path / "prep"), reference=_tiny_ref(tmp_path),
                                  execute=True, _samtools="/usr/bin/samtools",
                                  _opener=_opener_for(_good_cram_pair(), seen),
                                  _run=fake_run)  # no _fetch_region: unmeterable path
    assert rec["status"] == "BLOCKED" and "meter" in rec["reason"].lower()
    assert "prerequisite" in rec["reason"].lower() or "Prerequisite" in rec["reason"]
    assert all("region.bam" not in " ".join(c) for c in calls)
    assert "fastq" not in rec and "reference_identity" in rec  # identity checked, then gated


def test_budget_exceeded_or_unenforceable(tmp_path):
    import nanopipe.data_prep as dp
    # Tiny cap: the probes themselves exceed it -> BLOCKED with budget evidence.
    seen = []
    rec = dp.prepare_hg002_region(str(tmp_path / "p1"), reference=_tiny_ref(tmp_path),
                                  execute=False, _samtools="/usr/bin/samtools",
                                  _opener=_opener_for(_good_cram_pair(), seen),
                                  _network_cap=100)
    assert rec["status"] == "BLOCKED" and "budget" in rec["reason"].lower()
    assert rec["transferred_bytes"] > 100 or "exceeded" in rec["reason"].lower()
    # Retrieval that would exceed the cap -> FAILED, no FASTQ/VERIFIED.
    import hashlib as _hl
    m5 = _hl.md5(b"ACGTACGT").hexdigest()
    header = f"@HD\tVN:1.6\n@SQ\tSN:chrT\tLN:8\tM5:{m5}\n"
    seen2 = []

    def big_fetch(cmd, dest, budget):
        budget.charge(10 ** 12, "cram-range:chr20")

    def fake_run(cmd, **kw):
        return _RunResult(returncode=0, stdout=header, stderr="")

    rec2 = dp.prepare_hg002_region(str(tmp_path / "p2"), reference=_tiny_ref(tmp_path),
                                   execute=True, _samtools="/usr/bin/samtools",
                                   _opener=_opener_for(_good_cram_pair(), seen2),
                                   _run=fake_run, _fetch_region=big_fetch)
    assert rec2["status"] == "FAILED" and "budget" in rec2["reason"].lower()
    assert "fastq" not in rec2 and rec2["status"] != "VERIFIED"


def test_simulated_metered_positive_stays_simulated(tmp_path):
    # The only passing execute path here uses injected hooks, so it must be
    # explicitly labelled simulated and carry measured bytes + identity.
    import hashlib as _hl
    import nanopipe.data_prep as dp
    m5 = _hl.md5(b"ACGTACGT").hexdigest()
    header = f"@HD\tVN:1.6\n@SQ\tSN:chrT\tLN:8\tM5:{m5}\n"
    seen, fetched = [], {}

    def metered_fetch(cmd, dest, budget):
        payload = b"B" * 4096
        with open(dest, "wb") as fh:
            fh.write(payload)
        budget.charge(len(payload), "cram-range:chr20:9900000-12100000")
        fetched["cmd"] = cmd

    def fake_run(cmd, **kw):
        if cmd[1] == "fastq":
            out = kw.get("stdout")
            out.write("@r1\nACGT\n+\nIIII\n@r1\nACGT\n+\nIIII\n@r2\nTGCA\n+\nIIII\n")
            return _RunResult(returncode=0, stdout="", stderr="")
        return _RunResult(returncode=0, stdout=header, stderr="")

    rec = dp.prepare_hg002_region(str(tmp_path / "prep"), reference=_tiny_ref(tmp_path),
                                  execute=True, _samtools="/usr/bin/samtools",
                                  _opener=_opener_for(_good_cram_pair(), seen),
                                  _run=fake_run, _fetch_region=metered_fetch)
    assert rec["status"] == "VERIFIED"
    assert rec.get("simulated") is True  # explicitly simulated, never real evidence
    assert "reference_identity" in rec and "verified" in rec["reference_identity"].lower()
    assert rec["transferred_bytes"] == 2048 + 4096
    assert rec["fastq_qc"]["reads"] == 2  # dedup kept first of the duplicated r1
    assert rec["scoring_region_1based"] == "chr20:10000000-12000000"


def test_pins_and_intervals_preserved():
    # The release is small and independent of private experiment planning files.
    import json as _json
    from pathlib import Path
    import nanopipe.data_prep as dp
    root = Path(__file__).resolve().parents[1]
    cfg = _json.loads((root / 'benchmarks/hg002-chr20/condition.json').read_text())
    assert dp.SCORING_REGION_1BASED == cfg['scoring_region_1based_inclusive']
    assert dp.RETRIEVAL_REGION_1BASED == cfg['retrieval_region_1based_inclusive']
    assert dp.CRAM_URL == cfg['source_cram']
    assert dp.CRAM_BYTES == cfg['source_cram_bytes'] == 98_734_033_761
    assert dp.FLANK_BP == cfg['flank_bp_each_side'] == 100_000


def test_preflight_refuses_without_model_evidence(tmp_path, monkeypatch):
    # Real-mode guard: name-only model match (or an x-bytes dir) is not a pass.
    import shutil as _shutil
    import nanopipe.cli as cli
    monkeypatch.setattr(_shutil, "which", lambda t: f"/usr/bin/{t}")
    fq = tmp_path / "r.fq"
    fq.write_text("@r\nACGT\n+\nIIII\n")
    ref = _tiny_ref(tmp_path)
    a = type("A", (), {"sample": "HG002", "fastq": str(fq), "reference": ref,
                       "clair3_model": "r1041_e82_400bps_sup_v500", "model_dir": None,
                       "chemistry": "R10.4.1", "basecaller": "sup",
                       "benchmark_requested": False, "out_json": str(tmp_path / "o.json")})()
    assert cli.cmd_preflight(a) != 0  # no staged files -> refused
    import json as _json
    failures = _json.load(open(str(tmp_path / "o.json")))["failures"]
    assert any("model" in f.lower() for f in failures)
    # An x-bytes staged dir is refused too (no pins, no load evidence).
    mdir = tmp_path / "models" / "r1041_e82_400bps_sup_v500"
    mdir.mkdir(parents=True)
    (mdir / "pileup.pt").write_bytes(b"x" * 2_000_000)
    a.model_dir = str(tmp_path / "models")
    assert cli.cmd_preflight(a) != 0


def test_data_prep_bounded_download_and_range(tmp_path, monkeypatch):
    from nanopipe.data_prep import download_bounded, verify_reference_against_cram_header, reference_sequence_checksums
    import nanopipe.data_prep as dp
    # Local file:// style opener substitute: use a tiny HTTP server via data URL is
    # not supported by urllib file handling here; test the guards directly instead.
    # Reference identity: matching M5 passes, name-only mismatch fails.
    ref = tmp_path / "ref.fa"; ref.write_text(">chrT\nACGTACGT\n")
    checks = reference_sequence_checksums(str(ref))
    import hashlib as _hl
    m5 = _hl.md5(b"ACGTACGT").hexdigest()
    assert checks["chrT"]["md5"] == m5 and checks["chrT"]["length"] == 8
    ok, _ = verify_reference_against_cram_header(str(ref), f"@HD\tVN:1.6\n@SQ\tSN:chrT\tLN:8\tM5:{m5}\n")
    assert ok is True
    ok2, ev2 = verify_reference_against_cram_header(str(ref), "@SQ\tSN:chrT\tLN:8\n")
    assert ok2 is False and "M5" in ev2  # name/length only is not verified identity
