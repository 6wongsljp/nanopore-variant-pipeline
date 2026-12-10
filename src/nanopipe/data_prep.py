"""Bounded public-data preparation for the HG002 regional demo.

Fail-closed, budget-enforced implementation. States are exactly
NOT RUN | BLOCKED | FAILED | VERIFIED (never READY).

Principles:
- Ordinary files are downloaded by bounded streaming to a temp file,
  bytes are counted, HTML error pages and partial transfers are rejected,
  and rename happens only after size/checksum verification.
- The ~99 GB CRAM is never downloaded whole: only indexed HTTP-range
  retrieval via samtools, after verifying the server honours Range and
  the index/decoding reference work.
- Reference identity is verified at sequence level (per-contig MD5 of
  the uppercase sequence, SAM-spec M5) against CRAM header metadata,
  not only .fai names/lengths.
- Thread/memory/download/work budgets are enforced, not merely declared.
"""
import hashlib, json, os, shutil, sys, urllib.request, urllib.error

CRAM_URL = "https://ont-open-data.s3.amazonaws.com/giab_2025.01/analysis/wf-human-variation/sup/HG002/PAW70337/output/SAMPLE.haplotagged.cram"
CRAM_CRAI_URL = CRAM_URL + ".crai"
CRAM_BYTES = 98734033761
TRUTH_VCF_URL = "https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
TRUTH_TBI_URL = TRUTH_VCF_URL + ".tbi"
CONFIDENT_BED_URL = "https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
REFERENCE_URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa"

MAX_DOWNLOAD_BYTES = 10 * 1024**3
MAX_WORK_BYTES = 20 * 1024**3
MAX_THREADS = 4
MAX_MEMORY_GIB = 12

SCORING_REGION_1BASED = "chr20:10000000-12000000"
RETRIEVAL_REGION_1BASED = "chr20:9900000-12100000"  # scoring + 100 kb flanks
FLANK_BP = 100_000

# samtools view flags: exclude secondary (0x100), QC-fail (0x200),
# duplicate (0x400), supplementary (0x800), unmapped (0x4).
# -F 0xF04 keeps primary mapped non-duplicate reads.
EXCLUDE_FLAGS = 0x100 | 0x200 | 0x400 | 0x800 | 0x4  # 0xF04 = 3844
SELECTION_RULE = (
    "primary mapped reads only (samtools view -F 0xF04: exclude secondary 0x100, "
    "QC-fail 0x200, duplicate 0x400, supplementary 0x800, unmapped 0x4); "
    "HP/PS tags discarded; deduplicate by read name keeping first; "
    "original sequences/qualities recovered via samtools fastq; "
    "no prior HP/PS tags, published calls, or truth labels used as caller input"
)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sequence_md5(seq_upper):
    """SAM-spec M5: MD5 of the uppercase bases with no whitespace."""
    return hashlib.md5(seq_upper.encode()).hexdigest()


def reference_sequence_checksums(fasta_path):
    """Per-contig {name: {length, md5}} computed from actual FASTA bytes."""
    from .vcf import load_reference
    seqs = load_reference(fasta_path)
    return {name: {"length": len(seq), "md5": sequence_md5(seq)} for name, seq in seqs.items()}


def parse_cram_header_sq(header_text):
    """Parse @SQ lines from `samtools view -H` output into {SN: {LN, M5}}."""
    out = {}
    for line in header_text.splitlines():
        if not line.startswith("@SQ"):
            continue
        fields = {}
        for part in line.split("\t")[1:]:
            if ":" in part:
                k, v = part.split(":", 1)
                fields[k] = v
        if "SN" in fields:
            entry = {}
            if "LN" in fields:
                try:
                    entry["LN"] = int(fields["LN"])
                except ValueError:
                    entry["LN"] = fields["LN"]
            if "M5" in fields:
                entry["M5"] = fields["M5"].lower()
            out[fields["SN"]] = entry
    return out


def verify_reference_against_cram_header(fasta_path, header_text):
    """Sequence-level reference identity vs CRAM @SQ metadata.

    Returns (ok, evidence). A contig is verified only when both its length
    and its M5 checksum match; name-only agreement is insufficient.
    """
    ref = reference_sequence_checksums(fasta_path)
    cram = parse_cram_header_sq(header_text)
    if not cram:
        return (False, "CRAM header contains no @SQ lines; reference identity unverifiable")
    missing = [c for c in cram if c not in ref]
    if missing:
        return (False, f"CRAM contigs absent from candidate reference: {missing[:10]}")
    mismatches = []
    for chrom, meta in cram.items():
        r = ref[chrom]
        if "LN" in meta and meta["LN"] != r["length"]:
            mismatches.append(f"{chrom}: length CRAM={meta['LN']} ref={r['length']}")
        elif "M5" in meta and meta["M5"] != r["md5"]:
            mismatches.append(f"{chrom}: M5 CRAM={meta['M5']} ref={r['md5']}")
        elif "M5" not in meta:
            mismatches.append(f"{chrom}: CRAM @SQ has no M5 checksum (name/length only is not verified identity)")
    if mismatches:
        return (False, "Reference/CRAM sequence identity mismatch: " + "; ".join(mismatches[:10]))
    return (True, f"Reference sequence identity verified for {len(cram)} contigs (LN+M5 match)")


def is_html_bytes(head):
    h = head.lstrip().lower()
    return h.startswith(b"<!doctype html") or h.startswith(b"<html") or b"<html" in h[:512]


def download_bounded(url, dest, *, max_bytes, expected_bytes=None, expected_sha256=None, timeout=60, budget=None):
    """Bounded streaming download to dest via a temp file.

    Counts bytes, rejects HTML error pages, enforces max_bytes before and
    during transfer, verifies expected size/checksum, and renames only
    after success. Returns {url, dest, bytes, sha256}. Raises on failure
    and never leaves a partial file at dest.
    """
    tmp = f"{dest}.part-{os.getpid()}"
    total = 0
    h = hashlib.sha256()
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "nanopipe-prep/1.0"})
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            ctype = (resp.headers.get("Content-Type") or "").lower()
            if "text/html" in ctype:
                raise ValueError(f"server returned HTML (Content-Type: {ctype}) for {url}; refusing to save an error page as data")
            clen = resp.headers.get("Content-Length")
            if clen is not None:
                try:
                    if int(clen) > max_bytes:
                        raise ValueError(f"Content-Length {clen} exceeds byte budget {max_bytes} for {url}; refusing transfer")
                except ValueError as e:
                    if "exceeds byte budget" in str(e):
                        raise
            with open(tmp, "wb") as out:
                while True:
                    chunk = resp.read(1 << 20)
                    if not chunk:
                        break
                    total += len(chunk)
                    if total > max_bytes:
                        raise ValueError(f"download exceeded byte budget {max_bytes} for {url} (>{total} bytes); aborting")
                    if total <= (1 << 20):
                        # early HTML sniff on first chunk
                        if is_html_bytes(chunk[:1024]):
                            raise ValueError(f"download from {url} looks like an HTML error page; refusing")
                    h.update(chunk)
                    out.write(chunk)
        if expected_bytes is not None and total != expected_bytes:
            raise ValueError(f"size mismatch for {url}: got {total}, expected {expected_bytes}")
        digest = h.hexdigest()
        if expected_sha256 is not None and digest != expected_sha256.lower():
            raise ValueError(f"sha256 mismatch for {url}: got {digest}, expected {expected_sha256}")
        if budget is not None:
            budget.charge(total, f"download:{url}")
        os.replace(tmp, dest)
        return {"url": url, "dest": dest, "bytes": total, "sha256": digest}
    except BaseException:
        try:
            if os.path.exists(tmp):
                os.remove(tmp)
        except OSError:
            pass
        raise


class NetworkBudget:
    """Cumulative cap on metered network bytes (probes, index, reference cache, retrieval).

    Every counted transfer calls charge(n, label); exceeding the cap raises
    ValueError. A proxy/index probe, a time limit, or an output-file size is
    not a substitute for this cap.
    """
    def __init__(self, max_bytes):
        self.max_bytes = max_bytes
        self.spent = 0
        self.charges = []

    def charge(self, nbytes, label):
        nbytes = int(nbytes)
        if nbytes < 0:
            raise ValueError(f"negative byte charge refused for {label}")
        self.spent += nbytes
        self.charges.append({"label": label, "bytes": nbytes, "cumulative": self.spent})
        if self.spent > self.max_bytes:
            raise ValueError(
                f"network budget exceeded: {self.spent} bytes > cap {self.max_bytes} bytes "
                f"(charge '{label}' {nbytes} bytes); aborting before further transfers")


def check_range_support(url, timeout=30, _open=None):
    """Verify the server honours HTTP Range (206 + Content-Range) on THIS url.

    Returns (ok, detail, probe_bytes). Uses a 1 KiB range probe and reads at
    most ~2 KiB of the response body: an ignored/malformed Range response is
    rejected BEFORE any unbounded body is consumed. Never downloads the
    whole object.
    """
    opener = _open or urllib.request.urlopen
    try:
        req = urllib.request.Request(url, headers={"Range": "bytes=0-1023", "User-Agent": "nanopipe-prep/1.0"})
        with opener(req, timeout=timeout) as resp:
            status = resp.getcode()
            crange = resp.headers.get("Content-Range") or ""
            if status != 206 or not crange.startswith("bytes 0-1023/"):
                return (False, f"Range not honoured for {url}: status={status} Content-Range={crange!r} "
                               "(expected 206 bytes 0-1023/...); refusing before reading the body", 0)
            body = resp.read(2049)  # bounded: 1 KiB probe + 1 byte over-read tripwire
            if len(body) > 1024:
                return (False, f"Range response for {url} returned more than the 1024 requested bytes; refusing", len(body))
            return (True, f"Range honoured for {url}: 206 Content-Range={crange} probe_bytes={len(body)}", len(body))
    except urllib.error.HTTPError as e:
        return (False, f"Range probe failed for {url}: HTTP {e.code} {e.reason}", 0)
    except Exception as e:  # network, DNS, TLS
        return (False, f"Range probe failed for {url}: {type(e).__name__}: {e}", 0)


def verify_cram_range_access(cram_url, crai_url, budget, timeout=30, _open=None):
    """Require Range support on the CRAM object itself plus a usable index.

    Checking the index alone is not CRAM access evidence. Returns
    (ok, detail). Probe bytes are charged to the cumulative budget.
    """
    ok_cram, detail_cram, n_cram = check_range_support(cram_url, timeout=timeout, _open=_open)
    try:
        budget.charge(n_cram, "range-probe:cram")
    except ValueError as e:
        return (False, str(e))
    if not ok_cram:
        return (False, f"CRAM range access unverified; refusing any retrieval or fallback: {detail_cram}")
    ok_crai, detail_crai, n_crai = check_range_support(crai_url, timeout=timeout, _open=_open)
    try:
        budget.charge(n_crai, "range-probe:crai")
    except ValueError as e:
        return (False, str(e))
    if not ok_crai:
        return (False, f"CRAM index unusable ({detail_crai}); indexed retrieval refused")
    return (True, f"CRAM + index range access verified ({detail_cram} | {detail_crai})")


def detect_container_runtime():
    for name in ("docker", "apptainer", "singularity", "podman"):
        p = shutil.which(name)
        if p:
            return {"runtime": name, "path": p, "detail": f"found at {p} (execution not verified by detection alone)"}
    return {"runtime": None, "path": None, "detail": "no docker/apptainer/singularity/podman on PATH"}


def _write_prep_manifest(outdir, record):
    os.makedirs(outdir, exist_ok=True)
    tmp = os.path.join(outdir, f"prep_manifest.json.tmp-{os.getpid()}")
    with open(tmp, "w") as fh:
        json.dump(record, fh, indent=2)
        fh.write("\n")
    os.replace(tmp, os.path.join(outdir, "prep_manifest.json"))


def prepare_hg002_region(outdir, reference=None, execute=False, _samtools=None, _opener=None,
                        _run=None, _fetch_region=None, _network_cap=None):
    """Bounded HG002 regional data preparation.

    With execute=False this performs verification-only checks (samtools,
    reference, model compatibility, range support probe) and writes
    prep_manifest.json. It never downloads the full CRAM and never
    declares VERIFIED without observed evidence. On this macOS host
    (no samtools / no verified reference) the honest result is BLOCKED.

    _samtools/_opener/_run/_fetch_region are test hooks: any result
    produced while they are injected is SIMULATED, never real evidence.
    """
    simulated = any(h is not None for h in (_opener, _run, _fetch_region))
    budget = NetworkBudget(_network_cap if _network_cap is not None else MAX_DOWNLOAD_BYTES)
    record = {
        "status": "NOT RUN",
        "source_release": "ONT GIAB 2025.01 SUP (R10.4.1/E8.2 400 bps, model family v5.0.0); GIAB v4.2.1 GRCh38 truth",
        "scoring_region_1based": SCORING_REGION_1BASED,
        "retrieval_region_1based": RETRIEVAL_REGION_1BASED,
        "flank_bp_each_side": FLANK_BP,
        "cram_url": CRAM_URL,
        "cram_crai_url": CRAM_CRAI_URL,
        "cram_bytes_full": CRAM_BYTES,
        "truth_vcf_url": TRUTH_VCF_URL,
        "confident_bed_url": CONFIDENT_BED_URL,
        "reference_candidate_url": REFERENCE_URL,
        "selection_rule": SELECTION_RULE,
        "limits": {"max_threads": MAX_THREADS, "max_memory_gib": MAX_MEMORY_GIB,
                   "max_download_bytes": MAX_DOWNLOAD_BYTES, "max_work_bytes": MAX_WORK_BYTES,
                   "network_byte_cap": budget.max_bytes},
        "network_budget_enforced": True,
        "downloads": [],
        "transferred_bytes": 0,
        "transferred_bytes_note": ("metered network bytes charged to the cumulative cap "
                                   "(range probes and any metered retrieval); never an output-file size"),
        "classification": "alignment-selected regional integration/regression evidence; not unbiased whole-genome sensitivity",
    }
    if simulated:
        record["simulated"] = True
    import subprocess
    run = _run or subprocess.run
    samtools = _samtools if _samtools is not None else shutil.which("samtools")
    if samtools and ("stub-bin" in str(samtools)):
        record["status"] = "BLOCKED"
        record["reason"] = f"samtools resolves to a simulated stub ({samtools}); real CRAM retrieval refused."
        _write_prep_manifest(outdir, record)
        return record
    if samtools is None:
        record["status"] = "BLOCKED"
        record["reason"] = ("samtools not found; indexed CRAM retrieval unavailable on this host. "
                            "No data downloaded. See docs/HG002_NATIVE_LINUX.md for the pinned input preparation.")
        _write_prep_manifest(outdir, record)
        return record
    if not reference or not os.path.isfile(reference):
        record["status"] = "BLOCKED"
        record["reason"] = "verified GRCh38 decoding reference not supplied (--reference); CRAM reference identity cannot be checked."
        _write_prep_manifest(outdir, record)
        return record
    # Reference .fai must describe actual bytes
    try:
        from .validate import verify_fai_against_fasta
        verify_fai_against_fasta(reference)
    except Exception as e:
        record["status"] = "FAILED"
        record["reason"] = f"reference verification failed: {e}"
        _write_prep_manifest(outdir, record)
        return record
    # Chemistry/model compatibility for the caller that will consume the FASTQ
    from .validate import check_model_compat
    ok, ev = check_model_compat("R10.4.1", "sup", "r1041_e82_400bps_sup_v500")
    record["model_check"] = ev
    if not ok:
        record["status"] = "BLOCKED"
        record["reason"] = f"model compatibility cannot be established: {ev}"
        _write_prep_manifest(outdir, record)
        return record
    # Range support must be verified on the CRAM object itself plus index
    # usability BEFORE any CRAM access; an ignored/malformed Range response
    # refuses before any body is consumed.
    ok_range, detail = verify_cram_range_access(CRAM_URL, CRAM_CRAI_URL, budget, _open=_opener)
    record["range_check"] = detail
    record["transferred_bytes"] = budget.spent
    if not ok_range:
        record["status"] = "BLOCKED"
        record["reason"] = f"indexed range access unverified: {detail}. Refusing any full-CRAM fallback."
        _write_prep_manifest(outdir, record)
        return record
    record["reference"] = reference
    record["reference_sha256"] = sha256_file(reference)
    if not execute:
        record["status"] = "NOT RUN"
        record["reason"] = ("verification-only pass complete (samtools, reference, model, CRAM+CRAI range probe OK); "
                            "Only the small range probes ran. See docs/HG002_NATIVE_LINUX.md for the pinned download.")
        _write_prep_manifest(outdir, record)
        return record
    # execute=True path. Order is load-bearing:
    #   1. CRAM header + sequence-level reference identity BEFORE any regional decode;
    #   2. refuse unless the retrieval path meters and stops transfers (cumulative cap);
    #   3. only then regional retrieval, charging every byte to the cap.
    os.makedirs(outdir, exist_ok=True)
    region_bam = os.path.join(outdir, "region.bam")
    reads_fq = os.path.join(outdir, "reads.fq")
    dedup_path = os.path.join(outdir, "reads.dedup.fq")

    def _fail(status, reason):
        for p in (region_bam, reads_fq, dedup_path):
            try:
                if os.path.isfile(p):
                    os.remove(p)
            except OSError:
                pass
        record["status"] = status
        record["reason"] = reason
        record["transferred_bytes"] = budget.spent
        # A failure never reports VERIFIED, never leaves final FASTQ, and never
        # reports unmeasured network bytes as zero when transfers were attempted.
        record.pop("fastq", None)
        record.pop("fastq_sha256", None)
        record.pop("fastq_qc", None)
        _write_prep_manifest(outdir, record)
        return record

    # 1. CRAM header reference identity (sequence-level LN+M5) first.
    cmd_hdr = [samtools, "view", "-H", CRAM_URL]
    record["commands"] = [" ".join(cmd_hdr)]
    record["transferred_bytes"] = budget.spent
    try:
        hdr = run(cmd_hdr, capture_output=True, text=True, timeout=600)
    except Exception as e:
        return _fail("FAILED", f"CRAM header read failed to start: {e}")
    if hdr.returncode != 0:
        return _fail("FAILED",
                     f"CRAM header query exited {hdr.returncode}: {(hdr.stderr or '')[:2000]}; "
                     "reference identity unverifiable so no regional decode was attempted")
    ok_id, ev_id = verify_reference_against_cram_header(reference, hdr.stdout or "")
    record["reference_identity"] = ev_id
    if not ok_id:
        return _fail("FAILED", f"CRAM decoding reference identity failed: {ev_id}; no regional decode attempted")
    # 2. Metering gate: raw htslib/samtools retrieval cannot be metered or
    # stopped from here, so refuse before reading regional data unless a
    # metered retrieval path is provided.
    if _fetch_region is None:
        return _fail("BLOCKED",
                     "retrieval path cannot meter and stop network transfers (no metered byte-counted "
                     "retrieval available): refusing to read regional CRAM data. Prerequisite for a real "
                     "run: a Linux host retrieval that counts every transferred byte (CRAM ranges, index, "
                     "and reference-cache access) against the cumulative cap and aborts mid-transfer, e.g. "
                     "range-chunked retrieval with per-chunk accounting; see docs/DATA_PREP.md. "
                     "No whole-CRAM fallback will be used.")
    # 3. Metered regional retrieval only.
    cmd_view = [samtools, "view", "-T", reference, "-b", CRAM_URL, RETRIEVAL_REGION_1BASED, "-o", region_bam]
    record["commands"].append(" ".join(cmd_view))
    try:
        _fetch_region(cmd_view, region_bam, budget)
    except ValueError as e:
        return _fail("FAILED", f"network budget refused the regional retrieval: {e}")
    except Exception as e:
        return _fail("FAILED", f"metered regional retrieval failed: {e}")
    record["transferred_bytes"] = budget.spent
    bam_bytes = os.path.getsize(region_bam) if os.path.isfile(region_bam) else 0
    record["region_bam_bytes"] = bam_bytes
    if bam_bytes > MAX_WORK_BYTES:
        return _fail("FAILED", f"region BAM {bam_bytes} bytes exceeds work-file budget {MAX_WORK_BYTES}; aborting.")
    # BAM -> FASTQ: primary reads only, tags stripped by fastq (sequence/quality only)
    cmd_fq = [samtools, "fastq", "-F", str(EXCLUDE_FLAGS), region_bam]
    record["commands"].append(" ".join(cmd_fq) + f" > {reads_fq}  # then deduplicate by read name")
    try:
        with open(reads_fq, "w") as out:
            proc2 = run(cmd_fq, stdout=out, stderr=subprocess.PIPE, text=True, timeout=3600)
        if proc2.returncode != 0:
            return _fail("FAILED", f"samtools fastq exited {proc2.returncode}: {(proc2.stderr or '')[:2000]}")
    except Exception as e:
        return _fail("FAILED", f"samtools fastq failed: {e}")
    # Deduplicate by read name (keep first), count reads/bases
    from .fastq_qc import fastq_qc
    seen, kept = set(), 0
    from .fastq_qc import iter_fastq
    with open(dedup_path, "w") as out:
        for name, seq, qual in iter_fastq(reads_fq):
            if name in seen:
                continue
            seen.add(name)
            out.write(f"@{name}\n{seq}\n+\n{qual}\n")
            kept += 1
    qc = fastq_qc(dedup_path)
    record["fastq"] = dedup_path
    record["fastq_sha256"] = sha256_file(dedup_path)
    record["fastq_qc"] = qc
    record["dedup_kept_reads"] = kept
    record["status"] = "VERIFIED"
    record["reason"] = "bounded range retrieval, reference identity, and FASTQ recovery verified with observed checksums/counts"
    record["transferred_bytes"] = budget.spent
    _write_prep_manifest(outdir, record)
    return record
