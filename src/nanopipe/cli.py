import argparse, json, sys, shutil, os

TOOLS = ["minimap2", "samtools", "bcftools", "clair3", "nextflow", "java", "hap.py", "python3"]
MANDATORY_TOOLS = ["minimap2", "samtools", "bcftools", "nextflow", "java"]


def _is_simulated_tool(path):
    """A tool under .tools/stub-bin or a simulated stub script is not a real tool."""
    if path is None:
        return False
    p = str(path)
    if "stub-bin" in p or "/stub" in p:
        return True
    try:
        if os.path.isfile(p):
            with open(p, "rb") as fh:
                head = fh.read(512)
            if b"SIMULATED" in head or b"SIMULATED-" in head:
                return True
    except OSError:
        pass
    return False


def cmd_doctor(a):
    """Readiness check. Returns nonzero when mandatory deps are missing or simulated.

    A found filename alone is never readiness: stub-bin tools and tools
    whose script body is a simulation are reported as SIMULATED and fail
    a real-mode check.
    """
    from .data_prep import detect_container_runtime
    real_mode = getattr(a, "real", False)
    rows = []
    for t in TOOLS:
        p = shutil.which(t)
        label = p or "NOT FOUND"
        if p and _is_simulated_tool(p):
            label = f"{p} [SIMULATED - not a real tool]"
        rows.append((t, p, label))
        print(f"{t:12} {label}")
    missing = [t for t, p, _l in rows if p is None and t in MANDATORY_TOOLS]
    simulated = [t for t, p, _l in rows if p is not None and _is_simulated_tool(p) and t in MANDATORY_TOOLS + ["hap.py"]]
    runtime = detect_container_runtime()
    print(f"container_runtime {runtime.get('runtime') or 'NOT FOUND'} ({runtime.get('detail', '')})")
    # Model directory check when supplied
    model_ok = True
    if getattr(a, "model_dir", None) and getattr(a, "clair3_model", None):
        from .validate import check_model_compat
        ok, ev = check_model_compat(a.chemistry, a.basecaller, a.clair3_model, a.model_dir)
        print(f"model_check  {ev}")
        model_ok = ok
    failed = False
    if missing:
        print(f"\nBLOCKED: missing required tools: {missing}. Real calling requires the Linux container profile (see README).", file=sys.stderr)
        failed = True
    if simulated:
        print(f"\nBLOCKED: simulated/stub tools on PATH are not real dependencies: {simulated}. Remove .tools/stub-bin from PATH for a real run.", file=sys.stderr)
        failed = True
    if real_mode and runtime.get("runtime") is None:
        print("\nBLOCKED: no container runtime (docker/apptainer) found; real Clair3/hap.py images cannot run here.", file=sys.stderr)
        failed = True
    if not model_ok:
        print("\nBLOCKED: Clair3 model check failed (see above).", file=sys.stderr)
        failed = True
    if failed:
        return 1
    if simulated or missing:
        return 1
    # Even when all host tools exist, hap.py absence only blocks benchmarking, not doctor itself;
    # doctor succeeds only if mandatory tools are present and real.
    hap = shutil.which("hap.py")
    if hap is None:
        print("\nNote: hap.py not found; requested real benchmarking will be BLOCKED (exit 3).", file=sys.stderr)
    print("\nOK: mandatory host tools present (container images and model checkpoints still require a Linux run to verify).")
    return 0


def cmd_validate(a):
    from .validate import validate_sample_id, check_readable, load_fai, verify_fai_against_fasta, check_contigs_in_ref, check_model_compat, ValidationError
    from .coords import parse_region
    try:
        validate_sample_id(a.sample)
        check_readable(a.fastq, "FASTQ")
        check_readable(a.reference, "reference")
        d = verify_fai_against_fasta(a.reference) if a.verify_fasta else load_fai(a.reference)
        print(f"OK sample={a.sample} ref_contigs={len(d)}")
        if a.region:
            r = parse_region(a.region)
            check_contigs_in_ref([r.chrom], d)
            print(f"Region {a.region} -> BED {r.chrom}:{r.start}-{r.end} (0-based half-open), length={r.length()}")
        if a.clair3_model:
            ok, ev = check_model_compat(a.chemistry, a.basecaller, a.clair3_model, a.model_dir)
            print(ev)
            if not ok and not a.allow_unverified_model:
                print("ERROR: model mismatch; refusing.", file=sys.stderr)
                return 2
    except ValidationError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 2
    return 0


def cmd_faidx(a):
    from .validate import write_fai
    print(write_fai(a.reference))
    return 0


def cmd_qc(a):
    from .fastq_qc import fastq_qc
    print(json.dumps(fastq_qc(a.fastq), indent=2))
    return 0


def cmd_downsample(a):
    from .downsample import downsample_fastq
    print(json.dumps(downsample_fastq(a.input, a.output, a.fraction, a.seed), indent=2))
    return 0


def cmd_benchmark(a):
    # Production benchmarking requires hap.py. The Python comparator is
    # smoke-only and must be requested explicitly with --smoke.
    if not a.smoke:
        if shutil.which("hap.py") is None:
            print("BLOCKED: hap.py not found. Real benchmarking requires hap.py/vcfeval. "
                  "Use --smoke for synthetic smoke comparison only (never GIAB performance).", file=sys.stderr)
            return 3
        print("hap.py found; run via Nextflow BENCHMARK process (parse_happy_summary).", file=sys.stderr)
        return 3
    from .benchmark import compare
    m = compare(a.truth, a.query, a.confident_bed, a.region, a.reference)
    m["mode"] = "smoke"
    print(json.dumps(m, indent=2))
    if a.out_json:
        with open(a.out_json, "w") as fh:
            json.dump(m, fh, indent=2)
    return 0


def cmd_manifest_from_trace(a):
    from .manifest import merge_trace_into_manifest, write_manifest
    base = json.load(open(a.manifest)) if a.manifest else {}
    m = merge_trace_into_manifest(base, a.trace)
    write_manifest(m, a.output)
    print(f"Wrote {a.output} with {len(m['stages'])} observed stage records")
    return 0


def cmd_effective_bed(a):
    """Build effective_eval.bed = region ∩ confident BED (merged union)."""
    from .coords import build_effective_intervals, write_bed, intervals_to_dicts
    from .validate import load_fai
    from .manifest import sha256_file, write_json_atomic
    ref_dict = None
    if a.reference:
        # reference may be FASTA (needs .fai) ; load_fai handles both
        ref_dict = load_fai(a.reference)
    try:
        merged, bases = build_effective_intervals(a.region, a.confident_bed, ref_dict=ref_dict)
    except (ValueError, FileNotFoundError) as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 2
    write_bed(merged, a.output)
    meta = {
        "requested_region": a.region,
        "confident_bed": a.confident_bed,
        "effective_bed": a.output,
        "effective_bed_sha256": sha256_file(a.output),
        "intervals": intervals_to_dicts(merged),
        "evaluable_bases": bases,
        "coordinate_system": "BED 0-based half-open; requested region is 1-based inclusive converted via coords.one_based_to_bed",
        "note": "Scoring interval only. Retrieval flanks are distinct and must not be scored.",
    }
    if a.metadata:
        write_json_atomic(meta, a.metadata)
    print(json.dumps(meta, indent=2))
    return 0


def cmd_happy2json(a):
    """Parse a hap.py summary.csv into schema-2.0 benchmark.json (strict).

    Missing file, missing hap.py output, or malformed CSV exits nonzero
    (BLOCKED/FAILED for a requested benchmark) instead of emitting an
    empty success.
    """
    from .benchmark import parse_happy_summary
    from .manifest import write_json_atomic
    if not os.path.isfile(a.summary_csv):
        print(f"BLOCKED: hap.py summary not found: {a.summary_csv} (comparator did not produce output)", file=sys.stderr)
        return 3
    try:
        data = parse_happy_summary(a.summary_csv)
    except (ValueError, FileNotFoundError) as e:
        print(f"FAILED: {e}", file=sys.stderr)
        return 3
    # Attach evaluation metadata when supplied (effective BED identity)
    if getattr(a, "effective_bed", None):
        from .manifest import sha256_file
        from .coords import load_bed, total_bases, intervals_to_dicts
        try:
            ivs = load_bed(a.effective_bed)
            data["evaluation"] = {
                "effective_bed": a.effective_bed,
                "effective_bed_sha256": sha256_file(a.effective_bed),
                "intervals": intervals_to_dicts(ivs),
                "evaluable_bases": total_bases(ivs),
            }
            data["evaluable_bases"] = total_bases(ivs)
        except (ValueError, FileNotFoundError) as e:
            print(f"FAILED: effective BED invalid: {e}", file=sys.stderr)
            return 3
    if getattr(a, "evaluation_json", None) and os.path.isfile(a.evaluation_json):
        try:
            ev = json.load(open(a.evaluation_json))
            data["evaluation"] = ev
            if ev.get("evaluable_bases") is not None:
                data["evaluable_bases"] = ev["evaluable_bases"]
        except (ValueError, OSError) as e:
            print(f"FAILED: evaluation metadata invalid: {e}", file=sys.stderr)
            return 3
    write_json_atomic(data, a.out_json)
    print(f"Wrote {a.out_json}")
    return 0


def cmd_report(a):
    from .report import write_reports
    metrics = json.load(open(a.benchmark_json)) if a.benchmark_json and a.benchmark_json != "NONE" else {}
    qc = json.load(open(a.qc_json)) if a.qc_json else {}
    # A benchmark_json that claims completion must carry metrics; an empty
    # metrics dict with a completed status is a wiring failure, not success.
    if metrics.get("benchmark_status") == "completed" and not metrics.get("metrics"):
        print("FAILED: benchmark_status=completed but no metrics present (parser/report bridge broken)", file=sys.stderr)
        return 3
    write_reports(metrics, qc, a.out_html, a.out_json, a.out_tsv)
    print(f"Wrote {a.out_html}, {a.out_json}, {a.out_tsv}")
    return 0


def cmd_manifest(a):
    """In-workflow manifest helper (legacy).

    Kept for compatibility but now records only the stages explicitly
    listed with their caller-supplied observed exit; the authoritative
    final accounting is produced post-run by `finalize-run` from the
    Nextflow trace (see cmd_finalize_run). This helper never invents
    exit 0 for stages it did not observe: callers must pass observed
    exits via --observed JSON or use finalize-run.
    """
    from .manifest import sha256_file, build_manifest, write_manifest
    files = {}
    for p in (a.inputs or []):
        if os.path.isfile(p):
            files[p] = {"sha256": sha256_file(p), "bytes": os.path.getsize(p)}
    stages = []
    if getattr(a, "observed", None):
        observed = json.load(open(a.observed))
        stages = observed.get("stages", observed) if isinstance(observed, dict) else observed
    elif a.executed_stages:
        # Explicit stage names without observed exits: record as NOT_RUN
        # placeholders rather than false successes. Authoritative exits
        # come from finalize-run.
        for name in a.executed_stages.split(","):
            if name.strip():
                stages.append({"name": name.strip(), "status": "NOT_RUN", "exit": None,
                               "source": "listed without observed exit; see finalize-run trace manifest"})
    m = build_manifest(sample=a.sample, reference=a.reference, model=a.model, seed=a.seed,
                       inputs=files, stages=stages,
                       parameters={k: str(v) for k, v in vars(a).items() if k != "fn"},
                       benchmark_status=getattr(a, "benchmark_status", "not_requested") or "not_requested")
    m.pop("token", None)
    write_manifest(m, a.output)
    print(f"Wrote {a.output}")
    return 0


def cmd_finalize_run(a):
    """Finalize run accounting from the Nextflow trace after Nextflow exits.

    This is the authoritative manifest writer: it reads observed stage
    outcomes (no polling/sleeping; invoked once by the wrapper after the
    Nextflow process terminates) and writes run_manifest.json atomically.
    """
    from .manifest import build_manifest_from_trace, write_manifest, sha256_file
    inputs = {}
    for p in (a.inputs or []):
        if p and os.path.isfile(p):
            inputs[p] = {"sha256": sha256_file(p), "bytes": os.path.getsize(p)}
    params = {}
    if a.parameters_json and os.path.isfile(a.parameters_json):
        params = json.load(open(a.parameters_json))
    m = build_manifest_from_trace(
        a.trace, sample=a.sample, reference=a.reference, model=a.model, seed=a.seed,
        inputs=inputs, parameters=params,
        benchmark_requested=bool(a.benchmark_requested),
        workflow_exit_code=a.workflow_exit_code)
    # Enrich with tool versions when a versions file was captured
    if a.versions_json and os.path.isfile(a.versions_json):
        try:
            m["tools"] = json.load(open(a.versions_json))
        except (ValueError, OSError):
            m["tools"] = {}
    write_manifest(m, a.output)
    print(f"Wrote {a.output}: workflow_success={m['workflow_success']} benchmark_status={m['benchmark_status']} stages={len(m['stages'])}")
    # Fail-closed: a failed workflow must exit nonzero from the wrapper
    return 0 if m["workflow_success"] else 1


# Public bounded HG002 demo. chr20:10000000-12000000
# 1-based inclusive + 100 kb flank -> 1-based retrieval chr20:9900000-12100000.
CRAM_URL = "https://ont-open-data.s3.amazonaws.com/giab_2025.01/analysis/wf-human-variation/sup/HG002/PAW70337/output/SAMPLE.haplotagged.cram"
CRAM_CRAI_URL = CRAM_URL + ".crai"
CRAM_BYTES = 98734033761  # ~99 GB full file: NEVER download whole.
MAX_DOWNLOAD_BYTES = 10 * 1024**3
MAX_WORK_BYTES = 20 * 1024**3


def cmd_prep_demo(a):
    """Probe legacy inputs without launching regional retrieval.

    The pinned HG002 entry point is scripts/prepare_hg002.py. The legacy
    command cannot enforce all remote reads and refuses --execute.
    """
    if a.execute:
        print("BLOCKED: use scripts/prepare_hg002.py for metered HG002 retrieval; see docs/HG002_NATIVE_LINUX.md.", file=sys.stderr)
        return 3
    from .data_prep import prepare_hg002_region
    result = prepare_hg002_region(
        outdir=a.outdir, reference=a.reference, execute=False)
    status = result.get("status")
    print(f"prep status={status}: {result.get('reason', '')}", file=sys.stderr if status in ("BLOCKED", "FAILED") else sys.stdout)
    return 0 if status == "VERIFIED" else 3


def cmd_check_model(a):
    from .validate import check_model_compat
    ok, ev = check_model_compat(a.chemistry, a.basecaller, a.clair3_model, a.model_dir)
    print(ev)
    return 0 if ok else 3


def cmd_preflight(a):
    """Real-mode preflight: fail-closed checks before any calling.

    Rejects simulated tools, dummy models, missing indexes, and
    unverified reference identity. Returns nonzero on any blocker.
    """
    from .validate import check_model_compat, load_fai, ValidationError
    failures = []
    # Tools must be real (not stub-bin)
    for t in ("minimap2", "samtools", "bcftools"):
        p = shutil.which(t)
        if p is None:
            failures.append(f"{t} not found on PATH")
        elif _is_simulated_tool(p):
            failures.append(f"{t} resolves to a simulated stub ({p}); real run refused")
    hap = shutil.which("hap.py")
    if a.benchmark_requested:
        if hap is None:
            failures.append("hap.py not found but benchmarking was requested (BLOCKED)")
        elif _is_simulated_tool(hap):
            failures.append(f"hap.py resolves to a simulated stub ({hap}); real benchmark refused")
    if a.reference:
        if not os.path.isfile(a.reference):
            failures.append(f"reference not found: {a.reference}")
        else:
            try:
                load_fai(a.reference)
            except ValidationError as e:
                failures.append(str(e))
    else:
        failures.append("no --reference supplied")
    if a.fastq:
        if not os.path.isfile(a.fastq):
            failures.append(f"FASTQ not found: {a.fastq}")
        elif os.path.getsize(a.fastq) == 0:
            failures.append(f"FASTQ is empty: {a.fastq}")
    if a.clair3_model:
        if not a.model_dir:
            failures.append("no --model_dir supplied: name-only model match is not compatibility proof; "
                            "a real run requires staged checkpoints with provenance pins and load evidence")
        ok, ev = check_model_compat(a.chemistry, a.basecaller, a.clair3_model, a.model_dir)
        print(ev)
        if not ok:
            failures.append(f"model check failed: {ev}")
    else:
        failures.append("no --clair3_model supplied (silent model selection is forbidden)")
    if a.model_dir:
        # also reject a models dir that is itself a stub tree
        if "stub" in str(a.model_dir):
            failures.append(f"model_dir looks simulated: {a.model_dir}")
    record = {"preflight": "FAILED" if failures else "PASSED", "failures": failures}
    if a.out_json:
        from .manifest import write_json_atomic
        write_json_atomic(record, a.out_json)
    if failures:
        for f in failures:
            print(f"BLOCKED: {f}", file=sys.stderr)
        return 1
    print("Preflight passed: required tools and local input/model checks passed. No benchmark has been run by this check.")
    return 0


def main(argv=None):
    p = argparse.ArgumentParser(prog="nanopipe", description="Nanopore germline variant pipeline helpers")
    sub = p.add_subparsers(dest="cmd", required=True)
    doc = sub.add_parser("doctor")
    doc.add_argument("--real", action="store_true", help="require a container runtime for real mode")
    doc.add_argument("--model_dir"); doc.add_argument("--clair3_model")
    doc.add_argument("--chemistry", default="R10.4.1"); doc.add_argument("--basecaller", default="sup")
    doc.set_defaults(fn=cmd_doctor)
    v = sub.add_parser("validate")
    v.add_argument("--sample", required=True); v.add_argument("--fastq", required=True)
    v.add_argument("--reference", required=True); v.add_argument("--region")
    v.add_argument("--clair3_model"); v.add_argument("--model_dir")
    v.add_argument("--chemistry", default="R10.4.1"); v.add_argument("--basecaller", default="sup")
    v.add_argument("--verify_fasta", action="store_true")
    v.add_argument("--allow_unverified_model", action="store_true")
    v.set_defaults(fn=cmd_validate)
    fx = sub.add_parser("faidx"); fx.add_argument("reference"); fx.set_defaults(fn=cmd_faidx)
    q = sub.add_parser("qc"); q.add_argument("--fastq", required=True); q.set_defaults(fn=cmd_qc)
    d = sub.add_parser("downsample")
    d.add_argument("--input", required=True); d.add_argument("--output", required=True)
    d.add_argument("--fraction", type=float, required=True); d.add_argument("--seed", type=int, default=42)
    d.set_defaults(fn=cmd_downsample)
    b = sub.add_parser("benchmark")
    b.add_argument("--truth", required=True); b.add_argument("--query", required=True)
    b.add_argument("--confident_bed"); b.add_argument("--region"); b.add_argument("--reference")
    b.add_argument("--out_json"); b.add_argument("--smoke", action="store_true",
                   help="synthetic smoke comparator only; NOT GIAB performance")
    b.set_defaults(fn=cmd_benchmark)
    eb = sub.add_parser("effective-bed")
    eb.add_argument("--region"); eb.add_argument("--confident_bed", required=True)
    eb.add_argument("--reference"); eb.add_argument("--output", required=True)
    eb.add_argument("--metadata")
    eb.set_defaults(fn=cmd_effective_bed)
    hj = sub.add_parser("happy2json")
    hj.add_argument("summary_csv"); hj.add_argument("out_json")
    hj.add_argument("--effective_bed"); hj.add_argument("--evaluation_json")
    hj.set_defaults(fn=cmd_happy2json)
    mt = sub.add_parser("manifest-from-trace"); mt.add_argument("--manifest"); mt.add_argument("--trace", required=True); mt.add_argument("--output", default="run_manifest.json"); mt.set_defaults(fn=cmd_manifest_from_trace)
    fr = sub.add_parser("finalize-run")
    fr.add_argument("--trace", required=True); fr.add_argument("--output", default="run_manifest.json")
    fr.add_argument("--sample"); fr.add_argument("--reference"); fr.add_argument("--model")
    fr.add_argument("--seed", type=int, default=42); fr.add_argument("--inputs", nargs="*")
    fr.add_argument("--parameters_json"); fr.add_argument("--versions_json")
    fr.add_argument("--benchmark_requested", action="store_true")
    fr.add_argument("--workflow_exit_code", type=int, default=None)
    fr.set_defaults(fn=cmd_finalize_run)
    cm = sub.add_parser("check-model")
    cm.add_argument("--clair3_model", required=True); cm.add_argument("--model_dir", required=True)
    cm.add_argument("--chemistry", default="R10.4.1"); cm.add_argument("--basecaller", default="sup")
    cm.set_defaults(fn=cmd_check_model)
    pf = sub.add_parser("preflight")
    pf.add_argument("--sample"); pf.add_argument("--fastq"); pf.add_argument("--reference")
    pf.add_argument("--clair3_model"); pf.add_argument("--model_dir")
    pf.add_argument("--chemistry", default="R10.4.1"); pf.add_argument("--basecaller", default="sup")
    pf.add_argument("--benchmark_requested", action="store_true")
    pf.add_argument("--out_json")
    pf.set_defaults(fn=cmd_preflight)
    r = sub.add_parser("report")
    r.add_argument("--benchmark_json"); r.add_argument("--qc_json")
    r.add_argument("--out_html", default="report.html"); r.add_argument("--out_json", default="report.json")
    r.add_argument("--out_tsv", default="report.tsv"); r.set_defaults(fn=cmd_report)
    m = sub.add_parser("manifest")
    m.add_argument("--sample", required=True); m.add_argument("--reference"); m.add_argument("--model")
    m.add_argument("--seed", type=int, default=42); m.add_argument("--inputs", nargs="*"); m.add_argument("--executed_stages", default="")
    m.add_argument("--observed"); m.add_argument("--benchmark_status", default="not_requested")
    m.add_argument("--output", default="run_manifest.json"); m.set_defaults(fn=cmd_manifest)
    pd = sub.add_parser("prep-demo")
    pd.add_argument("--reference"); pd.add_argument("--outdir", default="data/demo")
    pd.add_argument("--execute", action="store_true", help="attempt bounded retrieval (default: verify-only, no large transfer)")
    pd.set_defaults(fn=cmd_prep_demo)
    a = p.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
