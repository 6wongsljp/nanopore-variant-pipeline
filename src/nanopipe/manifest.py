import hashlib, json, os, datetime


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build_manifest(*, sample=None, reference=None, model=None, seed=None,
                   inputs=None, parameters=None, stages=None, tools=None,
                   benchmark_status="not_requested", workflow_success=None):
    """Run manifest generated from executed stages.

    `stages` entries record command, exit status, timestamps, and observed
    resource usage; unavailable measurements must be null with a note, never
    estimates presented as measurements. `benchmark_status` is one of
    not_requested | completed | failed | blocked; `workflow_success` is the
    terminal Nextflow result (True/False/None=unknown).
    """
    m = {
        "sample": sample,
        "reference": reference,
        "model": model,
        "seed": seed,
        "inputs": inputs or {},
        "parameters": parameters or {},
        "stages": stages or [],
        "tools": tools or {},
        "benchmark_status": benchmark_status,
        "workflow_success": workflow_success,
        "created_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    }
    return m


# Canonical pipeline stages in execution order.
EXPECTED_STAGES = ["VALIDATE", "READ_QC", "DOWNSAMPLE", "MINIMAP2_ALIGN",
                   "CLAIR3_CALL", "NORMALIZE_VCF", "EFFECTIVE_BED", "BENCHMARK", "PARSE_BENCHMARK",
                   "REPORT", "MANIFEST"]


def parse_nextflow_trace(path):
    """Parse a Nextflow -with-trace file into per-stage execution records.

    Trace columns (Nextflow 24.x): task_id, hash, native_id, name, status,
    exit, submit, duration, realtime, %cpu, peak_rss, peak_vmem, rchar,
    wchar, syscr, syscw, read_bytes, write_bytes, attempts.
    Observed values are kept as strings/numbers exactly as recorded;
    missing columns become None (unavailable, never estimated).
    """
    import csv
    stages = []
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            def _num(key):
                v = (row.get(key) or "").strip()
                if v in ("", "-"):
                    return None
                try:
                    return float(v.rstrip("%")) if key == "%cpu" else v
                except ValueError:
                    return v

            raw_exit = (row.get("exit") or "").strip()
            try:
                exit_val = int(raw_exit) if raw_exit not in ("", "-") else None
            except ValueError:
                exit_val = None
            stages.append({
                "name": row.get("name"),
                "status": row.get("status"),
                "exit": exit_val,
                "submit": row.get("submit"),
                "duration": row.get("duration"),
                "realtime": row.get("realtime"),
                "observed_cpu_percent": _num("%cpu"),
                "observed_peak_rss": (row.get("peak_rss") if (row.get("peak_rss") or "").strip() not in ("", "-") else None),
                "attempts": row.get("attempts"),
                "source": "nextflow-trace (observed)",
            })
    return stages


def build_manifest_from_trace(trace_path, *, sample=None, reference=None, model=None,
                              seed=None, inputs=None, parameters=None, tools=None,
                              benchmark_requested=False, workflow_exit_code=None,
                              expected_stages=None):
    """Build final run accounting from observed trace outcomes.

    Stages present in the trace keep their observed status/exit. Expected
    stages absent from the trace are recorded as NOT_RUN (never exit 0).
    Unknown exit/resource values stay null (unavailable). Benchmark status
    is derived from the BENCHMARK/PARSE_BENCHMARK trace rows and the
    requested flag, never assumed.
    """
    observed = parse_nextflow_trace(trace_path) if trace_path and os.path.isfile(trace_path) else []
    by_name = {}
    for s in observed:
        # keep the last attempt per stage name
        by_name[s["name"]] = s
    expected = list(expected_stages) if expected_stages is not None else list(EXPECTED_STAGES)
    if not benchmark_requested:
        expected = [s for s in expected if s not in ("BENCHMARK", "PARSE_BENCHMARK", "EFFECTIVE_BED")]
    stages = []
    for name in expected:
        if name in by_name:
            stages.append(by_name[name])
        else:
            stages.append({
                "name": name, "status": "NOT_RUN", "exit": None,
                "submit": None, "duration": None, "realtime": None,
                "observed_cpu_percent": None, "observed_peak_rss": None,
                "attempts": None, "source": "not observed in trace (stage did not run)",
            })
    # Any observed stage not in the expected list is still real evidence; keep it.
    for name, s in by_name.items():
        if name not in expected:
            stages.append(s)
    if not benchmark_requested:
        bench_status = "not_requested"
    else:
        bench_rows = [by_name[n] for n in ("BENCHMARK", "PARSE_BENCHMARK") if n in by_name]
        if len(bench_rows) == 2 and all(r.get("status") == "COMPLETED" and r.get("exit") == 0 for r in bench_rows):
            bench_status = "completed"
        elif bench_rows:
            bench_status = "failed"
        else:
            bench_status = "failed"  # requested but never observed -> failed/blocked, never success
    workflow_success = None
    if workflow_exit_code is not None:
        workflow_success = (workflow_exit_code == 0)
    m = build_manifest(sample=sample, reference=reference, model=model, seed=seed,
                       inputs=inputs, parameters=parameters, stages=stages,
                       tools=tools, benchmark_status=bench_status,
                       workflow_success=workflow_success)
    m["stages_source"] = f"nextflow trace: {trace_path} (observed; absent stages are NOT_RUN with exit null)"
    m["workflow_exit_code"] = workflow_exit_code
    return m


def merge_trace_into_manifest(manifest, trace_path):
    """Replace/extend manifest stages with observed trace records."""
    m = dict(manifest)
    m["stages"] = parse_nextflow_trace(trace_path)
    m["stages_source"] = f"nextflow trace: {trace_path} (observed; requested resources, if any, are labeled separately)"
    return m


def write_manifest(m, path):
    """Write a manifest atomically (temp file in same dir + os.replace)."""
    write_json_atomic(m, path)


def write_json_atomic(obj, path):
    """Atomic JSON write: write to <path>.tmp-<pid> then os.replace."""
    directory = os.path.dirname(os.path.abspath(path)) or "."
    os.makedirs(directory, exist_ok=True)
    tmp = f"{path}.tmp-{os.getpid()}"
    with open(tmp, "w") as fh:
        json.dump(obj, fh, indent=2, sort_keys=True)
        fh.write("\n")
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)
