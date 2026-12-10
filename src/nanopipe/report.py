import json, html

# Versioned report schema (must match nanopipe.benchmark.SCHEMA_VERSION output).
REPORT_SCHEMA_VERSION = "2.0"
TSV_HEADER = "type\tTP_truth\tTP_query\tFP\tFN\ttruth_total\tquery_total\tprecision\trecall\tF1\n"


def _fmt(v):
    return "" if v is None else str(v)


def write_reports(metrics, qc, out_html, out_json, out_tsv):
    """Write HTML/JSON/TSV reports from the versioned benchmark schema.

    `metrics` is either {} / a stub {"benchmark_status": "not_requested"}
    or the dict produced by benchmark.parse_happy_summary (schema 2.0) or
    by the smoke comparator (which also exposes metrics). All three outputs
    use the same metrics mapping; empty TSV header-only output for the
    not-requested case is intentional and labelled as such.
    """
    metrics = metrics or {}
    status = metrics.get("benchmark_status") or ("completed" if metrics.get("metrics") else "not_requested")
    # Normalise legacy 'run' to 'completed'
    if status == "run":
        status = "completed"
    data = {"qc": qc or {}, "benchmark": metrics, "benchmark_status": status,
            "report_schema_version": REPORT_SCHEMA_VERSION}
    with open(out_json, "w") as fh:
        json.dump(data, fh, indent=2)
    with open(out_tsv, "w") as fh:
        fh.write(TSV_HEADER)
        if metrics.get("metrics"):
            for t in ("SNP", "INDEL"):
                s = metrics["metrics"].get(t)
                if s is None:
                    continue
                fh.write(
                    f"{t}\t{s.get('TP_truth', s.get('TP'))}\t{s.get('TP_query', s.get('TP'))}\t"
                    f"{s['FP']}\t{s['FN']}\t{s.get('truth_total', '')}\t{s.get('query_total', '')}\t"
                    f"{_fmt(s['precision'])}\t{_fmt(s['recall'])}\t{_fmt(s['F1'])}\n")
            # Any extra types beyond SNP/INDEL (smoke comparator only)
            for t, s in metrics["metrics"].items():
                if t in ("SNP", "INDEL"):
                    continue
                fh.write(
                    f"{t}\t{s.get('TP_truth', s.get('TP'))}\t{s.get('TP_query', s.get('TP'))}\t"
                    f"{s['FP']}\t{s['FN']}\t{s.get('truth_total', '')}\t{s.get('query_total', '')}\t"
                    f"{_fmt(s['precision'])}\t{_fmt(s['recall'])}\t{_fmt(s['F1'])}\n")
    rows = ""
    if metrics.get("metrics"):
        for t in ("SNP", "INDEL"):
            s = metrics["metrics"].get(t)
            if s is None:
                continue
            rows += (f"<tr><td>{html.escape(t)}</td><td>{s.get('TP_truth', s.get('TP'))}</td>"
                     f"<td>{s.get('TP_query', s.get('TP'))}</td><td>{s['FP']}</td><td>{s['FN']}</td>"
                     f"<td>{_fmt(s['precision'])}</td><td>{_fmt(s['recall'])}</td><td>{_fmt(s['F1'])}</td></tr>")
    engine = metrics.get("engine", "not run (benchmark not requested)")
    eval_bases = metrics.get("evaluable_bases", "n/a")
    eff = metrics.get("evaluation") or {}
    if eff.get("evaluable_bases") is not None:
        eval_bases = eff["evaluable_bases"]
    body = f"""<!DOCTYPE html><html><head><meta charset='utf-8'><title>Nanopore Variant Report</title></head><body>
<h1>Nanopore Germline Variant Report</h1>
<p>Benchmark status: {html.escape(str(status))}</p>
<p>Engine: {html.escape(str(engine))}</p>
<p>Evaluable bases: {html.escape(str(eval_bases))}; Non-evaluated query calls: {metrics.get('non_evaluated_query_calls', 'n/a')}</p>
<h2>Read QC</h2><pre>{html.escape(json.dumps(qc or {}, indent=2))}</pre>
<h2>Benchmark (SNP/indel separate; null/blank = undefined 0-denominator; F1=0 when P=R=0)</h2>
<table border='1'><tr><th>Type</th><th>TP (truth)</th><th>TP (query)</th><th>FP</th><th>FN</th><th>Precision</th><th>Recall</th><th>F1</th></tr>{rows}</table>
<p>Definitions: precision=QUERY.TP/(QUERY.TP+FP), recall=TRUTH.TP/(TRUTH.TP+FN), F1=2PR/(P+R). Calls outside the effective evaluation BED are not counted as FP/FN.</p>
</body></html>"""
    with open(out_html, "w") as fh:
        fh.write(body)
