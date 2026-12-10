"""Smoke comparator (synthetic/CI only) + hap.py output parsing.

IMPORTANT: `compare()` is a restricted Python comparator for synthetic smoke
tests. It is NOT an allele/haplotype-aware production benchmark and its scores
must never be reported as GIAB performance. Real benchmarking uses hap.py
with RTG vcfeval (see `parse_happy_summary`). The Nextflow BENCHMARK process
fails (BLOCKED/FAILED) when hap.py is missing/fails; it never falls back to
this comparator automatically.

Repairs vs first attempt:
- Genotype keys use canonical GT (0/1 == 1/0) via vcf.canonical_gt.
- With a reference FASTA, indels are left-aligned so equivalent repeat
  deletions match. Without a reference, position-ambiguous indel
  discrepancies are reported as UNSUPPORTED, not FP/FN.
- F1 is 0.0 when precision and recall are both defined and zero.
"""
from .vcf import parse_vcf, classify, normalize, is_pass, load_reference, check_ref_allele, VcfError
from .coords import load_bed, intersect, parse_region, merge_intervals, total_bases

ENGINE_SMOKE = "nanopipe-python-smoke (trim+left-align, genotype-keyed; NOT hap.py/vcfeval; synthetic/smoke only)"


def _in_regions(rec, regions):
    if regions is None:
        return True
    pos0 = rec["pos"] - 1
    return any(r.chrom == rec["chrom"] and r.start <= pos0 < r.end for r in regions)


def _metrics(tp, fp, fn):
    precision = (tp / (tp + fp)) if (tp + fp) > 0 else None
    recall = (tp / (tp + fn)) if (tp + fn) > 0 else None
    if precision is None or recall is None:
        f1 = None
    elif (precision + recall) == 0:
        f1 = 0.0
    else:
        f1 = 2 * precision * recall / (precision + recall)
    out = {"TP": tp, "FP": fp, "FN": fn, "precision": precision, "recall": recall, "F1": f1}
    if precision is None:
        out["precision_note"] = "undefined: no evaluated query calls (TP+FP=0)"
    if recall is None:
        out["recall_note"] = "undefined: no evaluated truth variants (TP+FN=0)"
    if f1 is None and precision is not None and recall is not None:
        out["F1_note"] = "undefined: precision+recall undefined"
    return out


def compare(truth_path, query_path, confident_bed=None, region=None, reference=None):
    truth = parse_vcf(truth_path)
    query = [r for r in parse_vcf(query_path) if is_pass(r)]
    refseqs = load_reference(reference) if reference else None
    if refseqs is not None:
        for rec in truth + query:
            err = check_ref_allele(rec, refseqs)
            if err:
                raise VcfError(f"reference allele check failed: {err}")
    regions = None
    merged = None
    evaluable = None
    if confident_bed:
        regions = load_bed(confident_bed)
        if region:
            r = parse_region(region)
            regions = [i for i in (intersect(x, r) for x in regions) if i]
        merged = merge_intervals(regions)
        regions = merged
        evaluable = total_bases(merged)

    def keyset(recs):
        d = {}
        for r in recs:
            if not _in_regions(r, regions):
                continue
            d[normalize(r, refseqs)] = r
        return d

    T, Q = keyset(truth), keyset(query)
    stats = {}
    unsupported = 0
    for typ in ("SNP", "INDEL"):
        tkeys = {k for k, r in T.items() if classify(r["ref"], r["alt"]) == typ}
        qkeys = {k for k, r in Q.items() if classify(r["ref"], r["alt"]) == typ}
        tp_keys = tkeys & qkeys
        fp_keys = qkeys - tkeys
        fn_keys = tkeys - qkeys
        # Without a reference, indel discrepancies that share chrom + allele
        # lengths and sit within one repeat unit are position-ambiguous:
        # mark unsupported instead of claiming biological discordance.
        if typ == "INDEL" and refseqs is None and fp_keys and fn_keys:
            still_fp, used_fn = set(), set()
            for fk in list(fp_keys):
                for tk in list(fn_keys):
                    if tk in used_fn:
                        continue
                    if (fk[0] == tk[0] and len(fk[2]) == len(tk[2]) and len(fk[3]) == len(tk[3])
                            and fk[4] == tk[4] and abs(fk[1] - tk[1]) <= max(len(fk[2]), len(tk[2]))):
                        still_fp.add(fk)
                        used_fn.add(tk)
                        break
            matched_pairs = len(used_fn)
            if matched_pairs:
                unsupported += matched_pairs
                fp_keys = fp_keys - still_fp
                fn_keys = fn_keys - used_fn
        stats[typ] = _metrics(len(tp_keys), len(fp_keys), len(fn_keys))
    outside = len([r for r in query if not _in_regions(r, regions)]) if regions is not None else 0
    truth_outside = len([r for r in truth if not _in_regions(r, regions)]) if regions is not None else 0
    return {
        "engine": ENGINE_SMOKE,
        "smoke_only": True,
        "warning": "Smoke comparator scores are NOT GIAB performance; use hap.py/vcfeval for real benchmarking.",
        "evaluable_bases": evaluable,
        "evaluation_intervals": ([{"chrom": i.chrom, "start": i.start, "end": i.end} for i in merged] if merged is not None else None),
        "non_evaluated_query_calls": outside,
        "non_evaluated_truth_variants": truth_outside,
        "unsupported_indel_pairs": unsupported,
        "metrics": stats,
        "metric_definitions": {
            "precision": "TP/(TP+FP) over evaluated calls only",
            "recall": "TP/(TP+FN) over evaluated truth only",
            "F1": "2*P*R/(P+R); 0.0 when P=R=0 (both defined); null only when P or R undefined",
        },
    }


SCHEMA_VERSION = "2.0"
# hap.py extended.csv aggregate columns; the short summary lacks QUERY.TP.
HAPPY_REQUIRED_COLUMNS = [
    "Type", "Filter",
    "TRUTH.TOTAL", "TRUTH.TP", "TRUTH.FN",
    "QUERY.TOTAL", "QUERY.TP", "QUERY.FP",
    "METRIC.Recall", "METRIC.Precision", "METRIC.F1_Score",
]
HAPPY_COUNT_COLUMNS = ["TRUTH.TOTAL", "TRUTH.TP", "TRUTH.FN", "QUERY.TOTAL", "QUERY.TP", "QUERY.FP"]
HAPPY_TYPES = ("SNP", "INDEL")


def _parse_count(value, col, row_label):
    if value is None or str(value).strip() == "":
        raise ValueError(f"hap.py summary {row_label}: missing count in column {col}")
    s = str(value).strip()
    try:
        # counts must be integers; floats like 8.0 are malformed
        if "." in s or "e" in s.lower():
            raise ValueError("non-integer")
        n = int(s)
    except ValueError:
        raise ValueError(f"hap.py summary {row_label}: column {col} is not an integer count: {value!r}") from None
    if n < 0:
        raise ValueError(f"hap.py summary {row_label}: column {col} is negative: {n}")
    return n


def _parse_metric(value, col, row_label):
    if value is None or str(value).strip() == "" or str(value).strip() == "-":
        return None
    try:
        f = float(str(value).strip())
    except ValueError:
        raise ValueError(f"hap.py summary {row_label}: column {col} is not numeric: {value!r}") from None
    if not (0.0 <= f <= 1.0):
        raise ValueError(f"hap.py summary {row_label}: column {col} out of [0,1]: {f}")
    return f


def _compute_metrics(tp_truth, tp_query, fp, fn):
    """Precision uses query-side TP; recall uses truth-side TP.

    hap.py distinguishes TRUTH.TP (truth variants found) from QUERY.TP
    (query calls matching truth). They differ for complex representations.
    Never substitute one for the other.
    """
    precision = (tp_query / (tp_query + fp)) if (tp_query + fp) > 0 else None
    recall = (tp_truth / (tp_truth + fn)) if (tp_truth + fn) > 0 else None
    if precision is None or recall is None:
        f1 = None
    elif (precision + recall) == 0:
        f1 = 0.0
    else:
        f1 = 2 * precision * recall / (precision + recall)
    out = {
        "TP_truth": tp_truth,
        "TP_query": tp_query,
        "TP": tp_query,  # legacy display alias; origin is QUERY.TP (see counts_origin)
        "FP": fp,
        "FN": fn,
        "precision": precision,
        "recall": recall,
        "F1": f1,
        "counts_origin": {
            "TP_truth": "TRUTH.TP",
            "TP_query": "QUERY.TP",
            "TP": "QUERY.TP",
            "FP": "QUERY.FP",
            "FN": "TRUTH.FN",
            "truth_total": "TRUTH.TOTAL",
            "query_total": "QUERY.TOTAL",
        },
    }
    if precision is None:
        out["precision_note"] = "undefined: no evaluated query calls (QUERY.TP+QUERY.FP=0)"
    if recall is None:
        out["recall_note"] = "undefined: no evaluated truth variants (TRUTH.TP+TRUTH.FN=0)"
    if f1 is None and (precision is not None or recall is not None):
        out["F1_note"] = "undefined: precision or recall undefined (zero denominator)"
    return out


def parse_happy_summary(path):
    """Parse and validate hap.py summary CSV into the versioned internal schema.

    Schema v2.0 is consumed identically by JSON, TSV and HTML reports:
      {schema_version, engine, benchmark_status, source_summary, metrics: {SNP, INDEL}}

    Validation (fail-closed, never accept any non-empty CSV):
    - header must contain all HAPPY_REQUIRED_COLUMNS
    - exactly one selected overall PASS row per Type in {SNP, INDEL}
    - TRUTH.TOTAL == TRUTH.TP+TRUTH.FN; QUERY.TOTAL == QUERY.TP+QUERY.FP+QUERY.UNK
      (unknown calls are outside evaluation and do not enter precision)
    - reported METRIC.* must agree with recomputed values (tolerance 1e-3)
    Raises ValueError on any violation.
    """
    import csv
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        if reader.fieldnames is None:
            raise ValueError(f"hap.py summary has no header: {path}")
        fieldnames = [f.strip() for f in reader.fieldnames if f is not None]
        missing = [c for c in HAPPY_REQUIRED_COLUMNS if c not in fieldnames]
        if missing:
            raise ValueError(
                f"hap.py summary {path}: missing required columns {missing}; "
                f"found {fieldnames}. Not a valid hap.py/vcfeval summary.")
        rows = [r for r in reader if r and any((v or "").strip() for v in r.values())]
    if not rows:
        raise ValueError(f"hap.py summary is empty/malformed: {path}")
    # Normalise keys (strip whitespace)
    norm_rows = []
    for r in rows:
        norm_rows.append({(k.strip() if k else k): (v.strip() if isinstance(v, str) else v) for k, v in r.items()})
    # Extended CSV has stratification, genotype and threshold rows. Keep
    # only the unstratified, unthresholded aggregate, not TS_contained
    # duplicates or metrics for a single genotype/variant subtype.
    dimensions = ('Subtype', 'Subset', 'Genotype', 'QQ')
    selected = {}
    for r in norm_rows:
        typ = (r.get("Type") or "").strip()
        filt = (r.get("Filter") or "").strip()
        if filt != 'PASS' or any(r.get(key) != '*' for key in dimensions if key in fieldnames):
            continue
        if typ not in HAPPY_TYPES:
            continue
        if typ in selected:
            raise ValueError(f"hap.py summary {path}: duplicate selected row for Type={typ} Filter=PASS")
        selected[typ] = r
    missing_types = [t for t in HAPPY_TYPES if t not in selected]
    if missing_types:
        raise ValueError(
            f"hap.py summary {path}: missing selected PASS rows for types {missing_types}; "
            f"found types {sorted({(r.get('Type') or '').strip() for r in norm_rows})}")
    metrics = {}
    for typ in HAPPY_TYPES:
        r = selected[typ]
        label = f"Type={typ}"
        counts = {c: _parse_count(r.get(c), c, label) for c in HAPPY_COUNT_COLUMNS}
        truth_total, truth_tp, truth_fn = counts["TRUTH.TOTAL"], counts["TRUTH.TP"], counts["TRUTH.FN"]
        query_total, query_tp, query_fp = counts["QUERY.TOTAL"], counts["QUERY.TP"], counts["QUERY.FP"]
        if truth_total != truth_tp + truth_fn:
            raise ValueError(
                f"hap.py summary {label}: TRUTH.TOTAL ({truth_total}) != TRUTH.TP+TRUTH.FN ({truth_tp}+{truth_fn})")
        query_unk = _parse_count(r.get('QUERY.UNK'), 'QUERY.UNK', label) if 'QUERY.UNK' in fieldnames else 0
        if query_total != query_tp + query_fp + query_unk:
            raise ValueError(
                f"hap.py summary {label}: QUERY.TOTAL ({query_total}) != QUERY.TP+QUERY.FP+QUERY.UNK ({query_tp}+{query_fp}+{query_unk})")
        m = _compute_metrics(truth_tp, query_tp, query_fp, truth_fn)
        m["truth_total"] = truth_total
        m["query_total"] = query_total
        m["query_unknown"] = query_unk
        m['counts_origin']['query_unknown'] = 'QUERY.UNK' if 'QUERY.UNK' in fieldnames else 'not reported'
        # Cross-check reported metrics where present
        rep_p = _parse_metric(r.get("METRIC.Precision"), "METRIC.Precision", label)
        rep_r = _parse_metric(r.get("METRIC.Recall"), "METRIC.Recall", label)
        rep_f1 = _parse_metric(r.get("METRIC.F1_Score"), "METRIC.F1_Score", label)
        for name, reported, computed in (("Precision", rep_p, m["precision"]),
                                         ("Recall", rep_r, m["recall"]),
                                         ("F1_Score", rep_f1, m["F1"])):
            if reported is not None and computed is not None and abs(reported - computed) > 1e-3:
                raise ValueError(
                    f"hap.py summary {label}: METRIC.{name}={reported} disagrees with "
                    f"recomputed {computed} from counts (tolerance 1e-3)")
            if reported is not None and computed is None and reported != 0.0:
                raise ValueError(
                    f"hap.py summary {label}: METRIC.{name}={reported} reported but denominator is zero/undefined")
        metrics[typ] = m
    return {
        "schema_version": SCHEMA_VERSION,
        "engine": "hap.py/vcfeval",
        "benchmark_status": "completed",
        "source_summary": str(path),
        "non_evaluated_query_calls": (sum(s['query_unknown'] for s in metrics.values())
                                      if 'QUERY.UNK' in fieldnames else None),
        "metrics": metrics,
        "metric_definitions": {
            "precision": "QUERY.TP/(QUERY.TP+QUERY.FP) over evaluated calls only (query-side TP)",
            "recall": "TRUTH.TP/(TRUTH.TP+TRUTH.FN) over evaluated truth only (truth-side TP)",
            "F1": "2*P*R/(P+R); 0.0 when P=R=0 (both defined); null only when P or R undefined",
        },
    }
