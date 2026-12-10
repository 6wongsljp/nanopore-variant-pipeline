"""VCF parsing + normalization.

Repairs:
- GT is extracted by FORMAT key, not assumed to be the first SAMPLE subfield.
- Multiallelic (ALT containing ',') and multisample records are rejected
  explicitly; the smoke comparator supports biallelic single-sample VCF only.
- Genotypes are canonicalized: unphased genotypes (separator '/') are
  order-insensitive (0/1 == 1/0); phased genotypes ('|') keep order.
"""
import gzip


class VcfError(ValueError):
    pass


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def canonical_gt(gt):
    """Canonical genotype string.

    Unphased: alleles sorted so 0/1 and 1/0 map to the same key.
    Phased: order preserved (0|1 != 1|0).
    Missing ('.') components are preserved.
    """
    if gt is None or gt == "":
        return "./."
    if "|" in gt:
        return gt  # phased: order matters
    parts = gt.split("/")
    def _key(a):
        return (1, 0) if a == "." else (0, int(a)) if a.lstrip("-").isdigit() else (2, a)
    try:
        return "/".join(sorted(parts, key=_key))
    except Exception:
        return gt


def extract_gt(format_field, sample_field):
    """Extract GT from a sample column using the FORMAT column."""
    if format_field is None or sample_field is None:
        return "./."
    keys = format_field.split(":")
    vals = sample_field.split(":")
    if "GT" not in keys:
        return "./."
    i = keys.index("GT")
    return vals[i] if i < len(vals) else "./."


def parse_vcf(path, require_single_sample=True):
    recs = []
    nsamples = None
    with _open(path) as fh:
        for lineno, line in enumerate(fh, 1):
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                cols = line.rstrip("\n").split("\t")
                if len(cols) > 9:
                    nsamples = len(cols) - 9
                continue
            line = line.rstrip("\n")
            if not line:
                continue
            p = line.split("\t")
            if len(p) < 8:
                raise VcfError(f"{path}:{lineno}: VCF record has {len(p)} columns (<8)")
            chrom, pos_s, _id, ref, alt = p[0], p[1], p[2], p[3], p[4]
            if "," in alt:
                raise VcfError(
                    f"{path}:{lineno}: multiallelic ALT '{alt}' unsupported by smoke comparator; "
                    "split with bcftools norm -m -both and use hap.py/vcfeval for real benchmarking")
            try:
                pos = int(pos_s)
            except ValueError:
                raise VcfError(f"{path}:{lineno}: non-integer POS '{pos_s}'")
            fmt = p[8] if len(p) > 8 else None
            samples = p[9:] if len(p) > 9 else []
            if require_single_sample and len(samples) > 1:
                raise VcfError(
                    f"{path}:{lineno}: multisample VCF ({len(samples)} samples) unsupported; "
                    "extract one sample (bcftools view -s) before comparison")
            gt = extract_gt(fmt, samples[0]) if samples else "./."
            recs.append({"chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
                         "qual": p[5], "filter": p[6], "gt": gt, "format": fmt})
    return recs


def classify(ref, alt):
    if "," in alt:
        raise VcfError(f"multiallelic ALT '{alt}' cannot be classified")
    if len(ref) == 1 and len(alt) == 1:
        return "SNP"
    return "INDEL"


def trim(ref, alt, pos):
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def load_reference(path):
    """Load a (small) FASTA into {chrom: sequence}. For normalization checks."""
    seqs, name, buf = {}, None, []
    op = gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)
    with op as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf).upper()
    return seqs


def check_ref_allele(rec, refseqs):
    """Verify REF allele matches the reference sequence. Returns error or None."""
    seq = refseqs.get(rec["chrom"])
    if seq is None:
        return f"contig {rec['chrom']} absent from reference"
    start = rec["pos"] - 1
    observed = seq[start:start + len(rec["ref"])]
    if observed != rec["ref"].upper():
        return (f"REF mismatch at {rec['chrom']}:{rec['pos']}: VCF REF={rec['ref']} "
                f"reference={observed or '<out of range>'}")
    return None


def left_align(pos, ref, alt, chrom_seq):
    """Left-align an indel against the reference sequence (1-based pos)."""
    if chrom_seq is None or len(ref) == len(alt):
        return pos, ref, alt
    while pos > 1 and ref[-1] == alt[-1]:
        prev_base = chrom_seq[pos - 2]  # base immediately before variant
        ref = prev_base + ref[:-1]
        alt = prev_base + alt[:-1]
        pos -= 1
        while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
            ref, alt = ref[:-1], alt[:-1]
        while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
            ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def normalize(rec, refseqs=None):
    pos, ref, alt = trim(rec["ref"], rec["alt"], rec["pos"])
    if refseqs is not None and len(ref) != len(alt):
        seq = refseqs.get(rec["chrom"])
        if seq is not None:
            pos, ref, alt = left_align(pos, ref, alt, seq)
            pos, ref, alt = trim(ref, alt, pos)
    return (rec["chrom"], pos, ref, alt, canonical_gt(rec.get("gt", "./.")))


def is_pass(rec):
    return rec.get("filter") in ("PASS", ".", "")
