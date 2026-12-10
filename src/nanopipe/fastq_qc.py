"""Strict FASTQ parsing + QC.

FASTQ record = 4 lines: '@' header, sequence, '+' separator, quality with
len(quality) == len(sequence). Truncated records, bad headers/separators,
length mismatches, empty files, and out-of-range quality chars are rejected.
"""
import gzip


class FastqError(ValueError):
    pass


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def iter_fastq(path):
    """Yield (name, seq, qual) with strict validation."""
    nrec = 0
    with _open(path) as fh:
        while True:
            h = fh.readline()
            if h == "":
                break
            h = h.rstrip("\n")
            if h == "":
                continue
            nrec += 1
            seq = fh.readline()
            plus = fh.readline()
            qual = fh.readline()
            if seq == "" or plus == "" or qual == "":
                raise FastqError(f"{path} record {nrec}: truncated FASTQ record (EOF mid-record)")
            seq, plus, qual = seq.rstrip("\n"), plus.rstrip("\n"), qual.rstrip("\n")
            if not h.startswith("@"):
                raise FastqError(f"{path} record {nrec}: header must start with '@', got '{h[:20]}'")
            if not plus.startswith("+"):
                raise FastqError(f"{path} record {nrec}: separator must start with '+', got '{plus[:20]}'")
            if len(seq) == 0:
                raise FastqError(f"{path} record {nrec}: empty sequence")
            if len(qual) != len(seq):
                raise FastqError(
                    f"{path} record {nrec}: sequence/quality length mismatch ({len(seq)} != {len(qual)})")
            for ch in qual:
                o = ord(ch)
                if o < 33 or o > 126:
                    raise FastqError(f"{path} record {nrec}: invalid quality char ordinal {o}")
            yield h[1:].split()[0] if h[1:] else "", seq, qual
    if nrec == 0:
        raise FastqError(f"{path}: empty FASTQ (no records)")


def fastq_qc(path):
    n = 0
    bases = 0
    lengths = []
    qsum = 0
    qn = 0
    for _name, seq, qual in iter_fastq(path):
        n += 1
        bases += len(seq)
        lengths.append(len(seq))
        for ch in qual:
            qsum += ord(ch) - 33
            qn += 1
    lengths.sort(reverse=True)
    half = bases / 2
    cum = 0
    n50 = 0
    for L in lengths:
        cum += L
        if cum >= half:
            n50 = L
            break
    return {"reads": n, "bases": bases, "mean_length": (bases / n if n else None),
            "n50": n50, "mean_q": (qsum / qn if qn else None),
            "max_length": (lengths[0] if lengths else 0)}
