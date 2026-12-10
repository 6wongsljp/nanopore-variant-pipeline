import gzip, random
from .fastq_qc import iter_fastq


def _open_w(p):
    return gzip.open(p, "wt") if str(p).endswith(".gz") else open(p, "w")


def downsample_fastq(inp, out, fraction, seed=42):
    """Deterministic Bernoulli downsampling. Never duplicates reads.

    fraction must be in (0,1]. Output preserves original seq/qual bytes.
    Achieved depth must be measured downstream from the alignment; this
    records selected-read counts and the seed.
    """
    if not (0 < fraction <= 1):
        raise ValueError("fraction must be in (0,1]; downsampling never duplicates reads")
    rng = random.Random(seed)
    kept = total = 0
    with _open_w(out) as oh:
        for name, seq, qual in iter_fastq(inp):
            total += 1
            if fraction >= 1.0 or rng.random() < fraction:
                oh.write(f"@{name}\n{seq}\n+\n{qual}\n")
                kept += 1
    return {"total": total, "kept": kept, "fraction": fraction, "seed": seed,
            "achieved_fraction": (kept / total if total else None),
            "selected_reads": kept, "duplicated_reads": 0}
