"""Coordinate conversions. BED is 0-based half-open [start,end); VCF/ref are 1-based."""
from dataclasses import dataclass

@dataclass(frozen=True)
class Interval:
    chrom: str
    start: int  # 0-based inclusive
    end: int    # 0-based exclusive
    def length(self): return max(0, self.end - self.start)

def bed_to_interval(chrom, start, end):
    if start < 0 or end < start: raise ValueError(f"Invalid BED interval {chrom}:{start}-{end}")
    return Interval(chrom, int(start), int(end))

def one_based_to_bed(chrom, start1, end1):
    """1-based inclusive [start1,end1] -> BED 0-based half-open."""
    if start1 < 1 or end1 < start1: raise ValueError(f"Invalid 1-based interval {chrom}:{start1}-{end1}")
    return Interval(chrom, start1 - 1, end1)

def bed_to_one_based(iv):
    return (iv.start + 1, iv.end)  # end is exclusive 0-based == inclusive 1-based end

def parse_region(region):
    """Parse 'chr20:10000000-12000000' (1-based inclusive, VCF style) -> Interval BED."""
    if ":" not in region: return Interval(region, 0, 2**31)
    chrom, rest = region.rsplit(":", 1)
    rest = rest.replace(",", "")
    if "-" in rest:
        a, b = rest.split("-", 1); return one_based_to_bed(chrom, int(a), int(b))
    p = int(rest); return Interval(chrom, p-1, p)

def intersect(a, b):
    if a.chrom != b.chrom: return None
    s, e = max(a.start, b.start), min(a.end, b.end)
    return Interval(a.chrom, s, e) if e > s else None

def intersect_many(a_list, b_list):
    out=[]
    for a in a_list:
        for b in b_list:
            iv = intersect(a,b)
            if iv: out.append(iv)
    return out

def total_bases(intervals):
    return sum(iv.length() for iv in intervals)

def merge_intervals(intervals):
    """Merge overlapping/adjacent intervals into a sorted union."""
    if not intervals:
        return []
    ordered = sorted(intervals, key=lambda i: (i.chrom, i.start, i.end))
    merged = [ordered[0]]
    for iv in ordered[1:]:
        last = merged[-1]
        if iv.chrom == last.chrom and iv.start <= last.end:
            if iv.end > last.end:
                merged[-1] = Interval(last.chrom, last.start, iv.end)
        else:
            merged.append(iv)
    return merged

def clip_interval(iv, lo, hi):
    """Clip interval to [lo, hi) in BED coordinates; None if empty."""
    s, e = max(iv.start, lo), min(iv.end, hi)
    return Interval(iv.chrom, s, e) if e > s else None

def load_bed(path, ref_dict=None):
    """Load a BED file (0-based half-open). Validates coordinates.

    Raises ValueError on malformed lines, negative starts, end<start,
    end==start (empty), non-integer coords, or contigs absent from
    ref_dict when supplied. Skips blank/comment/track/browser lines.
    """
    ivs = []
    with open(path) as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line or line.startswith(("#", "track", "browser")):
                continue
            p = line.split()
            if len(p) < 3:
                raise ValueError(f"{path}:{lineno}: BED line has {len(p)} columns (<3): {raw.rstrip()!r}")
            try:
                start, end = int(p[1]), int(p[2])
            except ValueError:
                raise ValueError(f"{path}:{lineno}: non-integer BED coordinates: {p[1]!r} {p[2]!r}") from None
            if start < 0:
                raise ValueError(f"{path}:{lineno}: negative BED start {start}")
            if end <= start:
                raise ValueError(f"{path}:{lineno}: empty/invalid BED interval {p[0]}:{start}-{end} (end must be > start)")
            chrom = p[0]
            if ref_dict is not None and chrom not in ref_dict:
                raise ValueError(f"{path}:{lineno}: BED contig {chrom} absent from reference (.fai has {sorted(ref_dict)[:10]})")
            if ref_dict is not None and end > ref_dict[chrom]:
                raise ValueError(
                    f"{path}:{lineno}: BED interval {chrom}:{start}-{end} exceeds reference contig length {ref_dict[chrom]}")
            ivs.append(bed_to_interval(chrom, start, end))
    if not ivs:
        raise ValueError(f"{path}: BED file contains no intervals")
    return ivs


def write_bed(intervals, path):
    with open(path, "w") as fh:
        for iv in intervals:
            fh.write(f"{iv.chrom}\t{iv.start}\t{iv.end}\n")


def build_effective_intervals(region, confident_bed_path, ref_dict=None):
    """Requested region (1-based) intersected with confident BED, merged.

    Returns (merged_intervals, evaluable_bases). When region is None the
    effective set is the merged confident BED itself. Raises ValueError on
    empty intersection, unknown contigs, or invalid coordinates. Retrieval
    flanks are NOT scoring intervals; callers must pass the scoring region
    here, not a flank-expanded retrieval interval.
    """
    confident = load_bed(confident_bed_path, ref_dict=ref_dict)
    if region:
        req = parse_region(region)
        if ref_dict is not None and req.chrom not in ref_dict:
            raise ValueError(f"Requested region contig {req.chrom} absent from reference (.fai has {sorted(ref_dict)[:10]})")
        if ref_dict is not None and req.end > ref_dict[req.chrom]:
            raise ValueError(f"Requested region {region} end {req.end} exceeds reference contig {req.chrom} length {ref_dict[req.chrom]}")
        raw = [iv for iv in (intersect(c, req) for c in confident) if iv is not None]
        if not raw:
            raise ValueError(
                f"Empty effective evaluation region: requested {region} (BED {req.chrom}:{req.start}-{req.end}) "
                f"does not overlap the confident BED ({len(confident)} intervals). No bases are evaluable; refusing to score.")
    else:
        raw = confident
    merged = merge_intervals(raw)
    bases = total_bases(merged)
    if bases <= 0:
        raise ValueError("Empty effective evaluation region: merged interval union has zero bases")
    return merged, bases


def intervals_to_dicts(intervals):
    return [{"chrom": iv.chrom, "start": iv.start, "end": iv.end, "length": iv.length()} for iv in intervals]
