import re, os
SAMPLE_RE = re.compile(r"^[A-Za-z][A-Za-z0-9._-]{0,63}$")
# Verified Clair3 model names (exact strings). Substring/prefix matches are
# NOT compatibility evidence: 'r' or 'r1041' alone must be rejected.
# Source: HKU-BAL/Clair3 model releases (r1041_e82_400bps_* for R10.4.1;
# r941_* for R9.4.1). Chemistry/basecaller must match exactly.
MODEL_COMPAT = {
    ("R10.4.1", "sup"): {"r1041_e82_400bps_sup_v500", "r1041_e82_400bps_sup_v410"},
    ("R10.4.1", "hac"): {"r1041_e82_400bps_hac_v500", "r1041_e82_400bps_hac_v410"},
    ("R9.4.1", "sup"): {"r941_prom_sup_g5014"},
    ("R9.4.1", "hac"): {"r941_prom_hac_g360+g422"},
}
KNOWN_MODELS = sorted({m for s in MODEL_COMPAT.values() for m in s})


class ValidationError(ValueError):
    pass


def validate_sample_id(sid):
    if not sid or not SAMPLE_RE.match(sid):
        raise ValidationError(f"Invalid sample ID '{sid}': must match {SAMPLE_RE.pattern}")
    if ".." in sid or "/" in sid or "\\" in sid:
        raise ValidationError(f"Unsafe sample ID '{sid}'")
    return sid


def check_readable(path, label="input"):
    if not path or not os.path.isfile(path):
        raise ValidationError(f"{label} not found: {path}")
    if not os.access(path, os.R_OK):
        raise ValidationError(f"{label} not readable: {path}")
    if os.path.getsize(path) == 0:
        raise ValidationError(f"{label} is empty: {path}")
    return path


def load_fai(path):
    fai = path if str(path).endswith(".fai") else str(path) + ".fai"
    if not os.path.isfile(fai):
        raise ValidationError(f"Reference index (.fai) not found: {fai} (run: samtools faidx <ref>)")
    d = {}
    with open(fai) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2:
                d[p[0]] = int(p[1])
    if not d:
        raise ValidationError(f"Empty .fai: {fai}")
    return d


def verify_fai_against_fasta(fasta_path):
    """Check .fai lengths/offsets describe the actual FASTA bytes."""
    from .vcf import load_reference
    fai = load_fai(fasta_path)
    seqs = load_reference(fasta_path)
    for chrom, ln in fai.items():
        if chrom not in seqs:
            raise ValidationError(f".fai contig {chrom} absent from FASTA {fasta_path}")
        if len(seqs[chrom]) != ln:
            raise ValidationError(
                f".fai length mismatch for {chrom}: .fai={ln} FASTA={len(seqs[chrom])}")
    return fai


def write_fai(fasta_path, out_path=None):
    """Write a samtools-compatible .fai from FASTA bytes (pure Python)."""
    out_path = out_path or (str(fasta_path) + ".fai")
    entries = []
    name, length, offset, linebases, linewidth = None, 0, 0, 0, 0
    with open(fasta_path, "rb") as fh:
        pos = 0
        for raw in fh:
            if raw.startswith(b">"):
                if name is not None:
                    entries.append((name, length, offset, linebases, linewidth))
                name = raw[1:].decode().split()[0]
                length, offset, linebases, linewidth = 0, pos + len(raw), 0, 0
            elif name is not None:
                stripped = len(raw.rstrip(b"\r\n"))
                if linebases == 0 and stripped:
                    linebases, linewidth = stripped, len(raw)
                length += stripped
            pos += len(raw)
    if name is not None:
        entries.append((name, length, offset, linebases, linewidth))
    with open(out_path, "w") as out:
        for e in entries:
            out.write("\t".join(str(x) for x in e) + "\n")
    return out_path


def check_contigs_in_ref(contigs, ref_dict):
    missing = [c for c in contigs if c not in ref_dict]
    if missing:
        raise ValidationError(f"Contigs not in reference: {missing}. Reference has: {sorted(ref_dict)[:10]}")
    return True


# Clair3 rerio (PyTorch) checkpoint expectations. A real model directory
# contains checkpoint weight files (pileup / full-alignment networks).
# Directory existence or a matching name alone is NOT compatibility proof.
MODEL_MIN_TOTAL_BYTES = 1_000_000  # real checkpoints are tens of MB; stubs are bytes
MODEL_CHECKPOINT_SUFFIXES = (".pt", ".pth", ".ckpt", ".onnx", ".bin", ".index")
MODEL_SIMULATED_MARKERS = ("SIMULATED", "NOT-A-MODEL", "stub", "dummy")

# Pinned, trusted model source. Checksums are NOT yet recorded (no model has
# been downloaded or observed on an authorized host), so provenance is
# UNVERIFIED until pins are added from a real download. Do not invent pins:
# a size/suffix listing, a recorded hash, and provenance verification are
# three distinct things, and none of them is a load test.
MODEL_SOURCE_URL = "https://raw.githubusercontent.com/nanoporetech/rerio/8c1cca7280e5b44de545e12e55f8a2978547f3dc/clair3_models/r1041_e82_400bps_sup_v500_model"
MODEL_CONTAINER_IMAGE = "hkubal/clair3:v1.0.10"
MODEL_NATIVE_RUNTIME = "Clair3 Bioconda 1.0.10"
MODEL_EXPECTED_FILES = {
    "r1041_e82_400bps_sup_v500": (
        'full_alignment.data-00000-of-00001', 'full_alignment.index',
        'pileup.data-00000-of-00001', 'pileup.index'),
}
# Project-observed hashes, obtained from the original ONT archive over HTTPS.
MODEL_SHA256_PINS = {'r1041_e82_400bps_sup_v500': {
    'full_alignment.data-00000-of-00001':'89261654d2c9d5abb5f15dd385012a8b2ce213e7ed15ee617f3d4297712e23f1',
    'full_alignment.index':'1e702f3605e1979efd8d22c7f43a91a66d5e28cc33c2188c921d9229e994d000',
    'pileup.data-00000-of-00001':'c1b02a6b8e0fc5ef7067f82dabecd3fbcc0422f45ee3335117093242fd498988',
    'pileup.index':'2c28334119b24395dad45d1c6f06158f1d30abfff8b1c1c5824cd1d48b3fff4b',
}}
MODEL_LOAD_EVIDENCE_FILENAME = "load_evidence.json"


def verify_model_provenance(model, files):
    """Validate every required checkpoint against observed upstream pins."""
    present = {f['name']: f for f in files}
    expected = MODEL_EXPECTED_FILES.get(model)
    pins = MODEL_SHA256_PINS.get(model)
    if not expected or not pins or set(expected) != set(pins):
        return (False, f"model '{model}': expected checkpoint set or trusted SHA-256 pins are unconfirmed ({MODEL_SOURCE_URL}).")
    for name in expected:
        if name not in present or present[name].get('sha256') != pins[name]:
            return (False, f"model '{model}': missing checkpoint or SHA-256 mismatch: {name}")
    return (True, f"model '{model}': all {len(expected)} required SHA-256 pins match")


def check_model_load_evidence(model_dir_path, model):
    """Require evidence the pinned checkpoint loads in the exact compatible backend.

    Looks for MODEL_LOAD_EVIDENCE_FILENAME recording a successful load of
    `model` in MODEL_CONTAINER_IMAGE. Returns (ok, evidence). An inventory
    listing, a hash, a plausible header, or a matching directory name is not
    load evidence. Missing evidence refuses a real-ready decision.
    """
    import os as _os, json as _json
    for cand in (model_dir_path, _os.path.join(str(model_dir_path), model)):
        ev_path = _os.path.join(cand, MODEL_LOAD_EVIDENCE_FILENAME)
        if _os.path.isfile(ev_path):
            try:
                ev = _json.load(open(ev_path))
            except (ValueError, OSError) as e:
                return (False, f"model '{model}': load evidence at {ev_path} is unreadable ({e}); refusing")
            native = (ev.get('caller') == MODEL_NATIVE_RUNTIME and ev.get('tensorflow') == '2.8.0'
                      and ev.get('files') == MODEL_SHA256_PINS.get(model)
                      and all(ev.get('results', {}).get(part, {}).get('all_model_weights_matched') is True
                              and ev.get('results', {}).get(part, {}).get('finite') is True
                              for part in ('pileup', 'full_alignment')))
            container = ev.get('image') == MODEL_CONTAINER_IMAGE and ev.get('files') == MODEL_SHA256_PINS.get(model)
            if ev.get('model') == model and ev.get('load_ok') is True and (native or container):
                return (True, f"model '{model}': load evidence OK ({ev_path}): loaded in {ev.get('caller') or ev.get('image')}")
            return (False, f"model '{model}': load evidence at {ev_path} does not record a successful "
                           f"{model} load in {MODEL_CONTAINER_IMAGE}; refusing")
    return (False, f"model '{model}': no load evidence ({MODEL_LOAD_EVIDENCE_FILENAME}) under {model_dir_path}; "
                   f"checkpoint loading in {MODEL_CONTAINER_IMAGE} is NOT RUN. "
                   "Run the pinned checkpoint smoke test in docs/HG002_NATIVE_LINUX.md and record the result.")


def verify_model_checkpoints(model_dir_path):
    """Inventory a staged Clair3 model directory (NOT provenance, NOT a load test).

    Returns (ok, evidence, details). Rejects missing/empty dirs, simulated
    marker files, absence of checkpoint-suffix files, and implausibly small
    total size. A passing inventory only means the directory is not an
    obvious fake: it says nothing about upstream provenance (see
    verify_model_provenance) or whether the checkpoint loads in the
    compatible backend (see check_model_load_evidence). Do not treat this
    as compatibility proof.
    """
    import os as _os
    if not _os.path.isdir(model_dir_path):
        return (False, f"Model directory not found: {model_dir_path}", {})
    entries = sorted(_os.listdir(model_dir_path))
    if not entries:
        return (False, f"Model directory '{model_dir_path}' is empty; model files missing.", {})
    files, total_bytes = [], 0
    from .manifest import sha256_file
    pinned_files = {name for model_files in MODEL_EXPECTED_FILES.values() for name in model_files}
    for name in entries:
        full = _os.path.join(model_dir_path, name)
        if _os.path.isfile(full):
            size = _os.path.getsize(full)
            entry = {"name": name, "bytes": size}
            if name in pinned_files and not _os.path.islink(full):
                entry['sha256'] = sha256_file(full)
            files.append(entry)
            total_bytes += size
            if any(m in name for m in MODEL_SIMULATED_MARKERS):
                return (False, f"Model directory '{model_dir_path}' contains simulated marker file '{name}'; "
                               "refusing simulated model for a real run.", {"files": files})
            try:
                with open(full, "rb") as fh:
                    head = fh.read(256)
                if b"SIMULATED" in head or b"NOT-A-MODEL" in head or b"NOT SCIENTIFIC" in head:
                    return (False, f"Model file '{name}' is a simulated stub; refusing for a real run.", {"files": files})
            except OSError:
                pass
    checkpoint_files = [f for f in files if f["name"].lower().endswith(MODEL_CHECKPOINT_SUFFIXES)]
    details = {"files": files, "total_bytes": total_bytes, "checkpoint_files": checkpoint_files}
    if not checkpoint_files:
        return (False, f"Model directory '{model_dir_path}' has no checkpoint files "
                       f"({', '.join(MODEL_CHECKPOINT_SUFFIXES)}); found {[f['name'] for f in files]}. "
                       "A directory name match is not a verified checkpoint.", details)
    if total_bytes < MODEL_MIN_TOTAL_BYTES:
        return (False, f"Model directory '{model_dir_path}' total size {total_bytes} bytes is implausibly small "
                       f"for a Clair3 checkpoint (minimum {MODEL_MIN_TOTAL_BYTES}); refusing fake/empty checkpoint.", details)
    return (True, f"Model directory '{model_dir_path}': {len(checkpoint_files)} checkpoint file(s), {total_bytes} bytes total.", details)


def check_model_compat(chemistry, basecaller, model, model_dir=None):
    """Exact-match model validation. Returns (ok, evidence)."""
    if not model:
        raise ValidationError("No Clair3 model specified; refusing to silently select one. Pass --clair3_model explicitly.")
    if model not in KNOWN_MODELS:
        return (False, f"Model '{model}' is not a verified Clair3 model name. Known: {KNOWN_MODELS}. "
                       "A matching substring/prefix is not compatibility evidence.")
    key = (chemistry, (basecaller or "").lower())
    allowed = MODEL_COMPAT.get(key)
    if allowed is None:
        return (False, f"Unknown chemistry/basecaller {key}; compatibility unverified for model '{model}'.")
    if model not in allowed:
        return (False, f"Model '{model}' does NOT match chemistry={chemistry} basecaller={basecaller} "
                       f"(expected one of {sorted(allowed)}). Refusing mismatched model.")
    if model_dir is not None:
        cand = os.path.join(model_dir, model) if os.path.isdir(model_dir) else model_dir
        ok_inv, ev_inv, details = verify_model_checkpoints(cand)
        if not ok_inv:
            return (False, ev_inv)
        # Inventory passed: it is still not provenance and not a load test.
        files = details.get("files", [])
        ok_prov, ev_prov = verify_model_provenance(model, files)
        if not ok_prov:
            return (False, f"inventory passed ({ev_inv}) but {ev_prov}")
        ok_load, ev_load = check_model_load_evidence(model_dir, model)
        if not ok_load:
            return (False, f"inventory passed ({ev_inv}); provenance: {ev_prov}; but {ev_load}")
        return (True, f"Model '{model}' exactly matches {key} allowed {sorted(allowed)}; {ev_inv}; {ev_prov}; {ev_load}")
    return (True, f"Model '{model}' exactly matches {key} allowed {sorted(allowed)} (name match only; "
                  "no staged files checked, no provenance, no load test)")
