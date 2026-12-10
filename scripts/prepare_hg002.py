#!/usr/bin/env python3
"""Prepare the exact, bounded public HG002 chr20 input used in the Linux pilot.

This is intentionally specific to one source object and CRAI, not a general
remote CRAM reader. Once inputs are local, samtools does not fetch data by URL.
"""
import gzip
import hashlib
import json
import os
import re
import shutil
import struct
import subprocess
import sys
import tarfile
import urllib.request
import zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from nanopipe.fastq_qc import iter_fastq
from nanopipe.validate import MODEL_SHA256_PINS

MODEL = 'r1041_e82_400bps_sup_v500'
RETRIEVAL = 'chr20:9900000-12100000'
LO, HI = 9_900_000, 12_100_000  # 1-based inclusive
CRAM = 'https://ont-open-data.s3.amazonaws.com/giab_2025.01/analysis/wf-human-variation/sup/HG002/PAW70337/output/SAMPLE.haplotagged.cram'
CRAM_SIZE = 98_734_033_761
CRAM_ETAG = '"063385a1990ece77949ed7ade65655b3-5886"'
OFFSET_BIAS = 63
EOF_V3 = bytes.fromhex('0f000000ffffffff0fe0454f4600000000010005bdd94f0001000606010001000100ee63014b')
REF = 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz'
TRUTH_BASE = 'https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/'
TRUTH = 'HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz'
BED = 'HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed'
MODEL_SOURCE = f'https://cdn.oxfordnanoportal.com/software/analysis/models/clair3/{MODEL}.tar.gz'
PINS = {
    'source.crai': (CRAM + '.crai', 585_287, 'a1cf6da4f14a5760ebe66e537bb19983772585fbdb7d9d7d55189a8542993c90'),
    'reference.fa.gz': (REF, 872_949_833, 'fb4243ebb014caf27111f24dd62b7ce42160f28581da6f8fcd6cba5977778d02'),
    TRUTH: (TRUTH_BASE + TRUTH, 156_252_944, 'adb4d4a50048aa13353a06b84fcfcbca09a5d17525efaa4cea44f8822e81175c'),
    TRUTH + '.tbi': (TRUTH_BASE + TRUTH + '.tbi', 1_657_747, '23162712553413b10f88916c28bd1238deb703a7237be2910440773beea71894'),
    BED: (TRUTH_BASE + BED, 11_494_021, 'fba9a57c36ec88e5d14ea3e259c8866c7935f4998d3ec0fa2d6c3962da5b5575'),
    'model.tar.gz': (MODEL_SOURCE, 74_586_126, '01c05768661bdd7de611e6bae1043c43b7523a54b223e029c683bfac0db7a678'),
}
CAP = 10 * 1024**3  # response payload bytes, not HTTP/TLS overhead
BLOCK = 1 << 20


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


class Transfers:
    def __init__(self, cap=CAP, opener=urllib.request.urlopen):
        self.cap, self.spent, self.open = cap, 0, opener
        self.items = []

    def fetch(self, url, out, size, *, expected_sha=None, region=None):
        if size <= 0 or size > self.cap - self.spent:
            raise ValueError('Cumulative payload budget exceeded before opening a response')
        headers = {'Accept-Encoding': 'identity'}
        if region is not None:
            a, b = region
            if b-a+1 != size:
                raise ValueError('Range length mismatch')
            headers.update({'Range': f'bytes={a}-{b}', 'If-Match': CRAM_ETAG})
        request = urllib.request.Request(url, headers=headers)
        checksum = hashlib.sha256()
        with self.open(request, timeout=90) as response:
            if (response.status != (206 if region else 200)
                    or response.headers.get('Content-Length') != str(size)
                    or response.headers.get('Content-Encoding', 'identity') != 'identity'):
                raise ValueError('Unexpected HTTP status, size, or encoding; no body consumed')
            if region and (response.headers.get('ETag') != CRAM_ETAG or
                           response.headers.get('Content-Range') != f'bytes {a}-{b}/{CRAM_SIZE}'):
                raise ValueError('CRAM object or returned range does not match the pin; no body consumed')
            left = size
            while left:
                buf = response.read(min(left, BLOCK))
                if not buf or len(buf) > left:
                    raise ValueError('Truncated or oversized download response')
                self.spent += len(buf)
                left -= len(buf)
                checksum.update(buf)
                out.write(buf)
        sha256 = checksum.hexdigest()
        if expected_sha is not None and sha256 != expected_sha:
            raise ValueError(f'SHA-256 mismatch: {url}')
        self.items.append({'url': url, 'range_inclusive': region, 'bytes': size, 'sha256': sha256})


def container_header(data, start=0):
    """Return the end offset and fields of a CRC-checked CRAM 3 container."""
    length = struct.unpack_from('<i', data, start)[0]
    pos = start + 4

    def integer(limit):
        nonlocal pos
        first = data[pos]
        extra = next((n for n in range(limit) if not first & (128 >> n)), limit)
        if pos + extra >= len(data):
            raise ValueError('Truncated CRAM header integer')
        if limit == 4 and extra == 4:
            value = ((first & 15)<<28) | (data[pos+1]<<20) | (data[pos+2]<<12) | (data[pos+3]<<4) | (data[pos+4]&15)
        elif extra == 8:
            value = int.from_bytes(data[pos+1:pos+9], 'big')
        else:
            value = int.from_bytes(data[pos:pos+extra+1], 'big') & ((1<<(7*(extra+1)))-1)
        pos += extra+1
        return value-2**32 if limit == 4 and value >= 2**31 else value

    fields = [integer(n) for n in (4,4,4,4,8,8,4,4)]
    if length < 0 or not 0 <= fields[-1] <= 1000:
        raise ValueError('Invalid CRAM container dimensions')
    for _ in range(fields[-1]):
        integer(4)
    if struct.unpack_from('<I', data, pos)[0] != zlib.crc32(data[start:pos]):
        raise ValueError('CRAM container header CRC mismatch')
    return pos+4+length, fields


def dictionary(text):
    result = []
    for line in text.splitlines():
        if line.startswith('@SQ\t'):
            fields = dict(item.split(':', 1) for item in line.split('\t')[1:])
            if int(fields['LN']) <= 0 or not re.fullmatch('[0-9a-f]{32}', fields['M5'].lower()):
                raise ValueError('Missing or invalid reference contig length/checksum')
            result.append((fields['SN'], int(fields['LN']), fields['M5'].lower()))
    if len(result) != 195 or len({row[0] for row in result}) != 195:
        raise ValueError('Unexpected reference contig dictionary')
    return result


def selected_containers(crai, rid, prefix, header_end):
    with gzip.open(crai, 'rt') as f:
        rows = [tuple(map(int, line.split())) for line in f if line.strip()]
    if not rows or any(len(row) != 6 or min(row[3:]) < 0 for row in rows):
        raise ValueError('Invalid CRAI records')
    offsets = sorted({row[3] for row in rows})
    first_end, _ = container_header(prefix, header_end)
    if (offsets[0] - header_end != OFFSET_BIAS or offsets[1] - first_end != OFFSET_BIAS):
        raise ValueError('The pinned CRAI/CRAM byte-offset relationship does not match')
    selected = {ofs for ref, start, span, ofs, _, _ in rows if ref==rid and start<=HI and start+span-1>=LO}
    physical = [(a-OFFSET_BIAS, b-OFFSET_BIAS) for a,b in zip(offsets,offsets[1:]) if a in selected]
    if (len(physical) != 24 or len(physical) != len(selected)
            or any(a < header_end or b <= a or b >= CRAM_SIZE for a,b in physical)
            or any(b!=c for (_,b),(c,_) in zip(physical,physical[1:]))
            or (physical[0][0],physical[-1][1]-1)!=(87_951_522_473, 88_025_677_025)):
        raise ValueError('The selected containers do not match the recorded pilot range')
    return physical


def stage(out):
    sam = ROOT/'.tools/tools/bin/samtools'
    bcf = ROOT/'.tools/tools/bin/bcftools'
    for binary in (sam,bcf):
        if not binary.is_file() or not os.access(binary, os.X_OK):
            raise RuntimeError(f'Install the locked tools environment first: {binary}')
    transfers = Transfers()
    for filename,(url,size,hash_) in PINS.items():
        print(f'Checking and downloading {filename} ({size:,} bytes)', flush=True)
        with (out/filename).open('xb') as dest:
            transfers.fetch(url,dest,size,expected_sha=hash_)
    prefix_path = out/'source-prefix.bin'
    with prefix_path.open('xb') as dest:
        transfers.fetch(CRAM,dest,65_536,region=(0,65_535))
    prefix = prefix_path.read_bytes()
    if prefix[:6] != b'CRAM\x03\x00':
        raise ValueError('Unexpected CRAM signature or version')
    header_end, _ = container_header(prefix,26)
    if not 26 < header_end < len(prefix):
        raise ValueError('Invalid CRAM header extent')
    header = out/'header-only.cram'
    header.write_bytes(prefix[:header_end] + EOF_V3)
    env = dict(os.environ, REF_PATH=str(out/'local-ref-only/%s'), REF_CACHE=str(out/'local-ref-only/%s'))

    def run(tool, *args, **kwargs):
        return subprocess.run([str(tool), *map(str,args)], check=True, env=env, **kwargs)

    ref = out/'reference.fa'
    # Bound decompression to the exact uncompressed reference size observed in the pilot.
    remaining = 3_144_230_986
    with gzip.open(out/'reference.fa.gz','rb') as inp, ref.open('xb') as dest:
        while remaining:
            block=inp.read(min(BLOCK,remaining))
            if not block:
                raise ValueError('Unexpected decompressed reference length')
            dest.write(block)
            remaining-=len(block)
        if inp.read(1):
            raise ValueError('Decompressed reference exceeds the pinned size')
    run(sam,'faidx',ref)
    source = dictionary(run(sam,'view','-H',header,capture_output=True,text=True).stdout)
    ref_dict = dictionary(run(sam,'dict',ref,capture_output=True,text=True).stdout)
    if set(source)!=set(ref_dict):
        raise ValueError('Reference does not match CRAM SN/LN/M5')
    rid = next(i for i,row in enumerate(source) if row[0]=='chr20')
    physical = selected_containers(out/'source.crai',rid,prefix,header_end)
    a,b = physical[0][0],physical[-1][1]
    cram = out/'regional.cram'
    print(f'Reference matches all {len(source)} contigs; downloading {b-a:,} CRAM bytes only', flush=True)
    with cram.open('xb') as dest:
        dest.write(prefix[:header_end]); transfers.fetch(CRAM,dest,b-a,region=(a,b-1)); dest.write(EOF_V3)
    with cram.open('rb') as data:
        for start,stop in physical:
            data.seek(header_end + start-a)
            length, fields = container_header(data.read(65_536))
            if length!=stop-start or fields[0] not in (rid,-2):
                raise ValueError('Physical container boundaries or references do not match the CRAI')
    run(sam,'quickcheck',cram)
    run(sam,'index',cram)
    bam = out/'regional.primary.bam'
    run(sam,'view','-F','0xF04','-T',ref,'-b','-o',bam,cram,RETRIEVAL)
    run(sam,'quickcheck',bam)
    fq = out/'regional.fq'
    with fq.open('xb') as dest:
        run(sam,'fastq','-n',bam,stdout=dest)
    target = out/'reads.dedup.fq'
    seen = set()
    with target.open('x',encoding='ascii') as dest:
        for name,seq,qual in iter_fastq(str(fq)):
            if name not in seen:
                dest.write(f'@{name}\n{seq}\n+\n{qual}\n'); seen.add(name)
    if len(seen)!=6274 or sha(target)!='083038a50a176cddb1600f1f35c27d352fe6cdfd63f82762be9f176827561a35':
        raise ValueError('Recovered FASTQ differs from recorded input; no ready dataset claimed')
    model_dir = out/'models'/MODEL; model_dir.mkdir(parents=True)
    with tarfile.open(out/'model.tar.gz','r:gz') as archive:
        pins = MODEL_SHA256_PINS[MODEL]
        expected = {f'{MODEL}/{name}':name for name in pins}
        members = [m for m in archive.getmembers() if m.isfile()]
        if len(members)!=len(expected) or set(m.name for m in members)!=set(expected):
            raise ValueError('Unexpected model archive layout')
        for member in members:
            dest=model_dir/expected[member.name]
            with archive.extractfile(member) as inp, dest.open('xb') as writer:
                shutil.copyfileobj(inp,writer,BLOCK)
            if sha(dest)!=pins[dest.name]:
                raise ValueError('Extracted model checkpoint hash differs from pin')
    truth = out/'truth.chr20.vcf.gz'
    run(bcf,'view','-r','chr20','-Oz','-o',truth,out/TRUTH)
    run(bcf,'index','-t',truth)
    (out/'calling.bed').write_text(f'chr20\t{LO-1}\t{HI}\n')
    expected_inputs=[target,ref,ref.with_suffix('.fa.fai'),truth,Path(f'{truth}.tbi'),out/BED,out/'calling.bed']
    receipt={'reference_contigs_SN_LN_M5_match':len(source),'range_containers_crc_checked':len(physical),
             'crai_offset_bias_bytes':OFFSET_BIAS,'retrieval_region':RETRIEVAL,'distinct_reads':len(seen),
             'download_payload_bytes':transfers.spent,'download_cap':transfers.cap,'downloads':transfers.items,
             'inputs':{p.name:sha(p) for p in expected_inputs}}
    (out/'prepared.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(f'Prepared {len(seen):,} reads; verified input hashes; {transfers.spent:,} HTTP payload bytes', flush=True)


def main():
    if sys.platform!='linux' or os.uname().machine!='x86_64' or sys.version_info < (3,11):
        raise SystemExit('Use Linux x86_64 and Python 3.11+ for the native pilot')
    final=ROOT/'data/hg002'; part=ROOT/'data/hg002.incomplete'
    if final.exists() or part.exists() or final.is_symlink() or part.is_symlink():
        raise SystemExit('A prepared or partial HG002 directory exists; inspect it before starting over')
    final.parent.mkdir(parents=True,exist_ok=True)
    if shutil.disk_usage(final.parent).free < 10*1024**3:
        raise SystemExit('Allow at least 10 GiB of free data/work space after installing the environments')
    part.mkdir(mode=0o700)
    stage(part)
    part.rename(final)
    print(f'Inputs ready at {final}; run the native checkpoint test before calling')


if __name__=='__main__':
    main()
