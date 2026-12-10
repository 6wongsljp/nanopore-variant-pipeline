from pathlib import Path
from io import BytesIO
import csv
import hashlib
import importlib.util
import json
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from nanopipe.benchmark import parse_happy_summary

spec = importlib.util.spec_from_file_location('regional_prep', ROOT / 'scripts/prepare_hg002.py')
prep = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prep)


class Response:
    def __init__(self, status, headers, payload):
        self.status, self.headers = status, headers
        self._data, self.read_calls = BytesIO(payload), 0

    def read(self, size):
        self.read_calls += 1
        return self._data.read(size)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def test_ignores_unbounded_http_response_before_reading():
    response = Response(200, {'Content-Length': '3'}, b'abc')
    transfer = prep.Transfers(cap=5, opener=lambda *_a, **_k: response)
    with pytest.raises(ValueError, match='no body consumed'):
        transfer.fetch(prep.CRAM, BytesIO(), 3, region=(0, 2))
    assert response.read_calls == transfer.spent == 0


def test_metered_range_and_cumulative_cap():
    response = Response(206, {'Content-Length': '3', 'ETag': prep.CRAM_ETAG,
                              'Content-Range': f'bytes 10-12/{prep.CRAM_SIZE}'}, b'xyz')
    opened = []

    def opener(request, timeout=None):
        opened.append(request.get_header('Range'))
        return response

    transfer = prep.Transfers(cap=4, opener=opener)
    out = BytesIO()
    transfer.fetch(prep.CRAM, out, 3, region=(10, 12))
    assert transfer.spent == 3 and out.getvalue() == b'xyz'
    assert transfer.items[0]['sha256'] == hashlib.sha256(b'xyz').hexdigest()
    with pytest.raises(ValueError, match='budget exceeded'):
        transfer.fetch(prep.CRAM, out, 2, region=(0, 1))
    assert opened == ['bytes=10-12']


def test_wrong_etag_refuses_before_body():
    response = Response(206, {'Content-Length': '3', 'ETag': 'wrong',
                              'Content-Range': f'bytes 10-12/{prep.CRAM_SIZE}'}, b'xyz')
    transfer = prep.Transfers(cap=4, opener=lambda *_a, **_k: response)
    with pytest.raises(ValueError, match='object or returned range'):
        transfer.fetch(prep.CRAM, BytesIO(), 3, region=(10, 12))
    assert response.read_calls == 0


def test_cram_container_header_refuses_corrupt_crc():
    import struct
    import zlib
    # Container header with eight zero-valued fields, no landmarks and a
    # declared three-byte payload. This tests header parsing, not CRAM decoding.
    fields = struct.pack('<i', 3) + bytes(8)
    data = fields + struct.pack('<I', zlib.crc32(fields)) + b'abc'
    assert prep.container_header(data)[0] == len(data)
    damaged = bytearray(data)
    damaged[12] ^= 1
    with pytest.raises(ValueError, match='CRC mismatch'):
        prep.container_header(damaged)


def test_real_comparator_fixture_uses_extended_aggregate_and_excludes_unknown():
    fixtures = ROOT / 'tests/fixtures'
    data = parse_happy_summary(fixtures / 'hap-py-0.3.15.extended.csv')['metrics']
    assert data['SNP']['query_unknown'] == 1 and data['SNP']['F1'] == 0.5
    assert data['INDEL']['query_unknown'] == 0 and data['INDEL']['F1'] == 1.0
    with pytest.raises(ValueError, match='QUERY.TP'):
        parse_happy_summary(fixtures / 'hap-py-0.3.15.summary.csv')


def test_only_running_comparator_cannot_finalize_benchmark(tmp_path):
    from nanopipe.manifest import build_manifest_from_trace

    trace = tmp_path / 'trace.tsv'
    trace.write_text('name\tstatus\texit\nBENCHMARK\tCOMPLETED\t0\n')
    receipt = build_manifest_from_trace(str(trace), benchmark_requested=True, workflow_exit_code=1)
    assert receipt['benchmark_status'] == 'failed'
    assert not receipt['workflow_success']
    parser = next(stage for stage in receipt['stages'] if stage['name'] == 'PARSE_BENCHMARK')
    assert parser['status'] == 'NOT_RUN' and parser['exit'] is None


def test_published_pilot_receipt_matches_benchmark_and_bed_bytes():
    root = ROOT / 'benchmarks/hg002-chr20'
    receipt = json.loads((root / 'verified-result.json').read_text())
    observed = parse_happy_summary(root / 'hap-py-extended.csv')['metrics']
    assert receipt['metrics'] == observed
    bed = root / 'effective-eval.bed'
    assert hashlib.sha256(bed.read_bytes()).hexdigest() == receipt['effective_bed_sha256']
    with bed.open() as f:
        count = sum(int(b) - int(a) for _, a, b in csv.reader(f, delimiter='\t'))
    assert receipt['depth']['evaluable_bases'] == count == 1_966_225
