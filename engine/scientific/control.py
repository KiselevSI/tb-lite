"""Small standard-library tasks: FASTQ validation, coverage gate and diagnostics."""
import gzip
import json
import re
import struct
import sys
from pathlib import Path


def write_json(path, value):
    Path(path).write_text(json.dumps(value, sort_keys=True) + '\n')


def float32(value):
    return struct.unpack('f', struct.pack('f', float(value)))[0]


def float_text(value):
    if value.is_integer():
        return format(value, '.1f')
    for precision in range(1, 10):
        text = format(value, f'.{precision}g')
        if float32(text) == value:
            return text + '.0' if '.' not in text and 'e' not in text else text
    return str(value)


def validate(payload):
    if not payload['reads']:
        raise ValueError('Missing FASTQ inputs; an empty list is not a valid sample')
    reasons = []
    for value in payload['reads']:
        path = Path(value)
        if path.stat().st_size == 0:
            reasons.append(path.name + ':empty_file')
            continue
        size = 0
        try:
            with gzip.open(path, 'rb') as stream:
                for block in iter(lambda: stream.read(1024 * 1024), b''):
                    size += len(block)
        except (OSError, EOFError):
            reasons.append(path.name + ':invalid_gzip')
            continue
        if size == 0:
            reasons.append(path.name + ':empty_fastq')
    decision = dict(valid=not reasons)
    if reasons:
        phase = payload['op'].removeprefix('validate_')
        decision['diagnostic'] = [payload['sample'], phase + '_invalid_fastq', ','.join(reasons)]
    write_json('products/decision.json', decision)
    write_json('products/reads.json', payload['reads'])


def gate(payload):
    match = re.search(r'mapped \(([0-9]+(?:\.[0-9]+)?)%', Path(payload['flagstat']).read_text())
    pct = float32(match.group(1)) if match else 0.0
    lines = [line for line in Path(payload['wgs']).read_text().splitlines() if line and not line.startswith('#')]
    cells = lines[1].split('\t')
    mean, median = float32(cells[1]), float32(cells[3])
    p = payload['pipeline']
    result = dict(passed=pct >= p['min_align_pct'] and median >= p['min_median'])
    # Preserve the legacy boundary overlap (== min_align_pct is also in the diagnostic list).
    if pct <= p['min_align_pct'] or median < p['min_median']:
        result['diagnostic'] = [payload['sample'], *map(float_text, (pct, mean, median))]
    write_json('products/decision.json', result)


def diagnostics(payload):
    p = payload['pipeline']
    tag = p['batch_tag']
    directory = Path('public') / ('batch_reports/filter' if tag else 'Reports/general')
    directory.mkdir(parents=True, exist_ok=True)
    headers = {'bad_reads_invalid_fastq': 'sample_id\treason\tfiles',
               'bad_reads_low_coverage': 'sample_id\treads_mapped_pct\tmean_coverage\tmedian_coverage'}
    if p['input_mode'] == 'sra':
        headers['unsupported_sra_layout'] = 'sample_id\treason\tfastq_count'
    rows = {name: [] for name in headers}
    for dep in payload['decisions']:
        data = json.loads(Path(dep['path']).read_text())
        if 'diagnostic' in data:
            name = ('bad_reads_low_coverage' if dep['op'] == 'gate' else
                    'unsupported_sra_layout' if dep['op'] == 'sra_layout' else 'bad_reads_invalid_fastq')
            rows[name].append('\t'.join(map(str, data['diagnostic'])))
    for name, header in headers.items():
        suffix = '.' + tag if tag else ''
        (directory / (name + suffix + '.txt')).write_text(header + '\n' + ''.join(line + '\n' for line in sorted(rows[name])))


def run(payload):
    for name in ('products', 'public', 'metadata'):
        Path(name).mkdir(exist_ok=True)
    if payload['op'].startswith('validate_'):
        validate(payload)
    elif payload['op'] == 'gate':
        gate(payload)
    elif payload['op'] == 'diagnostics':
        diagnostics(payload)
    elif payload['op'] == 'source':
        write_json('products/sources.json', payload['sources'])
    else:
        raise ValueError(payload['op'])


if __name__ == '__main__':
    run(json.loads(Path(sys.argv[1]).read_text()))
