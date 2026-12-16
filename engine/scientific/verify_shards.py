"""Reject the converter's historical rc=0 partial result before engine publication."""
import gzip
import sys
from pathlib import Path


def verify(list_path, samples_path):
    expected = []
    for path in Path(list_path).read_text().splitlines():
        opener = gzip.open if path.endswith('.gz') else open
        with opener(path, 'rt') as stream:
            header = next((line.rstrip('\n').split('\t') for line in stream if line.startswith('#CHROM\t')), [])
        if len(header) != 10:
            raise ValueError(f'Expected exactly one VCF sample: {path}')
        expected.append(header[9])
    actual = Path(samples_path).read_text().splitlines()
    if len(set(expected)) != len(expected) or set(actual) != set(expected):
        raise ValueError(f'Incomplete SNP shard cohort: expected={len(expected)}, actual={len(actual)}, '
                         f'missing={sorted(set(expected) - set(actual))}, extra={sorted(set(actual) - set(expected))}')


if __name__ == '__main__':
    verify(*sys.argv[1:])
