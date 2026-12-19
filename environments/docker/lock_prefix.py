"""Write a micromamba explicit lock to stdout from a locally validated Conda prefix."""
import argparse
import json
from pathlib import Path
import re
from urllib.parse import urlsplit


def exported_records(prefix):
    records = []
    for path in sorted((prefix / 'conda-meta').glob('*.json')):
        record = json.loads(path.read_bytes())
        url = urlsplit(record.get('url', ''))
        parts = url.path.split('/')
        if (url.scheme != 'https' or url.netloc != 'conda.anaconda.org' or url.query or url.fragment
                or len(parts) != 4 or parts[1] not in ('conda-forge', 'bioconda')
                or parts[2] not in ('noarch', 'linux-64') or parts[3] != record.get('fn')):
            raise ValueError(f'{path.name}: expected public Conda package URL for linux-64/noarch')
        checksum = record.get('md5', '')
        if not re.fullmatch('[a-f0-9]{32}', checksum):
            raise ValueError(f'{path.name}: missing archive checksum')
        records.append(f'{url.geturl()}#{checksum}')
    if not records:
        raise ValueError(f'No Conda package records: {prefix}')
    return records


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('prefix', type=Path)
    args = parser.parse_args()
    print('@EXPLICIT', *exported_records(args.prefix), sep='\n')
