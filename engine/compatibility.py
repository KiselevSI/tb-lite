"""Explicit small-fixture publication comparison, never run during normal completion."""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

SERVICE = {'.tb-lite', '.tb-lite-work', '.tb-lite-publish.lock', 'logs', 'benchmark',
           '.batch-reports-resume', '.batch-reports-status.txt', '.batch-reports.lock',
           'configuration.yaml', 'summary.txt'}


def content(path):
    if path.suffix == '.xlsx':
        import openpyxl
        workbook = openpyxl.load_workbook(path, read_only=True, data_only=False)
        try:
            value = [(s.title, list(s.values)) for s in workbook.worksheets]
            return json.dumps(value, default=str).encode()
        finally:
            workbook.close()
    payload = gzip.open(path, 'rb').read() if path.suffix == '.gz' else path.read_bytes()
    if path.name.endswith(('.tsv', '.csv', '.tsv.gz', '.csv.gz')):
        delimiter = '\t' if '.tsv' in path.name else ','
        return json.dumps(list(csv.reader(payload.decode('utf-8-sig').splitlines(), delimiter=delimiter)), ensure_ascii=False).encode()
    if path.suffix == '.json':
        return json.dumps(json.loads(payload), sort_keys=True).encode()
    return payload


def inventory(root):
    result, broken, service = {}, [], []
    for path in sorted(Path(root).rglob('*')):
        relative = path.relative_to(root).as_posix()
        if relative.split('/')[0] in SERVICE:
            if path.is_file():
                service.append(relative)
            continue
        if path.is_symlink() and not path.exists():
            broken.append(relative)
        elif path.is_file():
            result[relative] = hashlib.sha256(content(path)).hexdigest()
    return result, broken, service


def compare(expected, actual):
    old, broken_old, _ = inventory(Path(expected))
    new, broken_new, service = inventory(Path(actual))
    missing, extra = sorted(old.keys() - new.keys()), sorted(new.keys() - old.keys())
    changed = sorted(k for k in old.keys() & new.keys() if old[k] != new[k])
    renamed = [(a, b) for a in missing for b in extra if old[a] == new[b]]
    return dict(missing=missing, extra=extra, changed=changed, possible_renames=renamed,
                broken_expected=broken_old, broken_actual=broken_new, new_service_files=service,
                compatible=not (missing or extra or changed or broken_old or broken_new))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--expected', required=True)
    parser.add_argument('--actual', required=True)
    args = parser.parse_args()
    for path in (args.expected, args.actual):
        if not Path(path).is_dir():
            parser.error(f'Нет каталога {path}')
    report = compare(args.expected, args.actual)
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0 if report['compatible'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
