"""Flatten a tool-owned result tree without silently overwriting equal names."""
import shutil
import argparse
from pathlib import Path


def collect(source, target, exclude_bam=False):
    source, target = Path(source), Path(target)
    members = sorted(source.rglob('*'))
    files = []
    names = set()
    for path in members:
        if path.is_symlink():
            raise ValueError(f'Unsupported result symlink: {path}')
        if path.is_dir():
            continue
        if exclude_bam and path.name.endswith(('.bam', '.bai', '.bam.csi')):
            continue
        if not path.is_file() or path.name in names:
            raise ValueError(f'Conflicting/unsupported result: {path}')
        names.add(path.name)
        files.append(path)
    if not files:
        raise ValueError(f'Missing required results: {source}')
    target.mkdir(parents=True, exist_ok=True)
    if any((target / name).exists() for name in names):
        raise ValueError(f'Result destination is not empty: {target}')
    for path in files:
        shutil.move(str(path), target / path.name)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source')
    parser.add_argument('target')
    parser.add_argument('--exclude-bam', action='store_true')
    args = parser.parse_args()
    collect(args.source, args.target, args.exclude_bam)
