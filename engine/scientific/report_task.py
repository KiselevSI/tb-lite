"""Run one existing report function in an isolated engine task, without its scheduler."""
import json
import os
import shutil
import sys
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'bin'))
from batch_report_tasks import TASKS, required
from report_resume import ARTIFACTS


def run(payload):
    key = payload['key']
    stage = Path('stage')
    for directory in (stage / 'general', stage / 'tb-platform', Path('products'), Path('public/Reports')):
        directory.mkdir(parents=True, exist_ok=True)
    # Each dependency owns distinct outputs. Copy only its declared files into this task.
    for dep in payload['dependencies']:
        products, public = Path(dep['data']), Path(dep['public'])
        for path in products.iterdir():
            if path.is_file():
                shutil.copyfile(path, path.name)
        for member in dep['files']:
            relative = Path(member)
            if relative.parts[0] != 'Reports':
                raise ValueError(f'Unexpected report dependency: {member}')
            target = stage / relative.relative_to('Reports')
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(public / relative, target)
    p = payload['pipeline']
    c = SimpleNamespace(input_dir=Path(payload['input_dir']), outdir=Path(payload['outdir']) / 'Reports',
        platform=stage / 'tb-platform', general=stage / 'general',
        report_threads=payload['cpus'], general_threads=payload['cpus'], profiler_jobs=payload['cpus'],
        snp_threads=payload['cpus'], snp_sort_mem=p['snp_sort_mem'], with_kraken=bool(payload['sources']['kraken']),
        gbk=Path(p['gbk']), spoldb4=Path(p['spoldb4']))
    sources = {k: [Path(v) for v in values] for k, values in payload['sources'].items()}
    if key == 'general':
        c.paths = (required(sources['wgs'], 'wgs'), required(sources['flagstat'], 'flagstat'))
    elif key == 'is6110':
        c.paths = (sources['is6110'], True)
    elif key in ('filter', 'final'):
        c.paths = None
    else:
        c.paths = required(sources[key], key)
    TASKS[key](c)
    for name in ARTIFACTS[key]:
        source = stage / name if '/' in name else Path(name)
        if not source.is_file():
            raise RuntimeError(f'{key}: missing required report artifact {source}')
        dest = Path('public/Reports') / name if '/' in name else Path('products') / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, dest)


if __name__ == '__main__':
    run(json.loads(Path(sys.argv[1]).read_text()))
