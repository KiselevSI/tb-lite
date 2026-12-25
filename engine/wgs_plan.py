"""Incremental materialization of the WGS graph inside a single locked engine run."""
import copy
import json
from collections.abc import Mapping
from functools import lru_cache

from .progress import combine, counts, task_summary
from pathlib import Path

from .config import ConfigError
from .scientific.graph import build, compile_windows
from .scientific.inputs import records
from .storage import atomic_json, file_stamp, safe_path


class StoredArtifacts(Mapping):
    """Cold descriptors are loaded only if a later consumer needs their files."""
    def __init__(self, load, key):
        self.load, self.key = load, key

    def __getitem__(self, alias):
        return self.load(self.key)[alias]

    def __iter__(self):
        return iter(self.load(self.key))

    def __len__(self):
        return len(self.load(self.key))

    def items(self):
        return self.load(self.key).items()

    def values(self):
        return self.load(self.key).values()


def sum_counts(target, extra):
    for key in target:
        target[key] += extra[key]


def status(c):
    if c['done'] < c['total']:
        return 'retry' if c['retry'] else 'running' if c['running'] else 'pending'
    for state in ('failed', 'blocked', 'cancelled', 'skipped'):
        if c[state]:
            return state
    return 'restored' if c['restored'] == c['total'] else 'success'


class WgsPlan(dict):
    def __init__(self, config):
        super().__init__()
        self.config = config
        self.csv_stamp = file_stamp(Path(config['input']).stat())
        self.items = records(config, defer_fastq=True)
        self.input_base = Path.cwd()
        self.has_relative = any(not path.startswith('/') for item in self.items for path in item.get('reads', ()))
        self.samples = len(self.items)
        self.batch_size = config['pipeline']['batch_size']
        self.batch_count = (self.samples + self.batch_size - 1) // self.batch_size if self.batch_size else 0
        if self.batch_count and config['pipeline']['resume_from'] > self.batch_count:
            raise ConfigError(f'resume_from вне диапазона 1..{self.batch_count}')
        template_config = dict(config, pipeline=dict(config['pipeline'], resume_from=1))
        blueprint = build(template_config, self.items[:1])
        self.specs = [t.module for t in blueprint.values()]
        self.history = task_summary({})
        self.current = {}
        self.program_totals = {}
        self.group_totals = {}
        self.sample_groups = set()
        self.item_programs = set()
        cohort_ids = {}
        self.compact_modules = {}
        for t in blueprint.values():
            group, name = t.module['group'], t.module['name']
            item = t.module['scope'] == 'item'
            weight = self.samples if item else self.batch_count if t.module.get('batch') else 1
            self.program_totals[group, name] = self.program_totals.get((group, name), 0) + weight
            if item:
                self.sample_groups.add(group)
                self.item_programs.add(name)
            else:
                cohort_ids.setdefault(group, set()).add('batch' if t.module.get('batch') else t.item['id'])
        for group, _ in self.program_totals:
            ids = cohort_ids.get(group, set())
            self.group_totals[group] = self.samples if group in self.sample_groups else (
                len(ids - {'batch'}) + (self.batch_count if 'batch' in ids else 0))
        self.total = sum(self.program_totals.values())
        self.legacy_records = None
        self.finished_batches = 0
        self.loaded_samples = 0

    def prepare(self, out, resume, csv_digest):
        if file_stamp(Path(self.config['input']).stat()) != self.csv_stamp:
            raise ConfigError('Список образцов изменился при подготовке запуска')
        path = safe_path(out / '.tb-lite/batches.json')
        if not self.batch_size:
            if path.exists():
                raise ConfigError('batch-size изменён; для запуска без батчей нужен другой outdir')
            return
        expected = dict(input=self.config['input'], input_sha256=csv_digest,
                        input_mode=self.config['pipeline']['input_mode'], batch_size=self.batch_size)
        if path.exists():
            previous = json.loads(path.read_text())
            if any(previous.get(k) != v for k, v in expected.items()):
                raise ConfigError('Состав/порядок входа или batch-size изменён; для нового batch plan нужен другой outdir')
            if previous.get('version') == 1 and len(previous['records']) == self.samples:
                self.legacy_records = previous['records']
            elif previous.get('version') == 2 and self.has_relative and isinstance(previous.get('input_base'), str):
                self.input_base = Path(previous['input_base'])
                if not self.input_base.is_absolute() or previous != dict(expected, version=2, samples=self.samples,
                                                                         input_base=str(self.input_base)):
                    raise ConfigError('Изменился сохранённый план батчей')
            elif previous != dict(expected, version=2, samples=self.samples, **self.relative_base()):
                raise ConfigError('Изменился сохранённый план батчей')
        elif resume:
            raise ConfigError('Отсутствует сохранённый batch plan; нельзя пропускать или переопределять батчи')
        else:
            atomic_json(path, dict(expected, version=2, samples=self.samples, **self.relative_base()))

    def relative_base(self):
        if self.has_relative:
            return {'input_base': str(self.input_base)}
        return {}

    def windows(self, state, resume):
        # A v1 receipt certifies the entire logical batch. Materialize all its
        # members before validating it, but never inspect a subsequent batch.
        width = min(256, max(32, self.config['resources']['max_cpus']))
        load = lru_cache(maxsize=128)(lambda key: state.previous(key)['artifacts'])
        group = []
        open_batch = []
        number, whole = None, False
        for window, sealed in compile_windows(self.config, self.items, width, self.input_base):
            batch = next((t.module['batch'] for t in window if t.module.get('batch')), None)
            if batch != number:
                number = batch
                whole = resume and batch and (batch < self.config['pipeline']['resume_from'] or
                    state.db.execute('SELECT 1 FROM batch_checkpoints WHERE number=?', (batch,)).fetchone())
            if self.legacy_records is not None:
                for t in window:
                    if t.module['adapter'] == 'validate_raw':
                        if self.legacy_records[self.loaded_samples] != dict(batch=batch, **t.item):
                            raise ConfigError('Изменился состав сохранённого батча')
                        self.loaded_samples += 1
            else:
                self.loaded_samples += sum(t.module['adapter'] == 'validate_raw' for t in window)
            group.extend(window)
            if batch and whole and not sealed:
                continue
            self.current = {t.key: t for t in group}
            self.update(self.current)
            yield group, batch, sealed
            self.merge(self.history, task_summary(self.current))
            open_batch.extend(group)
            if sealed or batch is None:
                for t in open_batch:
                    # Only proven terminal tasks are compacted, after any receipt
                    # has been committed. Their dependency keys live in consumers.
                    spec = t.module
                    key = (spec['name'], spec.get('batch'), spec['scope'])
                    if key not in self.compact_modules:
                        self.compact_modules[key] = {k: spec[k] for k in (
                            'name', 'adapter', 'scope', 'environment', 'label', 'group', 'batch', 'paired_only')
                            if k in spec}
                    t.module = self.compact_modules[key]
                    if t.artifacts:
                        t.artifacts = StoredArtifacts(load, t.key)
                    t.needs = ()
                    t.process = t.log = t.work = None
                open_batch.clear()
            self.current, group = {}, []

    def merge(self, target, extra):
        sum_counts(target['records'], extra['records'])
        sum_counts(target['tasks'], extra['tasks'])
        groups = {g['label']: g for g in target['groups']}
        for row in extra['groups']:
            label = row['label']
            if label not in groups:
                groups[label] = dict(label=label, counts=counts([]), programs=[], state=row['state'])
                target['groups'].append(groups[label])
            group = groups[label]
            group['state'] = combine((group['state'], row['state']))
            if label not in self.sample_groups or any(p['name'] in self.item_programs for p in row['programs']):
                sum_counts(group['counts'], row['counts'])
            programs = {p['name']: p for p in group['programs']}
            for p in row['programs']:
                if p['name'] not in programs:
                    group['programs'].append(p)
                    continue
                prev = programs[p['name']]
                sum_counts(prev['counts'], p['counts'])
                if p['first']:
                    prev['first'] = min(prev['first'] or p['first'], p['first'])
                    prev['last'] = max(prev['last'], p['last'])
                    prev['elapsed'] = prev['last'] - prev['first']

    def summary(self):
        data = copy.deepcopy(self.history)
        self.merge(data, task_summary(self.current))
        data['records']['total'] = self.samples
        data['tasks']['total'] = self.total
        data['batches'].update(total=self.batch_count, done=self.finished_batches,
                               active=self.finished_batches + 1 if self.finished_batches < self.batch_count else None)
        for group in data['groups']:
            group['counts']['total'] = self.group_totals[group['label']]
            planned = sum(n for (label, _), n in self.program_totals.items() if label == group['label'])
            if sum(p['counts']['done'] for p in group['programs']) < planned:
                group['state'] = combine((group['state'], 'pending'))
            for program in group['programs']:
                program['counts']['total'] = self.program_totals[group['label'], program['name']]
                program['state'] = status(program['counts'])
        return data
