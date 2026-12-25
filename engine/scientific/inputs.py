"""Scientific configuration and metadata-only planning; payload hashes at execution."""
import csv
import hashlib
import json
import math
import re
from collections import Counter
from concurrent.futures import FIRST_COMPLETED, CancelledError, ThreadPoolExecutor, wait
from itertools import islice
from pathlib import Path
from threading import Event, Lock

from ..config import ConfigError, ROOT, positive, size_bytes
from ..model import IDENTIFIER
from ..storage import digest, tree_files

ASSETS = ('reference', 'rd_db', 'is6110', 'spoldb4', 'chr_name', 'levels',
          'multiqc_config', 'snpeff_data_dir', 'gbk', 'h37rv_feature_table',
          'kraken2_db', 'kraken2_db_2', 'profiler_db')


def identifier(value, label='sample'):
    if not isinstance(value, str) or not IDENTIFIER.fullmatch(value):
        raise ConfigError(f'{label}: нужен уникальный безопасный ID (ASCII буквы, цифры, ._-): {value!r}')
    return value


def configure(config):
    from .catalog import ENVIRONMENTS
    p = config['pipeline']
    if p['batch_size'] is None:
        p['batch_size'] = 0
    if type(p['snp_matrix']) is not bool:
        raise ConfigError('pipeline.snp_matrix: нужен boolean')
    if not isinstance(p['publish_intermediates'], list) or any(
            not isinstance(v, str) or v.lower() not in ('sra', 'bam') for v in p['publish_intermediates']):
        raise ConfigError('pipeline.publish_intermediates: список sra и/или bam')
    p['publish_intermediates'] = sorted({v.lower() for v in p['publish_intermediates']})
    if p['input_mode'] not in ('fastq', 'sra'):
        raise ConfigError('pipeline.input_mode: fastq или sra')
    for key in p:
        if key.startswith('skip_') and type(p[key]) is not bool:
            raise ConfigError(f'pipeline.{key}: нужен boolean')
    for key in ('min_align_pct', 'min_median'):
        if type(p[key]) not in (int, float) or not math.isfinite(p[key]) or p[key] < 0:
            raise ConfigError(f'pipeline.{key}: нужно конечное неотрицательное число')
    if p['min_align_pct'] > 100:
        raise ConfigError('min_align_pct не может превышать 100')
    positive(p['shard_size'], 'pipeline.shard_size')
    positive(p['batch_size'], 'pipeline.batch_size', zero=True)
    positive(p['resume_from'], 'pipeline.resume_from')
    if p['batch_size'] and (config['workflow'] != 'wgs' or p['batch_tag']):
        raise ConfigError('batch_size применим к WGS без ручного batch_tag')
    if p['resume_from'] > 1 and not p['batch_size']:
        raise ConfigError('resume_from требует сохранённый batch_size > 0')
    if not re.fullmatch(r'[1-9][0-9]*[KMGT]?', str(p['snp_sort_mem'])):
        raise ConfigError('snp_sort_mem: абсолютный размер, например 2G')
    for key in ASSETS:
        if p[key] is not None:
            if not isinstance(p[key], str) or not p[key]:
                raise ConfigError(f'pipeline.{key}: нужен путь')
            p[key] = str((ROOT / p[key]).resolve())
    if p['input_dir']:
        p['input_dir'] = str(Path(p['input_dir']).resolve())
    if p['batch_tag'] is not None:
        identifier(p['batch_tag'], 'batch_tag')
    if p['kraken2_db_2'] and not p['kraken2_db']:
        raise ConfigError('Для kraken2_db_2 нужна первая kraken2_db')
    for key, label in (('kraken2_db', 'kraken2_db_label'), ('kraken2_db_2', 'kraken2_db_label_2')):
        if p[key]:
            raw = p[label] or Path(p[key]).stem
            p[label] = identifier(re.sub(r'[^A-Za-z0-9._-]+', '_', raw).strip('_'), label)
    if p['kraken2_db_2'] and p['kraken2_db_label'] == p['kraken2_db_label_2']:
        raise ConfigError('Метки двух Kraken DB должны различаться')
    if not isinstance(p['resources'], dict):
        raise ConfigError('pipeline.resources: mapping имён задач → cpus/memory')
    for name, resources in p['resources'].items():
        if not isinstance(resources, dict) or set(resources) - {'cpus', 'memory'}:
            raise ConfigError(f'pipeline.resources.{name}: только cpus и memory')
        if 'cpus' in resources:
            positive(resources['cpus'], name + '.cpus')
        if 'memory' in resources:
            resources['memory'] = size_bytes(resources['memory'])
            positive(resources['memory'], name + '.memory')
    for name, definition in ENVIRONMENTS.items():
        config['environments'][name] = dict(definition, **config['environments'].get(name, {}))
    bwa = config['environments']['bwa']
    samtools = config['environments']['samtools']
    pure = Path(ENVIRONMENTS['bwa']['environment_file'])
    combined = pure.with_name('combined.yaml')
    if bwa.get('environment_file') in (str(pure), str(combined)):
        mixed = (bwa.get('profile', config['profile']) == 'conda'
                 and samtools.get('profile', config['profile']) != 'conda')
        bwa['environment_file'] = str(combined if mixed else pure)


def records(config, *, defer_fastq=False):
    if config['workflow'] in ('reports', 'snp-db'):
        root = config['pipeline']['input_dir']
        if not root or not Path(root).is_dir():
            raise ConfigError('Для отчётов нужен pipeline.input_dir / --input-dir с готовыми результатами')
        return []
    source = config.get('input')
    if not source or not Path(source).is_file():
        raise ConfigError('Нужен существующий --input samplesheet/list')
    if config['workflow'] == 'wgs' and config['pipeline']['input_mode'] == 'sra':
        ids = list(dict.fromkeys(line.strip() for line in Path(source).read_text().splitlines()
                                if line.strip() and not line.lstrip().startswith('#')))
        result = []
        for sample in ids:
            if not re.fullmatch(r'(?:SRR|ERR|DRR)[0-9]+', sample):
                raise ConfigError(f'Ожидается SRA Run accession: {sample!r}')
            result.append(dict(id=sample, accession=sample))
    else:
        with Path(source).open(newline='', encoding='utf-8-sig') as stream:
            reader = csv.DictReader(stream)
            if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
                raise ConfigError('Пустой samplesheet или повторные колонки')
            result = []
            for row in reader:
                if None in row or None in row.values():
                    raise ConfigError('Неполная строка samplesheet')
                sample = next((row.get(k) for k in ('sample', 'Sample', 'id', 'ID') if row.get(k)), None)
                if sample and config['workflow'] in ('annotation', 'matrix'):
                    sample = sample.strip()
                item = dict(id=identifier(sample))
                if config['workflow'] in ('annotation', 'matrix'):
                    paths = [(row.get('vcf') or row.get('VCF') or '').strip()]
                    if config['workflow'] == 'annotation' and not paths[0].lower().endswith(('.vcf', '.vcf.gz')):
                        raise ConfigError(f'{sample}: нужен .vcf или .vcf.gz')
                    item['vcf'] = str(Path(paths[0]).resolve())
                else:
                    paths = [row.get('fastq_1') or row.get('R1'), row.get('fastq_2') or row.get('R2')]
                    paths = [v for v in paths if v]
                    if not paths or any(not v.lower().endswith(('.fastq.gz', '.fq.gz')) for v in paths):
                        raise ConfigError(f'{sample}: нужны gzip FASTQ (.fastq.gz/.fq.gz)')
                    if (row.get('layout') or row.get('Layout') or '').strip().upper() == 'PAIRED' and len(paths) != 2:
                        raise ConfigError(f'{sample}: PAIRED требует два FASTQ')
                    item['reads'] = paths if defer_fastq else [str(Path(v).resolve()) for v in paths]
                    item['single_end'] = len(paths) == 1
                for value in (() if defer_fastq and 'reads' in item else paths):
                    if not value or not Path(value).is_file():
                        raise ConfigError(f'{sample}: файл не найден: {value!r}')
                result.append(item)
    ids = [r['id'] for r in result]
    if not ids or len(ids) != len(set(ids)):
        raise ConfigError('Вход пуст или содержит повторные sample ID')
    return result


def _hash_input(value, progress):
    path = Path(value)
    return tree_files(path, progress) if path.is_dir() else digest(path, progress)


def input_signature(config, tasks, progress=None, *, fastq_cache=None):
    reads, paths = set(), set()
    for task in tasks.values():
        paths.update(task.module.get('external', []))
        reads.update(task.item.get('reads', []))
        if task.item.get('vcf'):
            paths.add(task.item['vcf'])
    paths.update(reads)
    hashes = fastq_cache.lookup(reads, progress) if fastq_cache else {}

    def read(value, report):
        if fastq_cache and value in reads:
            return fastq_cache.read(value, report)
        return _hash_input(value, report)

    def complete(value, checksum):
        hashes[value] = checksum
        if fastq_cache and value in reads:
            fastq_cache.record(value, checksum)

    remaining = sorted(paths.difference(hashes))
    workers = min(config['storage']['hash_workers'], config['resources']['max_cpus'], len(remaining))
    try:
        if workers <= 1:
            for value in remaining:
                complete(value, read(value, progress))
        else:
            _parallel_hash(remaining, workers, read, complete, progress)
        if fastq_cache:
            fastq_cache.check_stable(progress)
    finally:
        if fastq_cache:
            fastq_cache.flush()
    return {value: hashes[value] for value in sorted(paths)}


def _parallel_hash(paths, workers, read, complete, progress):
    stopped = Event()
    lock = Lock()
    byte_counts = Counter()

    def on_chunk(path, count):
        if stopped.is_set():
            raise CancelledError()
        if progress is not None:
            with lock:
                byte_counts[path] += count

    remaining = iter(paths)
    pending = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        try:
            while True:
                for value in islice(remaining, workers - len(pending)):
                    pending[pool.submit(read, value, on_chunk)] = value
                if not pending:
                    break
                done, _ = wait(pending, timeout=0.25, return_when=FIRST_COMPLETED)
                for future in done:
                    value = pending.pop(future)
                    complete(value, future.result())
                # Only the scheduler thread writes progress and benchmark state.
                if progress is not None:
                    with lock:
                        updates, byte_counts = byte_counts, Counter()
                    for path, count in updates.items():
                        progress(path, count)
        finally:
            stopped.set()
            for future in pending:
                future.cancel()
