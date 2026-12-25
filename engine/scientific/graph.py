"""Compile the existing scientific stages into the common scheduler's Task DAG."""
import json
from pathlib import Path

from ..config import ConfigError, ROOT
from ..model import GOOD, Task
from ..tool_settings import ADAPTER_PROGRAM, arguments
from .catalog import PROGRAMS
from .inputs import records

REPORT_DEPS = {'samples': [], 'fastp': [], 'general': ['samples'], 'profiler': [],
               'is6110': [], 'spoligo': [], 'rd': [], 'tblg': [], 'tbmix': ['samples'],
               'filter': ['tbmix', 'tblg'],
               'final': ['fastp', 'general', 'profiler', 'spoligo', 'filter', 'tblg', 'tbmix']}


def build(config, items=None):
    tasks = {}
    if items is None:
        items = records(config)
    for window, _ in compile_windows(config, items, 0):
        tasks.update((t.key, t) for t in window)
    return tasks


def compile_windows(config, items, window_size, input_base=None):
    """Emit the existing DAG in scheduling order. Cohort dependency order is stable."""
    p, mode = config['pipeline'], config['workflow']
    item_ids = {item['id'] for item in items}
    membership = {item['id']: index // p['batch_size'] + 1 for index, item in enumerate(items)} if p['batch_size'] else {}
    batch_numbers = sorted(set(membership.values()))
    if batch_numbers and p['resume_from'] > len(batch_numbers):
        raise ConfigError(f'resume_from вне диапазона 1..{len(batch_numbers)}')
    tasks = {}
    ready = []
    code = [str(path.relative_to(ROOT)) for path in sorted((ROOT / 'engine/scientific').iterdir()) if path.is_file()]
    code += ['bin/' + name for name in ('batch_report_tasks.py', 'report_resume.py', 'report_io.py',
             'build_metrics_table.py', 'filter_table_by_samples.py', 'profiler_parser.py', 'merge_snp_shards.sh',
             'write_import_snp_sql.py', 'build_is6110_tables.py', 'build_spoligo_table.py', 'concat_tables.py',
             'filter_tbmix.py', 'kraken_top_hits.py', 'build_final_table.py', 'rd_scan.py', 'add_unclassified.sh',
             'vcf_to_snp_shards.py', 'add_name_strand.py', 'dedup_ann_columns.py', 'tb_mix.py')]

    def add(op, item=None, needs=(), *, name=None, join=False, condition=None, assets=(), **extra):
        item = item or {'id': 'cohort'}
        name = name or op
        env, cpus, gib, group = PROGRAMS[op]
        resources = dict(cpus=cpus, memory=gib * 1024**3)
        resources.update(p['resources'].get(name, p['resources'].get(op, {})))
        spec = dict(name=name, adapter=op, label=name, group=group, inputs={},
                    outputs={'data': 'products', 'public': 'public', 'meta': 'metadata'},
                    dependencies=list(dict.fromkeys(t.module['name'] for t in needs)),
                    # The scientific application has one bounded failure policy:
                    # initial execution + one retry, then stop with an error.
                    environment=env, resources=resources, error_strategy='retry_terminate', max_retries=1,
                    publish={'public': {'path': '', 'policy': 'keep'}}, enabled=True,
                    command=['bash', 'scientific-command.sh'], code=code,
                    scope='item' if ('reads' in item or 'accession' in item or 'vcf' in item) and item['id'] in item_ids else 'cohort', join=join,
                    condition=condition, external=[p[k] for k in assets if p[k]],
                    max_forks=2 if op == 'kraken' else 6 if gib == 8 else 12, **extra)
        if op == 'multiqc' and p['multiqc_config'] == str(ROOT / 'assets/multiqc/multiqc_config.yaml'):
            spec['qc_overview'] = True
            spec['code'] = [*code, 'bin/multiqc_overview.py', 'assets/multiqc/tb-lite.css']
        program = ADAPTER_PROGRAM.get(op)
        if program:
            spec['tool_args'] = arguments(program, config['tools']['options'].get(program, {}))
        if op == 'sra_prefetch':
            spec['network'] = True
        if op == 'sra_settings':
            spec['network'] = True
        if op in ('reference_index', 'freebayes'):
            spec['memory_per_attempt'] = True
        record = item if window_size and spec['scope'] == 'item' else dict(item)
        task = Task(f'{name}:{item["id"]}', spec, record, tuple(t.key for t in needs))
        if task.key in tasks:
            raise ConfigError(f'Duplicate scientific task: {task.key}')
        if batch_numbers:
            if spec['scope'] == 'item':
                spec['batch'] = membership[item['id']]
            elif not spec.get('batch') and op not in ('reference_index', 'reference_fai', 'sra_settings'):
                spec['batch_final'] = True
        tasks[task.key] = task
        ready.append(task)
        return task

    def annotate(vcf, item, *, matrix=False):
        source = vcf
        if p['snpeff_db'] == 'Mycobacterium_tuberculosis_h37rv':
            source = add('rename_chromosome', item, [vcf], name='matrix_rename' if matrix else None,
                         assets=('chr_name',), matrix=matrix)
        return add('snpeff', item, [source], name='matrix_snpeff' if matrix else None,
                   assets=('snpeff_data_dir',), matrix=matrix)

    variants, annotated, matrix_inputs, metrics, validations, kraken_combined = [], [], [], [], [], []
    if mode == 'wgs':
        index = add('reference_index', assets=('reference',))
        fai = add('reference_fai', assets=('reference',))
        sra_settings = add('sra_settings') if p['input_mode'] == 'sra' else None
        db_reads = {1: [], 2: []}
        batch_diagnostics, batch_shards = [], []
        validation_start = annotation_start = window_start = 0
        for position, item in enumerate(items, 1):
            if window_size and 'reads' in item:
                item['reads'] = [str(((input_base or Path.cwd()) / path).resolve()) for path in item['reads']]
            entry = []
            if sra_settings:
                prefetch = add('sra_prefetch', item, [sra_settings])
                layout = add('sra_layout', item, [prefetch, sra_settings])
                validations.append(layout)
                entry = [add('sra_dump', item, [prefetch, layout, sra_settings], condition=(layout.key, 'supported'))]
            raw = add('validate_raw', item, entry)
            fastp = add('fastp', item, [raw], condition=(raw.key, 'valid'))
            trimmed = add('validate_trimmed', item, [fastp])
            repair = add('repair', item, [trimmed], condition=(trimmed.key, 'valid'))
            final = add('validate_final', item, [repair])
            validations.extend([raw, trimmed, final])
            if not p['skip_qc']:
                metrics.append(add('fastqc', item, [final], condition=(final.key, 'valid')))
            mapped = add('mapping', item, [final, index], condition=(final.key, 'valid'), assets=('reference',))
            dedup = add('dedup', item, [mapped, fai], assets=('reference',))
            before_gate = {op: add(op, item, [dedup, fai], assets=('reference', 'levels') if op == 'tbmix' else ('reference',))
                           for op in ('wgs_metrics', 'alignment_metrics', 'samtools_stats', 'flagstat', 'tbmix')}
            gate = add('gate', item, [before_gate['wgs_metrics'], before_gate['flagstat']])
            validations.append(gate)
            metrics.extend([fastp, *before_gate.values()])
            called = add('freebayes', item, [dedup, fai, gate], condition=(gate.key, 'passed'), assets=('reference',))
            indexed = add('vcf_index', item, [called])
            norm = add('norm', item, [indexed, fai], assets=('reference',))
            vcf = add('view', item, [norm])
            variants.append(vcf)
            metrics.append(add('variant_stats', item, [vcf]))
            matrix_inputs.append(add('count', item, [vcf]))
            annotated.append(annotate(vcf, item))
            metrics.append(add('tblg', item, [vcf]))
            metrics.append(add('spotyping', item, [final, gate], condition=(gate.key, 'passed')))
            depth = add('mosdepth', item, [dedup, fai, gate], condition=(gate.key, 'passed'), assets=('reference',))
            metrics.append(add('rd', item, [depth], assets=('rd_db',)))
            prof_input = dedup
            if config['environments']['profiler'].get('profile', config['profile']) in ('conda', 'docker'):
                prof_input = add('profiler_bam', item, [dedup, gate], condition=(gate.key, 'passed'))
            metrics.append(add('profiler', item, [prof_input, gate], condition=(gate.key, 'passed')))
            metrics.append(add('ismapper', item, [final, gate], condition=(gate.key, 'passed'),
                               assets=('is6110', 'gbk'), paired_only=True))
            if p['kraken2_db'] and not p['skip_kraken']:
                for db in (1, 2):
                    key = 'kraken2_db' if db == 1 else 'kraken2_db_2'
                    if not p[key]:
                        continue
                    classified = add('kraken', item, [final], name=f'kraken_db{db}', db=db,
                                     condition=(final.key, 'valid'), assets=(key,))
                    bracken = add('bracken', item, [classified], name=f'bracken_db{db}', db=db, assets=(key,))
                    db_reads[db].append(add('unclassified', item, [classified, bracken], name=f'unclassified_db{db}', db=db))
                    metrics.append(classified)
            end_batch = bool(batch_numbers) and (position % p['batch_size'] == 0 or position == len(items))
            if end_batch:
                batch = membership[item['id']]
                diagnosis = add('diagnostics', {'id': f'batch_{batch}'}, validations[validation_start:],
                                join=True, batch=batch, pipeline_overrides={'batch_tag': f'batch_{batch}'})
                batch_diagnostics.append(tasks.pop(diagnosis.key))
                if not p['skip_snp_db']:
                    shard = add('shards', {'id': f'batch_{batch}', 'tag': f'batch_{batch}'},
                                annotated[annotation_start:], join=True, batch=batch)
                    batch_shards.append(tasks.pop(shard.key))
                validation_start, annotation_start = len(validations), len(annotated)
            if window_size and (end_batch or position - window_start == window_size or position == len(items)):
                yield ready, end_batch
                ready = []
                window_start = position
        for db, inputs in db_reads.items():
            if inputs:
                kraken_combined.append(add('combine_bracken', needs=inputs, name=f'combine_db{db}', db=db, join=True))
        add('diagnostics', needs=validations, join=True)
        # Insert batch tails at their historical positions in the final wait_for.
        tasks.update((t.key, t) for t in batch_diagnostics)
    elif mode in ('annotation', 'matrix'):
        if mode == 'matrix':
            fai = add('reference_fai', assets=('reference',))
        for item in items:
            prepared = add('prepare_vcf', item, matrix=mode == 'matrix')
            if mode == 'annotation':
                annotated.append(annotate(prepared, item))
            else:
                matrix_inputs.append(prepared)
    else:
        from .sources import inventory
        sources = inventory(Path(p['input_dir']))
        source = add('source', sources=sources)
        source.module['external'] = sorted(set(path for values in sources.values() for path in values))
        metrics = [source]
        if not p['skip_snp_db']:
            if sources['snp']:
                add('snp_finalize', needs=[source])
            elif sources['annotated']:
                rebuilt = []
                files = sources['annotated']
                for offset in range(0, len(files), p['shard_size']):
                    batch = files[offset:offset + p['shard_size']]
                    tag = f'rebuilt_{Path(batch[0]).name.split(".")[0]}_{len(batch)}'
                    rebuilt.append(add('shards', {'id': f'chunk{offset}', 'tag': tag, 'vcfs': batch}, [source]))
                add('snp_finalize', needs=rebuilt)
            else:
                raise ConfigError('Нет полных SNP shards или annotated VCF для восстановления SNP DB')
    if (mode == 'wgs' and p['snp_matrix'] and not p['skip_snp_matrix']) or mode == 'matrix':
        merged = add('matrix_merge', needs=[*matrix_inputs, fai], join=[t.key for t in matrix_inputs])
        ann = annotate(merged, {'id': 'cohort'}, matrix=True)
        view = add('matrix_view', needs=[ann])
        table = add('matrix_table', needs=[view])
        add('matrix_clean', needs=[table], assets=('h37rv_feature_table',))
    if mode == 'wgs' and not p['skip_snp_db']:
        if batch_numbers:
            shards = batch_shards
            tasks.update((t.key, t) for t in shards)
            if not config['reports']['skip']:
                add('snp_finalize', needs=shards, join=True)
        else:
            shards = [add('shards', needs=annotated, join=True)]
            if not config['reports']['skip']:
                add('snp_finalize', needs=shards, join=True)
    if mode in ('wgs', 'reports') and not config['reports']['skip']:
        if not p['skip_multiqc']:
            add('multiqc', needs=metrics, join=True, assets=('multiqc_config',))
        if not p['skip_final_reports']:
            report_tasks = {}
            dependencies = dict(REPORT_DEPS)
            if kraken_combined or (mode == 'reports' and sources.get('kraken')):
                dependencies['kraken'] = []
                dependencies['final'] = [*dependencies['final'], 'kraken']
            for name in [n for n in dependencies if n != 'final'] + ['final']:
                deps = [report_tasks[d] for d in dependencies[name]]
                upstream = metrics + kraken_combined if mode == 'wgs' else metrics
                report_tasks[name] = add('report', needs=[*upstream, *deps], name='report_' + name,
                    join=[t.key for t in upstream], report_key=name, assets=('gbk', 'spoldb4'))
    # Waiting does not supply data and must not turn a biological skip into a
    # missing-input error. All cohort reports wait for the full scientific graph.
    scientific = [t.key for t in tasks.values() if t.module['adapter'] not in ('report', 'multiqc')]
    for task in tasks.values():
        if task.module['adapter'] in ('report', 'multiqc'):
            task.module['wait_for'] = scientific
    unknown = set(p['resources']) - set(PROGRAMS) - {t.module['name'] for t in tasks.values()}
    if unknown:
        raise ConfigError(f'Неизвестные ресурсные overrides: {sorted(unknown)}')
    if not window_size:
        for path in {path for t in tasks.values() for path in t.module['external']}:
            if not Path(path).exists():
                raise ConfigError(f'Отсутствует ресурс {path}')
    if ready:
        yield ready, False


def skip_reason(task, tasks, config):
    condition = task.module.get('condition')
    if condition:
        producer, field = condition
        path = Path(tasks[producer].artifacts['data']['path']) / 'decision.json'
        if not json.loads(path.read_text())[field]:
            return f'Штатный отбор {producer}: {field}=false'
    if task.module.get('paired_only'):
        from .commands import reads_for
        if len(reads_for(task, tasks)) != 2:
            return 'ISMapper применяется только к paired-end'
    if task.module['adapter'] == 'matrix_merge':
        from .commands import matrix_vcfs
        if len(matrix_vcfs(task, tasks)) < 2:
            return 'SNP-матрица: нужно >=2 образцов с <5000 вариантами'
    if task.module['adapter'] in ('shards', 'combine_bracken', 'snp_finalize') and not task.item.get('vcfs'):
        if not any(tasks[k].state in GOOD for k in task.needs):
            return 'Нет прошедших образцов'
    if task.module['adapter'] == 'report':
        from .sources import from_tasks
        sources = from_tasks(task, tasks)
        if not sources['samples']:
            return 'Финальные таблицы: нет образцов, дошедших до вызова вариантов; QC и диагностика сохранены'
    return ''
