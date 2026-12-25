"""Independent CLI; the Bash dispatcher preserves the standalone report interface."""
from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from pathlib import Path

import yaml

from . import __version__
from .config import ConfigError, load_config, read_yaml
from .environments import inspect
from .model import modules, plan
from .resources import Resources
from .storage import safe_path


def parser():
    p = argparse.ArgumentParser(prog='tb-lite.sh', allow_abbrev=False,
        description='TB-Lite: WGS, аннотация, SNP-матрица и отчёты без Nextflow.',
        epilog='Отчёты: ./tb-lite.sh --reports-only --help. --profile задаёт среду; --machine-profile задаёт бюджет машины.')
    for flag in ('input', 'outdir', 'config'):
        p.add_argument('--' + flag)
    p.add_argument('--conda-versions', metavar='YAML', help='Выбор версий программ и TBDB. Меню: ./tb-lite.sh versions')
    p.add_argument('--tools-config', metavar='YAML', help='Отдельные options, versions и environment_versions научных программ')
    p.add_argument('--workflow', choices=('wgs', 'annotation', 'matrix', 'reports', 'snp-db', 'demo', 'custom'))
    p.add_argument('--input-mode', '--input_mode', choices=('fastq', 'sra'))
    p.add_argument('--input-dir', '--input_dir')
    legacy_input = p.add_mutually_exclusive_group()
    legacy_input.add_argument('--samples')
    legacy_input.add_argument('--sra-ids', '--sra_ids')
    legacy_input.add_argument('--vcf-list', '--vcf_list')
    legacy_input.add_argument('--vcf-input', '--vcf_input')
    p.add_argument('--vcf-annotation-only', '--vcf_annotation_only', action='store_true')
    p.add_argument('--batch-size', type=int, help='Включить WGS-батчи по N образцов; без настройки или при 0 — весь набор без разбиения')
    p.add_argument('--snp-matrix', action='store_true', default=None, help='Дополнительно построить SNP-матрицу всей когорты')
    p.add_argument('--publish-intermediates', nargs='+', type=str.lower, choices=('sra', 'bam'),
                   help='Сохранить SRA и/или итоговые BAM с индексами (включая BAM ISMapper); по умолчанию не публикуются')
    p.add_argument('--resume-from', type=int)
    for flag in ('reference', 'rd-db', 'is6110', 'spoldb4', 'chr-name', 'levels', 'multiqc-config',
                 'snpeff-db', 'snpeff-data-dir', 'gbk', 'h37rv-feature-table', 'kraken2-db',
                 'kraken2-db-label', 'kraken2-db-2', 'kraken2-db-label-2', 'batch-tag'):
        p.add_argument(*dict.fromkeys(('--' + flag, '--' + flag.replace('-', '_'))), dest=flag.replace('-', '_'))
    for flag in ('min-align-pct', 'min-median'):
        p.add_argument('--' + flag, type=float)
    for flag in ('skip-qc', 'skip-kraken', 'skip-multiqc', 'skip-final-reports', 'skip-snp-matrix', 'skip-snp-db'):
        p.add_argument('--' + flag, '--' + flag.replace('-', '_'), action='store_true', default=None)
    p.add_argument('--profile', choices=('local', 'conda', 'docker'))
    p.add_argument('--conda-cache', choices=('shared', 'run'), help='Общий кэш в ~/.cache/tb-lite/conda (по умолчанию) или кэш этого outdir')
    p.add_argument('--conda-cache-dir', help='Явный каталог кэша окружений; имеет приоритет над --conda-cache')
    p.add_argument('--conda-executable', help='Программа conda или абсолютный путь к ней')
    p.add_argument('--profiler-db', help='Подготовленная tbdb с закреплённым commit; иначе создаётся автоматически')
    p.add_argument('--machine-profile', choices=('local', 'cluster'))
    p.add_argument('--batch-verify', choices=('auto', 'full'),
                   help='Проверка при закрытии батча: auto использует проверенные файлы, full перечитывает их')
    p.add_argument('--verify-content', action='store_true',
                   help='Полная проверка входов, ресурсов и выходов WGS по содержимому, включая SQLite integrity_check')
    p.add_argument('--rehash-results', action='store_true',
                   help='При восстановлении научных задач заново проверить содержимое их сохранённых файлов')
    p.add_argument('--rehash-fastq', action='store_true',
                   help='В этом запуске заново прочитать все исходные FASTQ для SHA-256')
    p.add_argument('--hash-workers', type=int, metavar='N',
                   help='Проверять SHA-256 до N входных файлов одновременно (по умолчанию 8, в пределах --max-cpus)')
    for flag in ('max-cpus', 'max-jobs', 'max-retries'):
        p.add_argument('--' + flag, type=int)
    for flag in ('max-memory', 'min-free-disk'):
        p.add_argument('--' + flag)
    p.add_argument('--error-strategy', choices=('terminate', 'ignore', 'retry', 'retry_ignore', 'retry_terminate'))
    p.add_argument('--progress', choices=('auto', 'compact', 'detailed'))
    p.add_argument('--benchmark-interval', type=float)
    for flag in ('resume', 'keep-temp', 'no-progress', 'no-color', 'benchmark', 'skip-reports', 'watch'):
        p.add_argument('--' + flag, action='store_true', default=None)
    modes = p.add_mutually_exclusive_group()
    for flag in ('check', 'dry-run', 'print-config', 'status', 'prepare-environments'):
        modes.add_argument('--' + flag, action='store_true')
    p.add_argument('--version', action='version', version=f'TB-Lite engine {__version__}')
    return p


def configuration(args):
    # Keep the existing input spellings, translating them to an explicit workflow.
    for alias, workflow, input_mode in (('samples', 'wgs', 'fastq'), ('sra_ids', 'wgs', 'sra'),
                                        ('vcf_list', 'annotation', None), ('vcf_input', 'matrix', None)):
        value = getattr(args, alias)
        if value is not None:
            if args.input is not None and args.input != value:
                raise ConfigError(f'Конфликт --input и --{alias}')
            if args.workflow is not None and args.workflow != workflow:
                raise ConfigError(f'--{alias} задаёт workflow={workflow}')
            if input_mode and args.input_mode and args.input_mode != input_mode:
                raise ConfigError(f'--{alias} задаёт input-mode={input_mode}')
            args.input, args.workflow = value, workflow
            if input_mode:
                args.input_mode = input_mode
    if args.vcf_annotation_only:
        if args.workflow and args.workflow != 'annotation':
            raise ConfigError('--vcf_annotation_only задаёт workflow=annotation')
        args.workflow = 'annotation'
    if args.snp_matrix and args.skip_snp_matrix:
        raise ConfigError('--snp-matrix и --skip-snp-matrix несовместимы')
    overrides = {}
    if args.tools_config:
        overrides['tools'] = read_yaml(args.tools_config)
    if args.conda_versions:
        from .version_picker import compile_profile
        overrides['conda'] = {'version_profile': compile_profile(read_yaml(args.conda_versions))}
    mapping = {'max_cpus': ('resources', 'max_cpus'), 'max_memory': ('resources', 'max_memory'),
               'batch_verify': ('storage', 'batch_verify'),
               'hash_workers': ('storage', 'hash_workers'),
               'max_jobs': ('resources', 'max_jobs'), 'min_free_disk': ('storage', 'min_free_disk'),
               'keep_temp': ('storage', 'keep_temp'), 'error_strategy': ('errors', 'strategy'),
               'max_retries': ('errors', 'max_retries'), 'progress': ('display', 'mode'),
               'no_progress': ('display', 'enabled'), 'no_color': ('display', 'colors'),
               'benchmark': ('benchmark', 'enabled'), 'benchmark_interval': ('benchmark', 'interval'),
               'skip_reports': ('reports', 'skip')}
    mapping.update(conda_cache=('conda', 'cache'), conda_cache_dir=('conda', 'cache_dir'),
                   conda_executable=('conda', 'executable'))
    for key in ('input', 'outdir', 'profile', 'machine_profile', 'workflow'):
        if getattr(args, key) is not None:
            overrides[key] = getattr(args, key)
    pipeline_keys = ('input_mode', 'input_dir', 'reference', 'rd_db', 'is6110', 'spoldb4', 'chr_name',
                     'levels', 'multiqc_config', 'snpeff_db', 'snpeff_data_dir', 'gbk', 'h37rv_feature_table',
                     'kraken2_db', 'kraken2_db_label', 'kraken2_db_2', 'kraken2_db_label_2', 'batch_tag',
                     'min_align_pct', 'min_median', 'skip_qc', 'skip_kraken', 'skip_multiqc',
                     'skip_final_reports', 'snp_matrix', 'publish_intermediates', 'skip_snp_matrix', 'skip_snp_db', 'batch_size', 'resume_from', 'profiler_db')
    for key in pipeline_keys:
        if getattr(args, key) is not None:
            overrides.setdefault('pipeline', {})[key] = getattr(args, key)
    if args.input and not args.config and not args.resume and not args.workflow:
        overrides['workflow'] = 'wgs'
    if args.resume_from is not None and not args.resume:
        raise ConfigError('--resume-from требует --resume и сохранённый план батчей')
    if not args.status:
        overrides.setdefault('pipeline', {})['resume_from'] = args.resume_from if args.resume_from is not None else 1
    for key, (section, option) in mapping.items():
        value = getattr(args, key)
        if value is not None:
            overrides.setdefault(section, {})[option] = not value if key in ('no_progress', 'no_color') else value
    saved = None
    if args.resume or args.status:
        if not args.outdir:
            raise ConfigError('--resume/--status требуют --outdir')
        saved = read_yaml(safe_path(Path(args.outdir) / '.tb-lite/config.yaml'))
        if args.status and args.no_progress is None:
            overrides.setdefault('display', {})['enabled'] = True
    config = load_config(args.config, overrides, saved)
    # Sampling is opt-in for each invocation, including resume. Stored telemetry
    # settings supply the interval, never permission to start a new measurement.
    if not args.status:
        config['benchmark']['enabled'] = bool(args.benchmark)
    return config


def main(argv=None):
    p = parser()
    args = p.parse_args(argv)
    if args.watch and not args.status:
        p.error('--watch используется только с --status')
    try:
        config = configuration(args)
        if args.print_config:
            print(yaml.safe_dump(config, allow_unicode=True, sort_keys=False), end='')
            return 0
        if args.status:
            from .progress import watch
            return watch(config['outdir'], config, bool(args.watch))
        if args.check or args.prepare_environments or args.dry_run:
            specs = modules(config)
        if args.prepare_environments:
            import signal
            def interrupted(signum, frame):
                raise KeyboardInterrupt(f'Сигнал {signum}')
            previous = signal.signal(signal.SIGTERM, interrupted)
            try:
                print(json.dumps(inspect(config, specs, create=True), indent=2, ensure_ascii=False))
            finally:
                signal.signal(signal.SIGTERM, previous)
            print('Окружения подготовлены. Научные задачи не запускались.')
            return 0
        if args.check:
            print(json.dumps(inspect(config, specs), indent=2, ensure_ascii=False))
            print('Окружения доступны. Задачи не запускались, выходные каталоги не создавались.')
            return 0
        if config['workflow'] == 'wgs' and not args.dry_run:
            tasks = None
            # The scheduler opens the owner display before parsing a large cohort.
        else:
            tasks = plan(config)
        budget = Resources(**config['resources'])
        for task in (tasks or {}).values():
            if task.state != 'skipped':
                budget.validate(task.cpus, task.memory, task.key)
        if args.dry_run:
            print(f"TB-Lite · план: {len(tasks)} задач · profile={config['profile']} · machine={config['machine_profile']}")
            print(f"Бюджет: {budget.max_cpus} CPU, {budget.max_memory} bytes, jobs={budget.max_jobs or 'без отдельного лимита'}")
            for spec in specs:
                count = sum(t.module['name'] == spec['name'] for t in tasks.values())
                print(f"{spec['group']} / {spec['label']}: {count} · зависимости={spec['dependencies']} · "
                      f"среда={spec['environment']} · ресурсы={spec['resources']} · enabled={spec['enabled']}")
                for pub in spec['publish'].values():
                    print(f"  → {pub['path']} ({pub['policy']})")
            print('План не запускает команды и не проверяет доступность сред; для этого есть --check.')
            return 0
        if not config['outdir']:
            raise ConfigError('Для запуска нужен --outdir')
        from .scheduler import run
        return run(config, tasks, resume=bool(args.resume), rehash_fastq=args.rehash_fastq,
                   rehash_results=args.rehash_results, verify_content=args.verify_content)
    except KeyboardInterrupt:
        return 130
    except (ValueError, RuntimeError, OSError, KeyError, sqlite3.Error) as exc:
        print(f'TB-Lite: {exc}', file=sys.stderr)
        return 2


if __name__ == '__main__':
    sys.exit(main())
