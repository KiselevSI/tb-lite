"""Resource-aware DAG scheduler. One owner writes state; observers only read snapshots."""
from __future__ import annotations

import json
import os
import shutil
import signal
import sys
import time
import uuid
from collections import deque
from datetime import datetime, timezone
from pathlib import Path

import yaml

from . import __version__, executor
from .benchmark import Benchmark
from .config import ROOT
from .logger import Logger
from .model import GOOD, TERMINAL
from .progress import Display, HostMetrics, snapshot
from .resources import Resources
from .resume import code_signature, fingerprint, restore, script_digest
from .state import State
from .storage import atomic_json, atomic_text, cleanup, digest, output_lock, source_lock, publish, safe_path, valid_artifacts, publication_manifest, reconcile_publications


class TaskFailure(RuntimeError):
    pass


def run(config, tasks, environments=None, resume=False, *, rehash_fastq=False, rehash_results=False):
    config = dict(config, outdir=str(safe_path(config['outdir'])))
    out = Path(config['outdir'])
    budget = Resources(**config['resources'])
    for task in tasks.values():
        if task.state != 'skipped':
            budget.validate(task.cpus, task.memory, task.key)
    code = code_signature()
    input_hash = digest(config['input']) if config.get('input') else ''
    run_id = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ-') + uuid.uuid4().hex[:8]
    with source_lock(config) as source_fds, output_lock(out) as output_fds:
        lock_fds = source_fds + output_fds
        for task in tasks.values():
            if task.module.get('adapter') == 'source':
                from .scientific.sources import inventory
                if inventory(Path(config['pipeline']['input_dir'])) != task.module['sources']:
                    raise RuntimeError('Источник изменился после построения плана; повторите команду')
        marker = out / '.tb-lite/engine.json'
        if marker.exists():
            metadata = json.loads(safe_path(marker).read_text())
            if metadata != {'version': 1, 'root': str(out)}:
                raise RuntimeError('Некорректный владелец состояния или перемещён outdir')
            if not resume:
                raise RuntimeError('В outdir уже есть запуск. Используйте --resume или другой --outdir')
            from .environments import recover_containers
            recover_containers(out)
        else:
            if (out / '.tb-lite/state.sqlite').exists():
                raise RuntimeError('Неизвестный владелец state.sqlite; существующий файл сохранён')
            for name in ('logs', 'benchmark', '.tb-lite-work', 'configuration.yaml', 'summary.txt', 'versions.txt'):
                if (out / name).exists() or (out / name).is_symlink():
                    raise RuntimeError(f'Конфликт служебного пути: {out / name}')
            for task in tasks.values():
                for publication in task.module['publish'].values():
                    if publication['policy'] == 'keep':
                        if not publication['path']:
                            continue  # Scientific tree members are checked individually before replacement.
                        target = safe_path(out / publication['path'].format(item=task.item['id']))
                        if target.exists():
                            raise RuntimeError(f'Защищён существующий пользовательский файл: {target}')
            atomic_json(marker, {'version': 1, 'root': str(out)})
        # Reject changes to a saved batch plan before replacing the resumable
        # configuration or starting environment preparation.
        if resume:
            from .scientific.batches import prepare
            prepare(config, tasks, out, True)
        with_state = State(out / '.tb-lite/state.sqlite')
        started = time.monotonic()
        meter = None
        def interrupted(signum, frame):
            raise KeyboardInterrupt(f'Сигнал {signum}')
        signal_handlers = {signum: signal.signal(signum, interrupted) for signum in (signal.SIGINT, signal.SIGTERM)}
        try:
            with_state.start_run(run_id, config)
            atomic_text(out / '.tb-lite/config.yaml', yaml.safe_dump(config, allow_unicode=True, sort_keys=False))
            atomic_text(out / 'configuration.yaml', yaml.safe_dump(config, allow_unicode=True, sort_keys=False))
            atomic_json(out / '.tb-lite/status.json', snapshot(tasks, config, budget, run_id, 'running',
                        started, ['Подготовка состояния и проверка восстановления'], None, HostMetrics().read(out)))
            if environments is None:
                from .environments import inspect
                def progress(message):
                    print(f'Окружения: {message}', file=sys.stderr, flush=True)
                    with_state.event(run_id, 'environments', 'preparing', message)
                    atomic_json(out / '.tb-lite/status.json', snapshot(tasks, config, budget, run_id, 'running',
                                started, [message], None, HostMetrics().read(out)))
                environments = inspect(config, [t.module for t in tasks.values()], create=True, progress=progress)
            if config['benchmark']['enabled']:
                meter = Benchmark(safe_path(out / 'benchmark' / run_id), config['benchmark']['interval'], resume)
            return _execute(config, tasks, environments, resume, out, budget, code, input_hash, run_id,
                            with_state, lock_fds, started, meter, rehash_fastq, rehash_results)
        except BaseException as exc:
            # Also cover setup/restoration failures before any worker was launched.
            phase = 'interrupted' if isinstance(exc, KeyboardInterrupt) else 'failed'
            actions = [
                lambda: with_state.finish_run(run_id, phase),
                lambda: atomic_json(out / '.tb-lite/run.json', dict(id=run_id, pid=os.getpid(), version=__version__, phase=phase)),
                lambda: atomic_text(out / 'summary.txt', f'run={run_id}\nstatus={phase}\nerror={exc}\n'),
                lambda: atomic_json(out / '.tb-lite/status.json', snapshot(tasks, config, budget, run_id, phase,
                                    started, [f'{type(exc).__name__}: {exc}'], None, HostMetrics().read(out))),
            ]
            def log_setup_failure():
                Logger(out / 'logs', run_id).engine_error(f'{type(exc).__name__}: {exc}')
            actions.append(log_setup_failure)
            for action in actions:
                try:
                    action()
                except BaseException as write_error:
                    print(f'Не удалось сохранить состояние: {write_error}', file=sys.stderr)
            if meter:
                try:
                    if not meter.stream.closed:
                        meter.finish_engine(tasks, with_state, run_id, phase)
                    meter.correct_outcome(phase)
                except BaseException as meter_error:
                    print(f'Не удалось завершить benchmark: {meter_error}', file=sys.stderr)
                finally:
                    meter.stream.close()
            raise
        finally:
            with_state.close()
            for signum, previous in signal_handlers.items():
                signal.signal(signum, previous)


def _execute(config, tasks, environments, resume, out, budget, code, input_hash, run_id, state, lock_fds, started, meter, rehash_fastq, rehash_results):
    run_work = safe_path(out / '.tb-lite-work' / run_id)
    run_work.mkdir(parents=True)
    (run_work / '.owned').touch()
    logs = Logger(out / 'logs', run_id)
    events = deque(maxlen=5)
    host = HostMetrics()
    phase = 'running'
    recovery = dict(total=len(tasks), restored=0, invalid=0, unfinished=0) if resume else None
    from .scientific import batches
    batch_groups = batches.prepare(config, tasks, out, resume)
    registry_run = None
    if config['workflow'] not in ('demo', 'custom'):
        from report_registry import begin
        registry_run = begin(out)
    for name in ('config.yaml',):
        atomic_text(out / '.tb-lite' / name, yaml.safe_dump(config, allow_unicode=True, sort_keys=False))
    atomic_text(out / 'configuration.yaml', yaml.safe_dump(config, allow_unicode=True, sort_keys=False))
    atomic_json(out / '.tb-lite/versions.json', environments)
    atomic_json(out / '.tb-lite/run.json', dict(id=run_id, pid=os.getpid(), version=__version__, started=time.time(), phase=phase))
    used_environments = set()

    if config['workflow'] not in ('demo', 'custom'):
        from .fastq_cache import FastqCache
        from .scientific.inputs import input_signature
        fastq_cache = FastqCache(state, reuse=resume and not rehash_fastq)
        hash_updated, hash_bytes = 0, 0
        def hash_progress(path, count):
            nonlocal hash_updated, hash_bytes
            hash_bytes += count
            now = time.monotonic()
            if now - hash_updated < config['display']['refresh_interval']:
                return
            hash_updated = now
            message = (f'Проверка SHA-256 входов: прочитано {hash_bytes / 1024**3:.2f} GiB · '
                       f'FASTQ из кэша {fastq_cache.reused} · {Path(path).name}')
            atomic_json(out / '.tb-lite/status.json', snapshot(tasks, config, budget, run_id, phase,
                        started, [message], recovery, host.read(out)))
            if meter:
                meter.sample(tasks)
        input_hash = input_signature(config, tasks, hash_progress, fastq_cache=fastq_cache)
        if fastq_cache.stamps:
            message = f'FASTQ: из кэша {fastq_cache.reused}, прочитано заново {fastq_cache.hashed}'
            events.append(message)
            logs.event('fastq_checksums', 'verified', message)

    from .scientific.batch_cache import BatchCache
    last_update = 0

    def save_status(display, force=False, maintenance=None):
        nonlocal last_update
        now = time.monotonic()
        interval = config['display']['refresh_interval']
        if maintenance:
            interval = max(0.5, interval)
        if not force and now - last_update < interval:
            return
        data = snapshot(tasks, config, budget, run_id, phase, started, events, recovery, host.read(out))
        if maintenance:
            data['batch_operation'] = dict(maintenance)
        atomic_json(out / '.tb-lite/status.json', data)
        display.update(data, final=bool(force and not maintenance))
        last_update = time.monotonic()

    def maintenance_status(activity, changed):
        save_status(display, force=changed, maintenance=activity)

    batch_cache = BatchCache(config, tasks, batch_groups, state, out, environments, code, input_hash,
                             progress=maintenance_status, rehash_results=rehash_results)

    def event(task, message=''):
        events.append(f'{datetime.now().strftime("%H:%M:%S")} {task.key} {task.state} {message}')
        logs.event(task.key, task.state, message)
        state.event(run_id, task.key, task.state, message)
        state.save(task)

    # All samples share the adapter scripts. Verify the snapshot again before
    # scheduling, so an edit during a long recovery cannot silently mix versions.
    recovery_scripts = {}
    def recovery_script_hash(name):
        if name not in recovery_scripts:
            recovery_scripts[name] = script_digest(name)
        return recovery_scripts[name]

    with Display(config) as display:
        processed = dict.fromkeys(batch_groups, 0)
        for task in tasks.values():
            task.queued = started
            previous = state.previous(task.key)
            number = task.module.get('batch')
            if resume and number:
                batch_cache.restore(number)
                if previous and previous['status'] in GOOD and number not in batch_cache.confirmed:
                    batch_cache.progress.step(number, 'resume_tasks', processed[number], len(batch_groups[number]), task.key)
                processed[number] += 1
                if number in batch_cache.confirmed:
                    recovery['restored' if task.state in GOOD else 'unfinished'] += 1
                    event(task, 'Проверены контрольная точка батча и публикации')
                    continue
                if task.key in batch_cache.invalid:
                    recovery['invalid' if previous and previous['status'] in GOOD else 'unfinished'] += 1
                    state.save(task)
                    continue
            if resume and task.module.get('adapter') and all(tasks[k].state in TERMINAL for k in task.needs):
                join = task.module.get('join', False)
                missing = [tasks[k] for k in task.needs if tasks[k].state not in GOOD and not
                           (join is True or (isinstance(join, list) and k in join))]
                if missing and all(t.state == 'skipped' for t in missing):
                    task.state, task.reason = 'skipped', 'Штатный пропуск обязательного входа'
                elif missing and task.module.get('batch', config['pipeline']['resume_from']) < config['pipeline']['resume_from']:
                    task.state, task.reason = 'blocked', 'Разрешённый прежний сбой обязательного входа'
                elif not missing:
                    from .scientific.graph import skip_reason
                    reason = skip_reason(task, tasks, config)
                    if reason:
                        task.state, task.reason = 'skipped', reason
            if task.state in ('skipped', 'blocked'):
                event(task, task.reason)
                if recovery:
                    recovery['unfinished'] += 1
                continue
            join = task.module.get('join', False)
            if all(tasks[key].state in GOOD or (tasks[key].state in TERMINAL and
                   (join is True or (isinstance(join, list) and key in join))) for key in task.needs):
                task.fingerprint = fingerprint(task, config, tasks, environments[task.module['environment']], code, input_hash,
                                               script_hash=recovery_script_hash)
                if resume and restore(task, previous, checks=batch_cache.task_checks(task),
                                      result_cache=batch_cache.results if task.module.get('adapter') else None):
                    recovery['restored'] += 1
                    event(task, 'проверены результаты и зависимости')
                    continue
                if resume and task.module.get('adapter') and batches.restore_ignored(task, previous, config):
                    recovery['unfinished'] += 1
                    event(task, 'Сохранён подтверждённый сбой с политикой ignore; предыдущий батч не пересчитывается')
                    continue
            if recovery:
                recovery['invalid' if previous and previous['status'] in GOOD else 'unfinished'] += 1
            state.save(task)
        if any(script_digest(name) != checksum for name, checksum in recovery_scripts.items()):
            raise RuntimeError('Код задачи изменился при подготовке запуска; повторите запуск с --resume')
        if recovery is not None:
            recovery['result_files_reused'] = batch_cache.results.reused
            recovery['result_files_read'] = batch_cache.results.reads
            message = (f'Файлы задач: по атрибутам {batch_cache.results.reused}, '
                       f'прочитано для SHA-256 {batch_cache.results.reads}')
            logs.event('resume_results', 'verified', message)
        atomic_json(out / '.tb-lite/recovery.json', recovery)
        batches.validate_resume(batch_groups, config.get('pipeline', {}).get('resume_from', 1))
    batch_cache.progress.current = {}

    try:
        with Display(config) as display:
            save_status(display, True)
            while any(t.state not in TERMINAL for t in tasks.values()):
                for task in tasks.values():
                    if task.state != 'running':
                        continue
                    code_out = task.process.poll()
                    if code_out is None:
                        continue
                    task.log.close()
                    task.exit_code = code_out
                    task.finished = time.monotonic()
                    budget.release(task.cpus, task.memory)
                    task.state = 'failed'
                    usage_path = task.work / '.engine/usage.json'
                    if config['benchmark']['enabled'] and usage_path.is_file():
                        task.usage = json.loads(usage_path.read_text())
                    supervisor_failure = task.work / '.engine/supervisor-failure.json'
                    if supervisor_failure.exists():
                        raise RuntimeError(json.loads(supervisor_failure.read_text())['fatal'])
                    if task.cleanup_guard and task.cleanup_guard.exists():
                        raise RuntimeError(f'Не подтверждена очистка контейнера {task.container_name}')
                    if code_out == 0:
                        # Output absence is a task failure; I/O/publication errors are engine failures.
                        missing = [n for n in task.module['outputs'].values() if not (task.work / n).exists()]
                        if missing:
                            task.reason = f'Отсутствуют обязательные outputs: {missing}'
                        else:
                            checks = batch_cache.task_checks(task)
                            task.artifacts = publish(task, out, run_id, state, checks=checks)
                            if checks is not None and not batch_cache.results.remember(task.key, task.artifacts, checks):
                                raise RuntimeError(f'Файлы задачи изменились при публикации: {task.key}')
                            task.state = 'success'
                    elif code_out in task.module.get('skip_exit_codes', []):
                        task.state, task.reason = 'skipped', f'Штатный пропуск: exit {code_out}'
                    else:
                        task.reason = f'Программа завершилась с кодом {code_out}'
                    strategy = task.module['error_strategy']
                    strategy = config['errors']['strategy'] if strategy == 'inherit' else strategy
                    retries = task.module.get('max_retries', config['errors']['max_retries'])
                    state.attempt_end(run_id, task)
                    logs.tsv('timings.tsv', ('run', 'task', 'attempt', 'status', 'seconds', 'exit_code'),
                             (run_id, task.key, task.attempt, task.state, task.finished - task.started, code_out))
                    if task.state == 'failed':
                        logs.error(task, strategy, retries + 1 if strategy.startswith('retry') else 1)
                        event(task, task.reason)
                        if strategy.startswith('retry') and task.attempt <= retries:
                            task.state = 'retry'
                            task.queued = time.monotonic()
                            event(task, f'повтор {task.attempt + 1}/{retries + 1}')
                        elif strategy in ('terminate', 'retry', 'retry_terminate'):
                            raise TaskFailure(f'{task.key}: {task.reason}; попытки исчерпаны')
                    else:
                        event(task, task.reason)
                for number in batch_cache.complete():
                    message = f'Батч {number}: результаты проверены; промежуточный кэш очищен'
                    events.append(message)
                    logs.event(f'batch:{number}', 'cleaned', message)
                    state.event(run_id, f'batch:{number}', 'cleaned', message)
                free = shutil.disk_usage(out).free
                if free < config['storage']['min_free_disk']:
                    if phase != 'paused':
                        phase = 'paused'
                        logs.warning('Недостаточно места: новые задачи приостановлены; Ctrl+C сохраняет состояние')
                        events.append('⚠ Недостаточно места: очередь приостановлена')
                else:
                    phase = 'running'
                active_batch = batches.active(batch_groups)
                for task in tasks.values():
                    if task.state not in ('pending', 'retry'):
                        continue
                    if task.module.get('batch') and task.module['batch'] != active_batch:
                        continue
                    if task.module.get('batch_final') and active_batch is not None:
                        continue
                    waiting = [tasks[k] for k in task.module.get('wait_for', [])]
                    if any(t.state not in TERMINAL for t in waiting):
                        continue
                    dependencies = [tasks[key] for key in task.needs]
                    if not all(t.state in TERMINAL for t in dependencies):
                        continue
                    join = task.module.get('join', False)
                    blocked = [t.key for t in dependencies if t.state not in GOOD and not
                               (join is True or (isinstance(join, list) and t.key in join))]
                    if blocked:
                        expected = task.module.get('adapter') and all(t.state in GOOD | {'skipped'} for t in dependencies)
                        task.state, task.reason = ('skipped' if expected else 'blocked'), 'Нет обязательных входов: ' + ', '.join(blocked)
                        event(task, task.reason)
                        continue
                    if task.module.get('adapter'):
                        from .scientific.graph import skip_reason
                        reason = skip_reason(task, tasks, config)
                        if reason:
                            task.state, task.reason = 'skipped', reason
                            event(task, reason)
                            continue
                    budget.validate(task.cpus, task.memory, task.key)
                    if sum(t.state == 'running' and t.module['name'] == task.module['name'] for t in tasks.values()) >= task.module.get('max_forks', len(tasks)):
                        continue
                    if phase == 'paused' or not budget.fits(task.cpus, task.memory):
                        continue
                    task.fingerprint = fingerprint(task, config, tasks, environments[task.module['environment']], code, input_hash)
                    task.attempt += 1
                    task.usage = {}
                    task.started, task.finished = time.monotonic(), None
                    task.first_started = task.first_started or task.started
                    task.state = 'running'
                    budget.reserve(task.cpus, task.memory)
                    try:
                        executor.start(task, config, tasks, environments[task.module['environment']], run_work, logs.tasks, lock_fds)
                    except BaseException:
                        budget.release(task.cpus, task.memory)
                        task.state = 'failed'
                        raise
                    used_environments.add(task.module['environment'])
                    state.attempt_start(run_id, task)
                    event(task)
                if meter:
                    meter.sample(tasks)
                save_status(display)
                if any(t.state not in TERMINAL for t in tasks.values()):
                    time.sleep(0.03)
            batch_cache.complete()
            # Full final verification is independent of the batch-close policy.
            for index, task in enumerate(tasks.values()):
                if task.state in GOOD:
                    if batch_groups:
                        batch_cache.progress.step(None, 'final_verify', index, len(tasks), task.key)
                    if not batch_cache.valid(task):
                        raise RuntimeError(f'Нарушена целостность обязательных результатов {task.key}')
            batch_cache.progress.current = {}
            final_phase = 'failed' if any(t.state == 'failed' for t in tasks.values()) else 'success'
            phase = 'running'
            events.append('Финализация служебных файлов и публикаций')
            save_status(display, True)
            phase = final_phase
    except BaseException as exc:
        phase = 'interrupted' if isinstance(exc, KeyboardInterrupt) else 'failed'
        stopped = []
        cleanup_errors = []
        # Stop every worker before touching potentially broken/full log storage.
        for task in tasks.values():
            if task.state == 'running':
                try:
                    executor.stop(task)
                except BaseException as stop_error:
                    cleanup_errors.append(str(stop_error))
                finally:
                    budget.release(task.cpus, task.memory)
                    task.state, task.reason, task.finished = 'cancelled', str(exc), time.monotonic()
                    stopped.append(task)
        for task in stopped:
            try:
                usage_path = task.work / '.engine/usage.json' if task.work else None
                if meter and usage_path and usage_path.is_file():
                    task.usage = json.loads(usage_path.read_text())
                    task.usage['complete'] = False
                state.attempt_end(run_id, task)
                event(task, task.reason)
            except BaseException as write_error:
                cleanup_errors.append(str(write_error))
        try:
            logs.warning(f'{type(exc).__name__}: {exc}')
            if not isinstance(exc, (KeyboardInterrupt, TaskFailure)):
                logs.engine_error(f'{type(exc).__name__}: {exc}')
            atomic_json(out / '.tb-lite/status.json', snapshot(tasks, config, budget, run_id, phase, started, events, recovery, host.read(out)))
        except BaseException as write_error:
            cleanup_errors.append(str(write_error))
        for message in cleanup_errors:
            print(f'Ошибка сохранения/остановки: {message}', file=sys.stderr)
        if not isinstance(exc, (KeyboardInterrupt, TaskFailure)):
            raise
        print(str(exc) or 'Запуск прерван; используйте --resume', file=sys.stderr)
    finally:
        try:
            versions = {'tb-lite-engine': __version__}
            for task in tasks.values():
                if task.state in GOOD or task.module['environment'] in used_environments:
                    if task.module['environment'] in environments:
                        env = environments[task.module['environment']]
                        prefix = 'docker-image:' if env['profile'] == 'docker' else ('environment:' if registry_run else '')
                        key = prefix + task.module['environment']
                        versions[key] = ' '.join((env['version'].splitlines() or [''])[0].split())
                        versions.update(env.get('tools', {}))
                        if env.get('tbdb'):
                            versions['tbdb'] = env['tbdb']['commit']
            if config['workflow'] in ('demo', 'custom'):
                atomic_text(out / 'versions.txt', 'program\tversion\n' + ''.join(f'{k}\t{v}\n' for k, v in sorted(versions.items())))
            if config.get('workflow') not in ('demo', 'custom'):
                from .scientific.commands import runtime_versions
                version_pairs = set(versions.items()) | runtime_versions(tasks)
                if config['workflow'] in ('wgs', 'annotation'):
                    atomic_text(out / 'versions.txt', 'program\tversion\n' + ''.join(f'{k}\t{v}\n' for k, v in sorted(version_pairs)))
            publications = publication_manifest(tasks, out)
            if phase == 'success' and registry_run:
                publications = reconcile_publications(publications, out, run_id, state, config['workflow'])
            atomic_json(out / '.tb-lite/publications.json', dict(version=1, run=run_id, workflow=config['workflow'], phase=phase, files=publications))
            if phase == 'success' and not config['storage']['keep_temp']:
                cleanup(run_work)
            pending_cleanup = safe_path(out / '.tb-lite/cleanup')
            if phase == 'success' and pending_cleanup.exists() and any(pending_cleanup.iterdir()):
                raise RuntimeError('Не подтверждена очистка контейнеров; состояние сохранено для --resume')
            atomic_text(out / 'summary.txt', f'run={run_id}\nstatus={phase}\ntasks={len(tasks)}\n' +
                        ''.join(f'{s}={sum(t.state == s for t in tasks.values())}\n' for s in sorted(TERMINAL)))
            if phase == 'success' and registry_run:
                from report_registry import seal
                seal(registry_run, sorted(publications))
                atomic_json(out / '.tb-lite/last-success-publications.json', dict(version=1, run=run_id,
                            workflow=config['workflow'], phase=phase, files=publications))
        except BaseException as exc:
            phase = 'failed'
            logs.engine_error(f'Ошибка финализации: {exc}')
            raise
        finally:
            if meter:
                meter.finish_engine(tasks, state, run_id, phase)
            state.finish_run(run_id, phase)
            atomic_json(out / '.tb-lite/run.json', dict(id=run_id, pid=os.getpid(), version=__version__, phase=phase))
            data = snapshot(tasks, config, budget, run_id, phase, started, events, recovery, host.read(out))
            atomic_json(out / '.tb-lite/status.json', data)
            with Display(config) as final_display:
                final_display.update(data, final=True)
    return 0 if phase == 'success' else (130 if phase == 'interrupted' else 1)
