"""Verified whole-batch receipts and bounded, restartable private-data cleanup."""
import copy
import hashlib
import json
import os
import shutil
from collections import ChainMap
from functools import cache
from pathlib import Path

from ..batch_progress import BatchProgress
from ..executor import task_slug
from ..model import GOOD
from ..result_cache import ResultCache
from ..resume import fingerprint, script_digest
from ..storage import FileChecks, atomic_json, safe_path, sync_directory, matches_tree, valid_artifacts

# Small decisions/paths/counts are state needed by diagnostics and optional matrix.
# No reads, alignments or variant payloads live in these control outputs.
CONTROL = {'validate_raw', 'validate_trimmed', 'validate_final', 'gate', 'sra_layout', 'count'}


class BatchCache:
    def __init__(self, config, tasks, groups, state, out, environments, code, input_hash, progress=None, rehash_results=False):
        self.config, self.tasks, self.groups, self.state, self.out = config, tasks, groups, state, out
        self.environments, self.code, self.input_hash = environments, code, input_hash
        self.progress = BatchProgress(progress)
        self.results = ResultCache(state, out, rehash=rehash_results)
        self.observed = {}
        self.checked, self.confirmed, self.invalid = set(), set(), set()

    def checks(self, number):
        if number is None or self.config['storage']['keep_temp']:
            return None
        if number not in self.observed:
            self.observed[number] = FileChecks(self.progress.reading)
        return self.observed[number]

    def task_checks(self, task):
        if task.module.get('adapter'):
            return self.checks(task.module.get('batch')) or FileChecks(self.progress.reading)
        return None

    def signature(self, number, group, tasks):
        # The same adapter scripts occur in thousands of task fingerprints.
        script_hash = cache(script_digest)
        values = {}
        for index, task in enumerate(group):
            self.progress.step(number, 'signature', index, len(group), task.key)
            values[task.key] = fingerprint(task, self.config, tasks, self.environments[task.module['environment']],
                                           self.code, self.input_hash, script_hash=script_hash)
        return hashlib.sha256(json.dumps(values, sort_keys=True).encode()).hexdigest()

    def restore(self, number):
        if number in self.checked:
            return
        self.checked.add(number)
        receipt = self.state.batch_checkpoint(number)
        if receipt is None:
            return
        group = self.groups[number]
        keys = {t.key for t in group}
        valid = receipt.get('version') == 1 and set(receipt.get('tasks', {})) == keys
        candidates = {}
        if valid:
            for task in group:
                previous = receipt['tasks'][task.key]
                candidate = copy.copy(task)
                candidate.fingerprint = previous['fingerprint']
                candidate.artifacts = previous['artifacts']
                candidate.state = previous['status']
                candidate.reason = previous['reason']
                candidates[task.key] = candidate
            view = ChainMap(candidates, self.tasks)
            external = {key for t in group for key in t.needs if key not in keys}
            valid = all(self.tasks[key].state in GOOD for key in external)
            valid = valid and self.signature(number, group, view) == receipt['signature']
            if valid:
                valid = self.verify(number, candidates.values(), allow_pruned=True)
        if not valid:
            # Private files are gone. Never restore only the early/control tasks
            # of an invalid completed batch and leave consumers with stale paths.
            self.invalid.update(keys)
            self.state.forget_batch_checkpoint(number, keys)
            self.observed.pop(number, None)
            self.progress.current = {}
            return
        if not self.config['storage']['keep_temp']:
            self.clean(receipt, number)
        for task in group:
            candidate = candidates[task.key]
            task.fingerprint, task.artifacts, task.reason = candidate.fingerprint, candidate.artifacts, candidate.reason
            task.state = 'restored' if candidate.state in GOOD else 'skipped'
        self.confirmed.add(number)
        self.observed.pop(number, None)
        self.progress.current = {}

    def cleanup_plan(self, group, snapshots):
        paths = []
        for task in group:
            artifact = snapshots[task.key]['artifacts'].get('data')
            if artifact and task.module['adapter'] not in CONTROL:
                artifact['pruned'] = True
                paths.append(dict(path=artifact['path'], kind='data', key=task.key, files=artifact['files']))
        keys = [t.key for t in group]
        for offset in range(0, len(keys), 500):
            chunk = keys[offset:offset+500]
            marks = ','.join('?' for _ in chunk)
            for row in self.state.db.execute(f'SELECT DISTINCT run,key FROM attempts WHERE key IN ({marks})', chunk):
                paths.append(dict(path=str(self.out / '.tb-lite-work' / row['run'] / task_slug(row['key'])),
                                  kind='work', key=row['key']))
        return paths

    def clean(self, receipt, number):
        # Validate the entire deletion plan before deleting anything. Never glob
        # previous generations, results, shared references or another run's data.
        paths = []
        checks = self.checks(number)
        for index, entry in enumerate(receipt['cleanup']):
            self.progress.step(number, 'check_cleanup', index, len(receipt['cleanup']), entry['key'])
            path = safe_path(entry['path'])
            slug = task_slug(entry['key'])
            if entry['key'] not in receipt['tasks']:
                raise RuntimeError(f'Чужая задача в плане очистки: {path}')
            if entry['kind'] == 'data':
                if path.name != 'data' or path.parent.name != slug or path.parents[2] != self.out / '.tb-lite/cache':
                    raise RuntimeError(f'Отказ очистки чужого кэша: {path}')
                descriptor = receipt['tasks'][entry['key']]['artifacts']['data']
                if not descriptor.get('pruned') or descriptor['path'] != str(path) or descriptor['files'] != entry['files']:
                    raise RuntimeError(f'Кэш не подтверждён контрольной точкой: {path}')
                if path.exists() and (not path.is_dir() or not matches_tree(path, entry['files'], checks)):
                    raise RuntimeError(f'Кэш изменён после завершения батча, сохранён: {path}')
                deleting = safe_path(path.with_name('data.deleting'))
                marker = safe_path(path.with_name('data.cleanup.json'))
                if marker.exists() and json.loads(marker.read_text()) != entry:
                    raise RuntimeError(f'Не подтверждён маркер очистки: {marker}')
                if deleting.exists():
                    if not deleting.is_dir() or not marker.is_file() or path.exists():
                        raise RuntimeError(f'Не подтверждена незавершённая очистка: {deleting}')
                    # A crash during rmtree leaves a subset, never new content.
                    if not matches_tree(deleting, entry['files'], checks, partial=True):
                        raise RuntimeError(f'Изменены данные незавершённой очистки: {deleting}')
                if path.exists() or deleting.exists() or marker.exists():
                    paths.append((path, deleting, marker, entry))
            elif entry['kind'] == 'work':
                if path.name != slug or path.parents[1] != self.out / '.tb-lite-work':
                    raise RuntimeError(f'Отказ очистки чужой рабочей папки: {path}')
                if path.exists() and not safe_path(path.parent / '.owned').is_file():
                    raise RuntimeError(f'Нет маркера владельца рабочей папки: {path}')
                if path.exists():
                    paths.append((path, None, None, entry))
            else:
                raise RuntimeError(f'Неизвестный тип очистки: {entry}')
        for index, (path, deleting, marker, entry) in enumerate(paths):
            self.progress.step(number, 'clean', index, len(paths), entry['key'])
            if deleting is not None:
                if path.exists():
                    atomic_json(marker, entry)
                    os.replace(path, deleting)
                    sync_directory(path.parent)
                if deleting.exists():
                    shutil.rmtree(deleting)
                marker.unlink(missing_ok=True)
            else:
                shutil.rmtree(path)
            sync_directory(path.parent)

    def verify(self, number, group, *, allow_pruned=False):
        checks = self.checks(number)
        for index, task in enumerate(group):
            self.progress.step(number, 'restore' if allow_pruned else 'verify', index, len(group), task.key)
            if task.state == 'skipped':
                continue
            if task.state not in GOOD:
                return False
            if allow_pruned:
                verifier = checks or FileChecks(self.progress.reading)
                if not self.results.valid(task.key, task.artifacts, verifier, allow_pruned=True):
                    return False
            elif not valid_artifacts(task.artifacts, checks=checks):
                return False
        return True

    def complete(self, numbers=None):
        completed = []
        if self.config['storage']['keep_temp']:
            return completed
        for number in sorted(self.groups if numbers is None else numbers):
            group = self.groups[number]
            if number in self.confirmed or not all(t.state in GOOD | {'skipped'} for t in group):
                continue
            if self.config['storage']['batch_verify'] == 'full':
                self.observed.pop(number, None)
            if not self.verify(number, group):
                raise RuntimeError(f'Не подтверждены результаты батча {number}; кэш сохранён')
            signature = self.signature(number, group, self.tasks)
            self.progress.step(number, 'checkpoint', 0, 1)
            snapshots = {t.key: dict(fingerprint=t.fingerprint, status=t.state, reason=t.reason,
                                    artifacts=copy.deepcopy(t.artifacts)) for t in group}
            receipt = dict(version=1, signature=signature, tasks=snapshots,
                           cleanup=self.cleanup_plan(group, snapshots))
            self.state.save_batch_checkpoint(number, receipt)
            for task in group:
                task.artifacts = snapshots[task.key]['artifacts']
            self.clean(receipt, number)
            self.confirmed.add(number)
            self.observed.pop(number, None)
            self.progress.current = {}
            completed.append(number)
        return completed

    def valid(self, task, *, reuse=False):
        if reuse:
            return self.results.valid(task.key, task.artifacts, FileChecks(self.progress.reading),
                                      allow_pruned=task.module.get('batch') in self.confirmed)
        # A fresh verifier reads durable outputs again at finalization.
        checks = FileChecks(self.progress.reading) if self.progress.current else None
        return valid_artifacts(task.artifacts, allow_pruned=task.module.get('batch') in self.confirmed, checks=checks)
