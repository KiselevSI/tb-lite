"""Verified whole-batch receipts and bounded, restartable private-data cleanup."""
import copy
import hashlib
import json
import os
import shutil
from collections import ChainMap
from pathlib import Path

from ..executor import task_slug
from ..model import GOOD
from ..resume import fingerprint
from ..storage import atomic_json, safe_path, sync_directory, tree_files, valid_artifacts

# Small decisions/paths/counts are state needed by diagnostics and optional matrix.
# No reads, alignments or variant payloads live in these control outputs.
CONTROL = {'validate_raw', 'validate_trimmed', 'validate_final', 'gate', 'sra_layout', 'count'}


class BatchCache:
    def __init__(self, config, tasks, groups, state, out, environments, code, input_hash):
        self.config, self.tasks, self.groups, self.state, self.out = config, tasks, groups, state, out
        self.environments, self.code, self.input_hash = environments, code, input_hash
        self.checked, self.confirmed, self.invalid = set(), set(), set()

    def signature(self, group, tasks):
        values = {t.key: fingerprint(t, self.config, tasks, self.environments[t.module['environment']],
                                     self.code, self.input_hash) for t in group}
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
            valid = valid and self.signature(group, view) == receipt['signature']
            valid = valid and all(t.state in GOOD | {'skipped'} and
                (t.state == 'skipped' or valid_artifacts(t.artifacts, allow_pruned=True)) for t in candidates.values())
        if not valid:
            # Private files are gone. Never restore only the early/control tasks
            # of an invalid completed batch and leave consumers with stale paths.
            self.invalid.update(keys)
            self.state.forget_batch_checkpoint(number, keys)
            return
        if not self.config['storage']['keep_temp']:
            self.clean(receipt)
        for task in group:
            candidate = candidates[task.key]
            task.fingerprint, task.artifacts, task.reason = candidate.fingerprint, candidate.artifacts, candidate.reason
            task.state = 'restored' if candidate.state in GOOD else 'skipped'
        self.confirmed.add(number)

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

    def clean(self, receipt):
        # Validate the entire deletion plan before deleting anything. Never glob
        # previous generations, results, shared references or another run's data.
        paths = []
        for entry in receipt['cleanup']:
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
                if path.exists() and tree_files(path) != entry['files']:
                    raise RuntimeError(f'Кэш изменён после завершения батча, сохранён: {path}')
                deleting = safe_path(path.with_name('data.deleting'))
                marker = safe_path(path.with_name('data.cleanup.json'))
                if marker.exists() and json.loads(marker.read_text()) != entry:
                    raise RuntimeError(f'Не подтверждён маркер очистки: {marker}')
                if deleting.exists():
                    if not marker.is_file() or path.exists():
                        raise RuntimeError(f'Не подтверждена незавершённая очистка: {deleting}')
                    # A crash during rmtree leaves a subset, never new content.
                    if any(entry['files'].get(k) != v for k, v in tree_files(deleting).items()):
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
        for path, deleting, marker, entry in paths:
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

    def complete(self):
        completed = []
        if self.config['storage']['keep_temp']:
            return completed
        for number, group in sorted(self.groups.items()):
            if number in self.confirmed or not all(t.state in GOOD | {'skipped'} for t in group):
                continue
            if any(t.state in GOOD and not valid_artifacts(t.artifacts) for t in group):
                raise RuntimeError(f'Не подтверждены результаты батча {number}; кэш сохранён')
            snapshots = {t.key: dict(fingerprint=t.fingerprint, status=t.state, reason=t.reason,
                                    artifacts=copy.deepcopy(t.artifacts)) for t in group}
            receipt = dict(version=1, signature=self.signature(group, self.tasks), tasks=snapshots,
                           cleanup=self.cleanup_plan(group, snapshots))
            self.state.save_batch_checkpoint(number, receipt)
            for task in group:
                task.artifacts = snapshots[task.key]['artifacts']
            self.clean(receipt)
            self.confirmed.add(number)
            completed.append(number)
        return completed

    def valid(self, task):
        return valid_artifacts(task.artifacts, allow_pruned=task.module.get('batch') in self.confirmed)
