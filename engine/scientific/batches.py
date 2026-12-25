"""Persist batch membership; execution remains one DAG and one publication owner."""
import json
from collections import defaultdict
from pathlib import Path

from ..model import GOOD, TERMINAL
from ..storage import atomic_json, digest, safe_path


def prepare(config, tasks, out, resume):
    groups = defaultdict(list)
    for task in tasks.values():
        if task.module.get('batch'):
            groups[task.module['batch']].append(task)
    marker = safe_path(out / '.tb-lite/batches.json')
    if not groups:
        if marker.exists():
            raise ValueError('batch-size изменён; для запуска без батчей нужен другой outdir')
        return groups
    records = [dict(batch=task.module['batch'], **task.item) for task in tasks.values()
               if task.module['adapter'] == 'validate_raw']
    expected = dict(version=1, input=config['input'], input_sha256=digest(config['input']),
                    input_mode=config['pipeline']['input_mode'], batch_size=config['pipeline']['batch_size'], records=records)
    if marker.exists():
        previous = json.loads(marker.read_text())
        if previous.get('version') == 2:
            expected.pop('records')
            expected.update(version=2, samples=len(records))
            if 'input_base' in previous:
                expected['input_base'] = str(Path.cwd())
        if previous != expected:
            raise ValueError('Состав/порядок входа или batch-size изменён; для нового batch plan нужен другой outdir')
    elif resume:
        raise ValueError('Отсутствует сохранённый batch plan; нельзя пропускать или переопределять батчи')
    else:
        atomic_json(marker, expected)
    return groups


def validate_resume(groups, first):
    for number, tasks in sorted(groups.items()):
        if number >= first:
            break
        invalid = [task.key for task in tasks if task.state not in GOOD | {'skipped', 'failed', 'blocked'}]
        if invalid:
            raise ValueError(f'Батч {number} не подтверждён для resume-from {first}: {invalid[0]}; используйте --resume-from 1')


def active(groups):
    for number, tasks in sorted(groups.items()):
        if any(task.state not in TERMINAL for task in tasks):
            return number
    return None


def restore_ignored(task, previous, config):
    """Explicit resume-from may retain a verified, policy-allowed earlier failure."""
    strategy = task.module['error_strategy']
    if strategy == 'inherit':
        strategy = config['errors']['strategy']
    if (task.module.get('batch', config['pipeline']['resume_from']) < config['pipeline']['resume_from']
            and strategy in ('ignore', 'retry_ignore') and previous and previous['status'] == 'failed'
            and previous['fingerprint'] == task.fingerprint):
        task.state, task.reason = 'failed', previous['reason']
        return True
    return False
