"""Generic two-level progress, bounded snapshots and passive read-only observation."""
from __future__ import annotations

import json
import os
import select
import shutil
import sys
import termios
import textwrap
import time
import tty
from collections import Counter
from contextlib import contextmanager
from pathlib import Path

from rich.console import Console
from rich.live import Live
from rich.text import Text

from .model import GOOD, TERMINAL

SYMBOLS = {'success': '✓', 'restored': '♻', 'failed': '✗', 'skipped': '⊘', 'blocked': '⊘',
           'cancelled': '⊘', 'running': '▶', 'pending': '·', 'retry': '↻'}


def number(value):
    return f'{value:,}'.replace(',', ' ')


def counts(states):
    counter = Counter(states)
    return dict(total=sum(counter.values()), done=sum(counter[s] for s in TERMINAL),
                success=sum(counter[s] for s in GOOD), failed=counter['failed'], skipped=counter['skipped'],
                blocked=counter['blocked'], cancelled=counter['cancelled'], restored=counter['restored'],
                running=counter['running'], retry=counter['retry'])


def completion(c):
    done, total = c['done'], c.get('total')
    label = f'Завершено {number(done)}'
    if total is not None:
        percent = 100 * done / total if total else 100
        label += f'/{number(total)} ({percent:.0f} %)'
    label += f' · Успешно {number(c["success"])} · Ошибок {number(c["failed"])}'
    for key, title in (('skipped', 'Пропущено'), ('blocked', 'Нет входов'), ('cancelled', 'Прервано'), ('restored', 'Восстановлено')):
        if c.get(key):
            label += f' · {title} {number(c[key])}'
    return label


def combine(states):
    if not all(s in TERMINAL for s in states):
        return 'retry' if 'retry' in states else ('running' if 'running' in states else 'pending')
    for state in ('failed', 'blocked', 'cancelled', 'skipped'):
        if state in states:
            return state
    return 'restored' if all(s == 'restored' for s in states) else 'success'


def snapshot(tasks, config, budget, run, phase, started, events, recovery, actual=None):
    groups, records = {}, {}
    batches = {}
    for task in tasks.values():
        if task.module.get('batch'):
            batches.setdefault(task.module['batch'], []).append(task.state)
        group = groups.setdefault(task.module['group'], {'items': {}, 'programs': {}})
        # A successful single-end sample is not a rejected sample merely because
        # ISMapper is inapplicable. Its program/task counters still show the skip.
        sample_state = ('success' if task.state == 'skipped' and task.module.get('paired_only')
                        and task.reason == 'ISMapper применяется только к paired-end' else task.state)
        group['items'].setdefault(task.item['id'], []).append(sample_state)
        program = group['programs'].setdefault(task.module['name'], {'label': task.module['label'], 'states': [], 'start': None, 'end': 0})
        program['states'].append(task.state)
        if task.started:
            start = task.first_started or task.started
            program['start'] = min(program['start'], start) if program['start'] else start
            program['end'] = max(program['end'], task.finished or time.monotonic())
        if task.module.get('scope', 'item') == 'item':
            records.setdefault(task.item['id'], []).append(sample_state)
    rows = []
    for name, group in groups.items():
        states = [combine(s) for s in group['items'].values()]
        rows.append(dict(label=name, counts=counts(states), state=combine(states), programs=[
            dict(name=key, label=p['label'], counts=counts(p['states']), state=combine(p['states']), elapsed=p['end'] - p['start'] if p['start'] else 0)
            for key, p in group['programs'].items()]))
    return dict(version=1, run=run, phase=phase, updated=time.time(), elapsed=time.monotonic() - started,
                profile=config['profile'], machine_profile=config['machine_profile'],
                resources=vars(budget), actual=actual or {}, benchmark=config['benchmark']['enabled'],
                resume=recovery is not None, recovery=recovery, groups=rows,
                batches=dict(total=len(batches), done=sum(all(state in TERMINAL for state in states) for states in batches.values()),
                             active=next((number for number, states in sorted(batches.items()) if any(state not in TERMINAL for state in states)), None)),
                records=counts([combine(s) for s in records.values()]), tasks=counts([t.state for t in tasks.values()]),
                events=list(events)[-5:], benchmark_path=f"benchmark/{run}/benchmark.html" if config['benchmark']['enabled'] else None)


def duration(seconds):
    hours, seconds = divmod(int(seconds), 3600)
    return f'{hours:02}:{seconds // 60:02}:{seconds % 60:02}'


def render(data, width=100, mode='auto', keyboard=False, observer=False, view=None):
    width = max(16, width)
    r, actual = data['resources'], data['actual']
    gb = lambda v: '—' if v is None else f'{v / 1024**3:.2f} GB'
    cpu = '—' if actual.get('cpu_percent') is None else f'{actual["cpu_percent"]:.1f}%'
    content = [f"Profile {data['profile']} · Машина {data['machine_profile']} · Elapsed {duration(data['elapsed'])}",
               f"Резерв CPU {r['cpus']}/{r['max_cpus']} · Running {r['jobs']}/{r['max_jobs'] or '∞'}",
               f"Резерв RAM {gb(r['memory'])}/{gb(r['max_memory'])} · Free disk {gb(actual.get('disk_free'))}",
               f"Фактически на хосте: CPU {cpu} · RAM {gb(actual.get('host_ram'))}",
               f"Benchmark {'ON' if data['benchmark'] else 'OFF'} · Resume {'ON' if data['resume'] else 'OFF'} · {data['phase']}",
               '', f"Samples {number(data['records']['total'])} · {completion(data['records'])}",
               f"Штатно пропущено {data['records']['skipped']} · Errors {data['records']['failed']} · Восстановлено {data['records']['restored']}",
               f"Tasks: {completion(data['tasks'])}", '─' * (width - 4)]
    recovery = data.get('recovery')
    if data.get('batches', {}).get('total'):
        batch = data['batches']
        content += [f"Батчи {batch['done']}/{batch['total']} · текущий {batch['active'] or '—'}", '']
    if recovery:
        content += ['Resume', f"  Всего задач {recovery['total']} · Восстановлено {recovery['restored']}",
                    f"  Требуют проверки {recovery['invalid']} · Незавершённые {recovery['unfinished']}", '']
    for group in data['groups']:
        c = group['counts']
        fraction = c['done'] / c['total'] if c['total'] else 1
        bar = '█' * int(fraction * 12) + '░' * (12 - int(fraction * 12))
        content.append(f"{SYMBOLS[group['state']]} {group['label']} {bar} {completion(c)}")
        if mode == 'detailed' or (mode == 'auto' and (c['running'] or c['retry'] or c['failed'])):
            for i, program in enumerate(group['programs']):
                branch = '└─' if i == len(group['programs']) - 1 else '├─'
                content.append(f"  {branch} {SYMBOLS[program['state']]} {program['label']} · {duration(program['elapsed'])} · {completion(program['counts'])}")
    content += ['─' * (width - 4), 'Последние события', *data['events']]
    if view == 'errors':
        content += ['Ошибки: logs/errors.tsv и logs/error.log (полный вывод — logs/tasks/)']
    if view == 'benchmark':
        content += [f"Benchmark: {data['benchmark_path']}" if data['benchmark'] else 'Benchmark выключен; просмотр не включает сбор.']
    if keyboard:
        content += ['─' * (width - 4), '[D] Детализация  [E] Ошибки' + ('  [B] Benchmark' if data['benchmark'] else ''),
                    '[Q] Закрыть наблюдатель; работа продолжается' if observer else '[Q] Скрыть панель; работа продолжается. Ctrl+C — остановка']
    lines = []
    for line in content:
        lines.extend(textwrap.wrap(line, width=width - 4, replace_whitespace=False, drop_whitespace=True) or [''])
    return '\n'.join(['╭' + ' TB-Lite '.center(width - 2, '─') + '╮',
                      *['│ ' + line.ljust(width - 4) + ' │' for line in lines], '╰' + '─' * (width - 2) + '╯'])


class HostMetrics:
    def __init__(self):
        self.previous = None

    def read(self, out):
        values = {'disk_free': shutil.disk_usage(out).free}
        try:
            fields = list(map(int, Path('/proc/stat').read_text().splitlines()[0].split()[1:9]))
            total, idle = sum(fields), fields[3] + fields[4]
            if self.previous and total > self.previous[0]:
                values['cpu_percent'] = 100 * (1 - (idle - self.previous[1]) / (total - self.previous[0]))
            self.previous = total, idle
            memory = {line.split(':')[0]: int(line.split()[1]) * 1024 for line in Path('/proc/meminfo').read_text().splitlines()}
            values['host_ram'] = memory['MemTotal'] - memory['MemAvailable']
        except (OSError, ValueError, KeyError, IndexError):
            pass
        return values


@contextmanager
def keyboard(enabled):
    saved = None
    if enabled and sys.stdin.isatty():
        saved = termios.tcgetattr(sys.stdin)
        tty.setcbreak(sys.stdin.fileno())
    try:
        yield saved is not None
    finally:
        if saved:
            termios.tcsetattr(sys.stdin, termios.TCSADRAIN, saved)


class Display:
    def __init__(self, config, observer=False):
        self.mode = config['display']['mode']
        self.enabled = config['display']['enabled']
        self.observer = observer
        self.console = Console(stderr=not observer, no_color=not config['display']['colors'] or 'NO_COLOR' in os.environ)
        self.interactive = self.enabled and self.console.is_terminal and os.environ.get('TERM') != 'dumb'
        self.live = None
        self.key_enabled = False
        self.view = None
        self.previous = None

    def __enter__(self):
        self.keys = keyboard(self.interactive)
        self.key_enabled = self.keys.__enter__()
        if self.interactive:
            self.live = Live(console=self.console, auto_refresh=False, vertical_overflow='visible')
            self.live.start()
        return self

    def __exit__(self, *exc):
        if self.live:
            self.live.stop()
        self.keys.__exit__(*exc)

    def update(self, data, final=False):
        if self.key_enabled and select.select([sys.stdin], [], [], 0)[0]:
            key = sys.stdin.read(1).lower()
            if key == 'q':
                if self.observer:
                    return False
                self.enabled = False
                if self.live:
                    self.live.stop()
                    self.live = None
            elif key == 'd':
                self.mode = 'compact' if self.mode == 'detailed' else 'detailed'
            elif key == 'e':
                self.view = 'errors'
            elif key == 'b' and data['benchmark']:
                self.view = 'benchmark'
        if not self.enabled:
            return True
        text = render(data, self.console.width, self.mode, self.key_enabled, self.observer, self.view)
        if self.live:
            self.live.update(Text(text), refresh=True)
        else:
            key = (data['phase'], data['tasks'], data['events'])
            if final or key != self.previous:
                self.console.print(Text(text))
                self.previous = key
        return True


def watch(out, config, follow=False):
    path = Path(out) / '.tb-lite/status.json'
    previous = None
    with Display(config, observer=True) as display:
        while True:
            data = json.loads(path.read_text())
            if data.get('version') != 1:
                raise ValueError('Неизвестный формат снимка состояния')
            if follow and data['phase'] in ('running', 'paused') and time.time() - data['updated'] > 90:
                raise RuntimeError('Статус не обновлялся 90 с; состояние неизвестно. Наблюдатель не останавливает запуск.')
            if data != previous or display.interactive:
                if not display.update(data, final=not follow):
                    return 0
                previous = data
            if not follow or data['phase'] not in ('running', 'paused'):
                return 0 if data['phase'] == 'success' or not follow else 1
            time.sleep(0.5)
