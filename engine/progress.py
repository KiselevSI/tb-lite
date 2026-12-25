"""Generic two-level progress, bounded snapshots and passive read-only observation."""
from __future__ import annotations

import codecs
import json
import os
import re
import shutil
import sys
import termios
import time
import tty
from collections import Counter
from contextlib import contextmanager
from pathlib import Path

from rich.console import Console
from rich.cells import cell_len
from rich.live import Live
from rich.text import Text

from .model import GOOD, TERMINAL

SYMBOLS = {'success': '✓', 'restored': '♻', 'failed': '✗', 'skipped': '⊘', 'blocked': '⊘',
           'cancelled': '⊘', 'running': '▶', 'pending': '·', 'retry': '↻'}
STYLES = {'success': 'green', 'restored': 'blue', 'failed': 'bold red', 'skipped': 'yellow',
          'blocked': 'yellow', 'cancelled': 'yellow', 'running': 'bold cyan',
          'pending': 'dim', 'retry': 'yellow', 'paused': 'yellow', 'interrupted': 'yellow'}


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


def task_summary(tasks):
    groups, records = {}, {}
    batches = {}
    for task in tasks.values():
        if task.module.get('batch'):
            batches.setdefault(task.module['batch'], []).append(task.state)
        group = groups.setdefault(task.module['group'], {'items': {}, 'cohorts': {}, 'programs': {}})
        # A successful single-end sample is not a rejected sample merely because
        # ISMapper is inapplicable. Its program/task counters still show the skip.
        sample_state = ('success' if task.state == 'skipped' and task.module.get('paired_only')
                        and task.reason == 'ISMapper применяется только к paired-end' else task.state)
        item_scope = task.module.get('scope', 'item') == 'item'
        members = group['items'] if item_scope else group['cohorts']
        members.setdefault(task.item['id'], []).append(sample_state)
        program = group['programs'].setdefault(task.module['name'], {'label': task.module['label'], 'states': [], 'start': None, 'end': 0})
        program['states'].append(task.state)
        if task.started:
            start = task.first_started or task.started
            program['start'] = min(program['start'], start) if program['start'] else start
            program['end'] = max(program['end'], task.finished or time.monotonic())
        if item_scope:
            records.setdefault(task.item['id'], []).append(sample_state)
    rows = []
    for name, group in groups.items():
        samples = [combine(s) for s in group['items'].values()]
        shared = [combine(s) for s in group['cohorts'].values()]
        rows.append(dict(label=name, counts=counts(samples or shared), state=combine(samples + shared), programs=[
            dict(name=key, label=p['label'], counts=counts(p['states']), state=combine(p['states']), elapsed=p['end'] - p['start'] if p['start'] else 0,
                 first=p['start'], last=p['end'])
            for key, p in group['programs'].items()]))
    return dict(groups=rows, batches=dict(total=len(batches),
                done=sum(all(state in TERMINAL for state in states) for states in batches.values()),
                active=next((n for n, states in sorted(batches.items()) if any(s not in TERMINAL for s in states)), None)),
                records=counts([combine(s) for s in records.values()]), tasks=counts([t.state for t in tasks.values()]))


def snapshot(tasks, config, budget, run, phase, started, events, recovery, actual=None):
    data = tasks.summary() if hasattr(tasks, 'summary') else task_summary(tasks)
    for group in data['groups']:
        for program in group['programs']:
            program.pop('first', None)
            program.pop('last', None)
    data.update(version=1, run=run, phase=phase, updated=time.time(), elapsed=time.monotonic() - started,
                profile=config['profile'], machine_profile=config['machine_profile'],
                resources=vars(budget), actual=actual or {}, benchmark=config['benchmark']['enabled'],
                resume=recovery is not None, recovery=recovery, events=list(events)[-5:],
                benchmark_path=f"benchmark/{run}/benchmark.html" if config['benchmark']['enabled'] else None)
    return data


def duration(seconds):
    hours, seconds = divmod(int(seconds), 3600)
    return f'{hours:02}:{seconds // 60:02}:{seconds % 60:02}'


def fitted(value, width, style='', right=False):
    """Size by terminal cells, including wide Unicode and styled text."""
    text = value.copy() if isinstance(value, Text) else Text(str(value), style=style)
    text.truncate(max(0, width), overflow='ellipsis')
    text.align('right' if right else 'left', max(0, width))
    return text


def progress_rows(data, mode, width):
    rows, all_rows = [], []
    for group in data['groups']:
        rows.append((group, '', None))
        all_rows.append((group, '', None))
        programs = [(program, '  └─ ' if i == len(group['programs']) - 1 else '  ├─ ', program['elapsed'])
                    for i, program in enumerate(group['programs'])]
        all_rows.extend(programs)
        c = group['counts']
        if mode == 'detailed' or (mode == 'auto' and (group['state'] in ('running', 'retry') or c['running'] or c['retry'] or
                                                    any(p['counts']['failed'] for p in group['programs']))):
            rows.extend(programs)
    labels = [prefix + SYMBOLS[row['state']] + ' ' + row['label'] for row, prefix, _ in rows]
    all_labels = [prefix + SYMBOLS[row['state']] + ' ' + row['label'] for row, prefix, _ in all_rows]
    digits = max([len(number(row['counts']['total'])) for row, _, _ in all_rows if row['counts']['total'] is not None] + [1])
    columns = [('bar', '', 12 if width >= 76 else 6), ('done', 'Готово', max(6, digits * 2 + 1)), ('percent', '%', 4)]
    for key, title, size in [('elapsed', 'Время', 8), ('success', 'Успех', max(5, digits)),
                             ('failed', 'Ошиб.', max(5, digits)), ('skipped', 'Проп.', max(5, digits)),
                             ('blocked', 'Входы', max(5, digits)), ('cancelled', 'Прерв.', max(6, digits)),
                             ('restored', 'Кэш', max(3, digits))]:
        if sum(col[2] + 1 for col in columns) + size + 1 + 16 <= width:
            columns.append((key, title, size))
    name_width = min(max([cell_len(label) for label in all_labels] + [16]), 38,
                     max(1, width - sum(col[2] + 1 for col in columns)))
    header = fitted('Этап / программа', name_width, 'bold')
    for _, title, size in columns:
        header.append(' ')
        header.append(fitted(title, size, 'bold', right=True))
    output = []
    for (row, _, elapsed), label in zip(rows, labels):
        c, state = row['counts'], row['state']
        # A failed program must remain visible even while its group is incomplete.
        if row.get('programs') and any(p['counts']['failed'] for p in row['programs']):
            state = 'failed'
            label = SYMBOLS[state] + label[1:]
        style = STYLES[state]
        line = fitted(label, name_width, style)
        fraction = c['done'] / c['total'] if c['total'] else (None if c['total'] is None else 1)
        for key, _, size in columns:
            line.append(' ')
            if key == 'bar':
                filled = int((fraction or 0) * size)
                cell = Text('█' * filled, style=style) + Text('░' * (size - filled), style='dim')
            else:
                value = (f"{number(c['done'])}/{number(c['total']) if c['total'] is not None else '?'}" if key == 'done' else
                         (f'{fraction:.0%}' if fraction is not None else '—') if key == 'percent' else
                         duration(elapsed) if key == 'elapsed' and elapsed is not None else
                         '—' if key == 'elapsed' else number(c[key]))
                cell_style = ('red' if key == 'failed' and c[key] else
                              'green' if key == 'success' and c[key] else style)
                cell = fitted(value, size, cell_style, right=True)
            line.append(cell)
        output.append(fitted(line, width))
    return fitted(header, width), output


BATCH_PHASES = {
    'verify': 'проверка результатов', 'signature': 'проверка подписей задач',
    'checkpoint': 'запись контрольной точки', 'check_cleanup': 'проверка каталогов для очистки',
    'clean': 'очистка каталогов', 'restore': 'проверка сохранённых результатов',
    'resume_tasks': 'восстановление задач', 'final_verify': 'Проверка итоговых результатов',
}


def batch_operation_line(op):
    label = BATCH_PHASES.get(op['phase'], op['phase'])
    line = f"Батч {op['number']} · {label}" if op['number'] is not None else label
    if op['phase'] != 'checkpoint':
        line += f" · {number(op['done'])}/{number(op['total'])}"
    if op['bytes_read']:
        mib = op['bytes_read'] / 1024**2
        seconds = op.get('seconds', 0)
        line += f" · SHA-256 {mib / 1024:.2f} GiB"
        if seconds > 0:
            line += f" · {mib / seconds:.0f} MiB/s"
    if op['item']:
        line += f" · {op['item']}"
    return line


def render_panel(data, width=100, mode='auto', keyboard=False, observer=False, view=None, height=None, page=0):
    width = max(1, width)
    if width < 8 or (height is not None and height < 2):
        return fitted('TB-Lite', width, 'cyan')
    inner = width - 4
    r, actual = data['resources'], data['actual']
    gb = lambda v: '—' if v is None else f'{v / 1024**3:.2f} GB'
    cpu = '—' if actual.get('cpu_percent') is None else f'{actual["cpu_percent"]:.1f}%'
    content = [f"Profile {data['profile']} · Машина {data['machine_profile']} · Elapsed {duration(data['elapsed'])}",
               f"Резерв CPU {r['cpus']}/{r['max_cpus']} · Running {r['jobs']}/{r['max_jobs'] or '∞'}",
               f"Резерв RAM {gb(r['memory'])}/{gb(r['max_memory'])} · Free disk {gb(actual.get('disk_free'))}",
               f"Фактически на хосте: CPU {cpu} · RAM {gb(actual.get('host_ram'))}",
               f"Benchmark {'ON' if data['benchmark'] else 'OFF'} · Resume {'ON' if data['resume'] else 'OFF'} · {data['phase']}",
               f"Samples {number(data['records']['total'])} · {completion(data['records'])}",
               f"Tasks: {completion(data['tasks'])}"]
    if 'conda' in data:
        env = data['conda']
        content.insert(1, f"Conda · готово {env['ready']} · из кэша {env['reused']} · создано {env['created']}")
    if data.get('cache'):
        c = data['cache']
        content.insert(2, f"FASTQ · по атрибутам {c.get('fastq_stat', 0)} · SHA из кэша {c.get('fastq_reused', 0)}"
                          f" · перечитано {c.get('fastq_read', 0)}")
        content.insert(3, f"Выходы задач · по атрибутам {c.get('result_stat', 0) + c.get('result_reused', 0)}"
                          f" · перечитано {c.get('result_read', 0)} ({c.get('result_bytes', 0) / 1024**3:.2f} GiB)")
    recovery = data.get('recovery')
    if data.get('batches', {}).get('total'):
        batch = data['batches']
        operation = data.get('batch_operation')
        if operation:
            content.insert(1, batch_operation_line(operation))
        else:
            content += [f"Батчи {batch['done']}/{batch['total']} · текущий {batch['active'] or '—'}"]
    if recovery:
        content += [f"Resume: {recovery['restored']}/{recovery['total']} восстановлено · "
                    f"Проверить {recovery['invalid']} · Незавершённые {recovery['unfinished']}"]
    header = [fitted(line, inner, STYLES.get(data['phase'], '') if line.startswith('Benchmark ') else '') for line in content]
    table_header, rows = progress_rows(data, mode, inner)
    footer = []
    event_limit = 3 if height is None or height >= 35 else 1
    for event in data['events'][-event_limit:]:
        event_style = next((STYLES[state] for state in ('failed', 'cancelled', 'retry', 'success', 'running')
                            if f' {state}' in event), 'dim')
        footer.append(fitted(event, inner, event_style))
    if view == 'errors':
        footer += [fitted(f"ОШИБКИ · задач с ошибкой: {data['tasks']['failed']} · [E] закрыть", inner, 'bold red'),
                   fitted('logs/errors.tsv · logs/error.log · logs/tasks/', inner, 'red')]
    if view == 'benchmark':
        footer += [fitted('BENCHMARK · сбор включён · [B] закрыть' if data['benchmark'] else 'BENCHMARK выключен', inner, 'bold cyan'),
                   fitted(str(data['benchmark_path'] or ''), inner, 'cyan')]
    if keyboard:
        keys = ('[D] Детали  [E] Ошибки' + ('  [B] Benchmark' if data['benchmark'] else '') + '  [S] История'
                if width >= 75 else 'D детали · E логи' + (' · B бенч' if data['benchmark'] else '') + ' · S история')
        footer += [fitted(keys, inner, 'cyan'),
                   fitted('N/P · ↑/↓ · колесо: страницы', inner, 'cyan'),
                   fitted('[Q] Закрыть наблюдатель' if observer else '[Q] Скрыть · Ctrl+C остановить', inner, 'dim')]
    if height is not None:
        # Always reserve space for the table and navigation; never send an
        # over-height frame to Live, including on resize or during Live.stop().
        limit = max(0, height - 2)
        header = header[:max(1, limit - len(footer) - 4)]
        footer = footer[-max(0, limit - len(header) - 3):] if limit > len(header) + 3 else []
        capacity = max(1, limit - len(header) - len(footer) - 2)
    else:
        capacity = max(1, len(rows))
    pages = max(1, (len(rows) + capacity - 1) // capacity)
    page %= pages
    visible = rows[page * capacity:(page + 1) * capacity]
    navigation = (f'Страница {page + 1}/{pages} · строки {page * capacity + 1}–{page * capacity + len(visible)}/{len(rows)}'
                  if pages > 1 else '─' * inner)
    lines = header + [table_header] + visible + [fitted(navigation, inner, 'dim')] + footer
    if height is not None:
        lines = lines[:max(0, height - 2)]
    title = Text(' TB-Lite ', style='bold cyan')
    title.align('center', width - 2, '─')
    panel = Text()
    panel.append('╭', style='dim')
    panel.append(title)
    panel.append('╮\n', style='dim')
    for line in lines:
        panel.append('│ ', style='dim')
        panel.append(fitted(line, inner))
        panel.append(' │\n', style='dim')
    panel.append('╰' + '─' * (width - 2) + '╯', style='dim')
    return panel


def render(data, width=100, mode='auto', keyboard=False, observer=False, view=None, height=None, page=0):
    return render_panel(data, width, mode, keyboard, observer, view, height, page).plain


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


class TerminalInput:
    """Drain a private nonblocking TTY fd; never mix select with TextIO buffering."""
    def __init__(self, fd):
        self.fd = fd
        self.decoder = codecs.getincrementaldecoder('utf-8')('ignore')
        self.pending = ''
        self.pasting = False

    def feed(self, chunk):
        self.pending += self.decoder.decode(chunk)
        actions = []
        while self.pending:
            if self.pending[0] != '\x1b':
                key, self.pending = self.pending[0].lower(), self.pending[1:]
                key = key.translate(str.maketrans('вуитзйы', 'debnpqs'))
                if not self.pasting and key in 'denpbqs':
                    actions.append(key)
                continue
            if len(self.pending) < 2:
                break
            if self.pending.startswith('\x1b['):
                end = next((i for i in range(2, len(self.pending)) if '@' <= self.pending[i] <= '~'), None)
                if end is None:
                    break
                sequence, self.pending = self.pending[2:end + 1], self.pending[end + 1:]
                if sequence in ('200~', '201~'):
                    self.pasting = sequence == '200~'
                    continue
                if self.pasting:
                    continue
                # Kitty's alternate-screen wheel sends arrows. Also accept SGR
                # wheel reports when a terminal is already in mouse mode.
                if sequence in ('A', 'D', '5~') or re.fullmatch(r'<64;\d+;\d+M', sequence):
                    actions.append('p')
                elif sequence in ('B', 'C', '6~') or re.fullmatch(r'<65;\d+;\d+M', sequence):
                    actions.append('n')
                elif sequence.endswith('u'):
                    # CSI-u / Kitty extended keyboard: ignore releases and
                    # Ctrl/Alt shortcuts; accept ordinary and Shift presses.
                    match = re.fullmatch(r'(\d+)(?:;([12])(?::([123]))?)?u', sequence)
                    if match and match[3] != '3' and int(match[1]) <= 0x10ffff:
                        key = chr(int(match[1])).lower()
                        if key in 'denpbqs':
                            actions.append(key)
                continue
            if self.pending.startswith('\x1b]'):
                end = re.search('\x07|\x1b\\\\', self.pending)
                if end is None:
                    break
                self.pending = self.pending[end.end():]
                continue
            self.pending = self.pending[2:]  # Unknown escape sequence is not a shortcut.
        if len(self.pending) > 4096:
            self.pending = ''
        return actions

    def read(self):
        actions = []
        for _ in range(4):
            try:
                chunk = os.read(self.fd, 4096)
            except BlockingIOError:
                break
            if not chunk:
                break
            actions.extend(self.feed(chunk))
        return actions


@contextmanager
def keyboard(enabled):
    saved, reader = None, None
    try:
        if enabled and sys.stdin.isatty():
            saved = termios.tcgetattr(sys.stdin)
            # A new open description avoids changing O_NONBLOCK on the stdin
            # inherited by the scheduler's already running child processes.
            fd = os.open(os.ttyname(sys.stdin.fileno()), os.O_RDONLY | os.O_NONBLOCK | os.O_NOCTTY)
            reader = TerminalInput(fd)
            tty.setcbreak(sys.stdin.fileno())
        yield reader
    finally:
        try:
            if saved:
                termios.tcsetattr(sys.stdin, termios.TCSADRAIN, saved)
        finally:
            if reader:
                os.close(reader.fd)


class Display:
    def __init__(self, config, observer=False):
        self.mode = config['display']['mode']
        self.enabled = config['display']['enabled']
        self.observer = observer
        self.colors = config['display']['colors'] and 'NO_COLOR' not in os.environ
        self.console = Console(stderr=not observer, no_color=not self.colors)
        self.interactive = self.enabled and self.console.file.isatty() and self.console.is_terminal and os.environ.get('TERM') != 'dumb'
        self.live = None
        self.key_enabled = False
        self.view = None
        self.previous = None
        self.last_print = 0
        self.page = 0
        self.history = False

    def __enter__(self):
        self.keys = keyboard(self.interactive)
        self.reader = self.keys.__enter__()
        self.key_enabled = self.reader is not None
        return self

    def __exit__(self, *exc):
        try:
            if self.live:
                self.live.stop()
        finally:
            self.keys.__exit__(*exc)

    def update(self, data, final=False):
        for key in self.reader.read() if self.reader else ():
            if key == 'q':
                if self.observer:
                    return False
                self.enabled = not self.enabled
                if self.live:
                    self.live.stop()
                    self.live = None
                if not self.enabled:
                    self.console.print('Панель скрыта. Q — вернуть; расчёт продолжается.')
            elif key == 's':
                self.history = not self.history
                if self.live:
                    self.live.stop()
                    self.live = None
                if self.history:
                    self.console.print('История терминала: можно прокручивать. S — вернуть панель; расчёт продолжается.')
            elif key == 'd':
                self.mode = 'compact' if self.mode == 'detailed' else 'detailed'
                self.view = None
                self.page = 0
            elif key in ('n', 'p'):
                self.page += 1 if key == 'n' else -1
            elif key == 'e':
                self.view = None if self.view == 'errors' else 'errors'
            elif key == 'b' and data['benchmark']:
                self.view = None if self.view == 'benchmark' else 'benchmark'
        finished = data['phase'] not in ('running', 'paused')
        if not self.enabled or (self.history and not finished):
            return True
        static = finished or (self.observer and final)
        if self.interactive and not static and self.live is None:
            self.live = Live(console=self.console, auto_refresh=False, screen=True,
                             transient=True, vertical_overflow='crop')
            self.live.start()
        text = render_panel(data, self.console.width, self.mode, self.key_enabled and not static,
                            self.observer, self.view, self.console.height if self.interactive and not static else None, self.page)
        if not self.colors or not self.interactive:
            text = Text(text.plain)
        if self.live:
            self.live.update(text, refresh=True)
            if not static:
                return True
            self.live.stop()
            self.live = None
        key = (data['phase'], data['tasks'])
        if static and key != self.previous:
            self.console.print(text, soft_wrap=True)
            self.previous = key
        elif not static and (self.previous is None or data['phase'] != self.previous[0] or time.monotonic() - self.last_print >= 30):
            # Pipes/files receive bounded heartbeat lines, not entire frames.
            activity = batch_operation_line(data['batch_operation']) if data.get('batch_operation') else completion(data['tasks'])
            self.console.print(Text(f"TB-Lite · {data['phase']} · {duration(data['elapsed'])} · {activity}"), soft_wrap=True)
            self.previous, self.last_print = key, time.monotonic()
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
