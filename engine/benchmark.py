"""Opt-in per-invocation telemetry, reusing the report collector and offline charts."""
from __future__ import annotations

import csv
import html
import json
import os
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

from .config import ROOT

# Reuse tested Linux process-tree accounting and the existing offline dashboard.
if str(ROOT / 'bin') not in sys.path:
    sys.path.insert(0, str(ROOT / 'bin'))
from report_observer import Benchmark as ReportBenchmark, _tree_usage, _usage, _write_tsv, _max


def usage_totals(records):
    """Sum measured attempts only; NA remains distinct from a measured zero."""
    result = dict(measured_attempts=sum(any(r.get(field) is not None for field in ('cpu_s', 'memory_peak_bytes', 'read_bytes', 'write_bytes')) for r in records),
                  complete_attempts=sum(bool(r.get('complete')) for r in records))
    for field in ('cpu_s', 'memory_peak_bytes', 'read_bytes', 'write_bytes'):
        values = [r[field] for r in records if r.get(field) is not None]
        result[field] = (max(values) if field == 'memory_peak_bytes' else sum(values)) if values else 'NA'
    result['measurement_sources'] = ','.join(sorted({r['source'] for r in records}))
    return result


class Benchmark(ReportBenchmark):
    def correct_outcome(self, phase):
        """Correct a completed dashboard if a later state write itself failed."""
        from .storage import atomic_text
        summary = self.path / 'summary.tsv'
        if summary.exists():
            with summary.open() as stream:
                rows = list(csv.DictReader(stream, delimiter='\t'))
            if rows:
                import io
                rows[0]['status'] = phase
                buffer = io.StringIO()
                writer = csv.DictWriter(buffer, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
                writer.writeheader()
                writer.writerows(rows)
                atomic_text(summary, buffer.getvalue())
        page = self.path / 'benchmark.html'
        if page.exists():
            text = page.read_text()
            pattern = r'(<script type="application/json" id="data">)(.*?)(</script>)'
            def replace(match):
                data = json.loads(match[2])
                data['summary']['status'] = phase
                return match[1] + json.dumps(data, ensure_ascii=False).replace('<', '\\u003c') + match[3]
            text = re.sub(pattern, replace, text, count=1, flags=re.S)
            row_pattern = r'<tr><td>' + re.escape(self.path.name) + r'</td>.*?</tr>'
            text = re.sub(row_pattern, lambda match: re.sub(r'<td>[^<]*</td></tr>$', '<td>' + html.escape(phase) + '</td></tr>', match[0]), text, flags=re.S)
            atomic_text(page, text)

    def __init__(self, path, interval, resume):
        path.mkdir(parents=True, exist_ok=False)
        super().__init__(path, interval, resume)
        self.stream.close()
        self.stream = (path / 'resources.tsv').open('w', newline='')
        self.writer = csv.writer(self.stream, delimiter='\t', lineterminator='\n')
        self.writer.writerow(('seconds', 'active', 'rss_bytes', 'cpu_cores', 'input_blocks', 'output_blocks'))
        self.io_points = []
        self.io_stride = 1
        self.io_count = 0
        self.io_stream = None

    def sample(self, tasks, *, final=False):
        now = time.monotonic()
        if not final and now < self.next_sample:
            return
        self.next_sample = now + self.interval
        active = sum(t.state == 'running' for t in tasks.values())
        self.peak_jobs = max(active, self.peak_jobs)
        rss = cores = None
        used, blocks_in, blocks_out = _usage()
        try:
            rss, live = _tree_usage(os.getpid())
            cpu = used - self.baseline[0] + live
            previous_time, previous_cpu = self.previous
            if now > previous_time and cpu >= previous_cpu:
                cores = (cpu - previous_cpu) / (now - previous_time)
            self.previous = now, cpu
        except (OSError, ValueError, IndexError):
            pass
        self.peak_rss, self.peak_cpu = _max(self.peak_rss, rss), _max(self.peak_cpu, cores)
        point = [round(now - self.start, 3), active, rss, cores]
        self.writer.writerow(['NA' if value is None else value for value in
                             point + [blocks_in - self.baseline[1], blocks_out - self.baseline[2]]])
        self.stream.flush()
        self._chart_point(point, final)
        self.io_count += 1
        if self.io_count % self.io_stride == 0 or final:
            self.io_points.append([round(time.monotonic() - self.start, 3), blocks_in - self.baseline[1], blocks_out - self.baseline[2]])
        if len(self.io_points) >= 1024:
            self.io_points = self.io_points[1::2]
            self.io_stride *= 2

    def finish_engine(self, tasks, state, run, phase):
        from types import SimpleNamespace
        translations = {'success': 'готово', 'restored': 'готово', 'failed': 'ошибка', 'running': 'идёт',
                        'skipped': 'пропущено', 'blocked': 'нет входов', 'cancelled': 'прервано', 'pending': 'очередь'}
        # ReportBenchmark.finish calls self.sample again; use engine tasks for that call.
        self.sample(tasks, final=True)
        adapter = {k: SimpleNamespace(label=f"{t.module['label']} · {t.item['id']}", state=translations.get(t.state, t.state),
                    started=t.started, finished=t.finished, restored=t.state == 'restored', exit_code=t.exit_code)
                   for k, t in tasks.items()}
        sample = self.sample
        self.sample = lambda *_args, **_kwargs: None
        try:
            super().finish(adapter, phase)
        finally:
            self.sample = sample
        attempts = [dict(row) for row in state.db.execute('SELECT * FROM attempts WHERE run=? ORDER BY started', (run,))]
        usage = {(row['key'], row['attempt']): json.loads(row['data']) for row in state.db.execute('SELECT * FROM task_usage WHERE run=?', (run,))}
        usage_by_task = defaultdict(list)
        usage_by_group = {group: defaultdict(list) for group in ('group', 'name')}
        for (key, _), value in usage.items():
            usage_by_task[key].append(value)
            for group in usage_by_group:
                usage_by_group[group][tasks[key].module[group]].append(value)
        metrics = ('cpu_s', 'memory_peak_bytes', 'read_bytes', 'write_bytes', 'samples', 'source', 'complete', 'unavailable_reason')
        for attempt in attempts:
            measured = usage.get((attempt['key'], attempt['attempt']), {})
            attempt.update({field: measured[field] if measured.get(field) is not None else 'NA' for field in metrics})
        _write_tsv(self.path / 'timeline.tsv', ('run', 'key', 'attempt', 'started', 'ended', 'status', 'exit_code', 'queue_s', 'cpus', 'memory', *metrics), attempts)
        for group, filename in (('group', 'stages.tsv'), ('name', 'programs.tsv')):
            rows = defaultdict(lambda: dict(tasks=0, success=0, failed=0, skipped=0, blocked=0, restored=0, attempts=0, task_wall_sum_s=0, queue_s=0))
            for task in tasks.values():
                values = rows[task.module[group]]
                values['tasks'] += 1
                values['success'] += task.state in ('success', 'restored')
                for key in ('failed', 'skipped', 'blocked', 'restored'):
                    values[key] += task.state == key
            for attempt in attempts:
                values = rows[tasks[attempt['key']].module[group]]
                values['attempts'] += 1
                values['task_wall_sum_s'] += max(0, (attempt['ended'] or time.time()) - attempt['started'])
                values['queue_s'] += attempt['queue_s']
            records = [dict(name=name, **values, **usage_totals(usage_by_group[group][name])) for name, values in rows.items()]
            fields = ('name', 'tasks', 'success', 'failed', 'skipped', 'blocked', 'restored', 'attempts', 'task_wall_sum_s', 'queue_s', *usage_totals([]))
            _write_tsv(self.path / filename, fields, records)
        # Add queue/attempt data to task TSV without changing the report-only schema.
        with (self.path / 'tasks.tsv').open() as stream:
            rows = list(csv.DictReader(stream, delimiter='\t'))
        attempts_by_task = defaultdict(list)
        for attempt in attempts:
            attempts_by_task[attempt['key']].append(attempt)
        for row in rows:
            records = attempts_by_task[row['task']]
            row.update(attempts=len(records), queue_s=sum(a['queue_s'] for a in records),
                       errors=sum(a['status'] == 'failed' for a in records),
                       **usage_totals(usage_by_task[row['task']]))
        with (self.path / 'tasks.tsv').open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]) if rows else ['task'], delimiter='\t', lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
        history = [dict(r) for r in state.db.execute('SELECT id,started,ended,status FROM runs ORDER BY started')]
        for row in history:
            if row['id'] == run:
                row.update(status=phase, ended=time.time())
        tables = []
        with (self.path / 'programs.tsv').open() as stream:
            programs = list(csv.DictReader(stream, delimiter='\t'))
        for title, records in (('История запусков и восстановления', history), ('Ресурсы программ', programs), ('Все попытки и очередь', attempts)):
            fields = list(records[0]) if records else []
            tables.append('<section><h2>' + title + '</h2><div style="overflow:auto"><table><thead><tr>' +
                          ''.join('<th>' + html.escape(k) + '</th>' for k in fields) + '</tr></thead><tbody>' +
                          ''.join('<tr>' + ''.join('<td>' + html.escape(str(r[k])) + '</td>' for k in fields) + '</tr>' for r in records) + '</tbody></table></div></section>')
        payload = json.dumps(self.io_points).replace('<', '\\u003c')
        extra = '''<section><h2>Область измерений</h2><p>Общий график: движок и видимые процессы хоста. Таблицы программ: local/Conda — CPU завершённых потомков, максимум наблюдаемой суммарной RSS и RSS отдельного потомка; Docker — интервальные cgroup v2 CPU, память (включая cache) и блочный I/O. Docker-счётчики — нижние оценки до удаления контейнера. NA означает отсутствие измерения. Память программ — максимум, а не сумма; CPU/I/O — сумма измеренных попыток, включая повторы. Это не скорость NFS.</p></section><section><h2>Дисковая активность</h2><p>Накопленные блочные операции ОС завершённых дочерних процессов и движка, не байты и не скорость NFS. Синий — чтение; оранжевый — запись.</p><svg id="engine-io" viewBox="0 0 900 180" style="width:100%;height:180px"></svg></section>'''
        extra += '<script>const engineIO=' + payload + ''';const svg=document.getElementById('engine-io');let xmax=Math.max(1,...engineIO.map(p=>p[0])), ymax=Math.max(1,...engineIO.flatMap(p=>p.slice(1)));[1,2].forEach((col,i)=>{let l=document.createElementNS('http://www.w3.org/2000/svg','polyline');l.setAttribute('points',engineIO.map(p=>`${10+880*p[0]/xmax},${170-160*p[col]/ymax}`).join(' '));l.setAttribute('stroke',['#4ea5ff','#e7a549'][i]);l.setAttribute('fill','none');l.setAttribute('stroke-width','2');svg.appendChild(l)});</script>'''
        page = self.path / 'benchmark.html'
        page.write_text(page.read_text().replace('Бенчмарк отчётов', 'Бенчмарк запуска')
                        .replace('Сборка отчётов', 'Запуск TB-Lite')
                        .replace('Новая сборка', 'Новый запуск')
                        .replace('<th>Отчёт</th>', '<th>Задача</th>')
                        .replace('</body>', ''.join(tables) + extra + '</body>'))
