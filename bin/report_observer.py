"""Passive diagnostics for the standalone report UI. No workflow or data imports."""
from __future__ import annotations

import csv
import fcntl
import json
import os
import resource
import stat
import sys
import time
import uuid
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path


def render_dashboard(summary, rows, points, stride):
    """The HTML and every chart are usable offline, without filesystem access."""
    template = Path(__file__).with_name("report_dashboard.html").read_text(encoding="utf-8")
    payload = json.dumps(dict(summary=summary, tasks=rows, points=points, stride=stride),
                         allow_nan=False).replace("<", "\\u003c")
    return template.replace("<!--REPORT_DATA-->", payload)


def timestamp():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _field(value):
    # The TSV can be opened in a spreadsheet. Keep every failure on one row.
    text = " ".join(str(value).split())
    return "'" + text if text.startswith(("=", "+", "-", "@")) else text


@contextmanager
def _append(path):
    flags = os.O_WRONLY | os.O_APPEND | os.O_CREAT | os.O_NOFOLLOW | os.O_NONBLOCK
    with os.fdopen(os.open(path, flags, 0o600), "a", encoding="utf-8", newline="") as stream:
        info = os.fstat(stream.fileno())
        if not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
            raise OSError(f"Нужен обычный файл журнала без ссылок: {path}")
        fcntl.flock(stream, fcntl.LOCK_EX)
        yield stream


def log_failure(logs, run, tasks, exc):
    """Preserve the diagnostic even if the next attempt truncates the task log."""
    failed = next(((key, t) for key, t in tasks.items() if t.state == "ошибка"), None)
    key, task = failed if failed else ("reports", None)
    source = f"{key}.log" if failed else ""
    code = task.exit_code if task else None
    label = task.label if task else "Сборка отчётов"
    stamp = timestamp()
    message = str(exc).replace("\x1b", "").replace("\x00", "") or type(exc).__name__
    with _append(logs / "error.log") as stream:
        print(f"\n[{stamp}] {run} · {key} · {label}", file=stream)
        if task:
            print(f"Код выхода {code} · {task.elapsed} с · {source}", file=stream)
        print(message, file=stream)
    with _append(logs / "errors.tsv") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        if not os.fstat(stream.fileno()).st_size:
            writer.writerow(("time_utc", "run", "task", "label", "exit_code", "log", "reason"))
        writer.writerow((stamp, run, key, _field(label), code, source, _field(message.splitlines()[-1])))


def _usage():
    # Include workers already reaped by the parent, including short-lived jobs.
    own = resource.getrusage(resource.RUSAGE_SELF)
    children = resource.getrusage(resource.RUSAGE_CHILDREN)
    return (own.ru_utime + own.ru_stime + children.ru_utime + children.ru_stime,
            own.ru_inblock + children.ru_inblock, own.ru_oublock + children.ru_oublock)


def _tree_usage(root, proc=Path("/proc")):
    """Linux RSS and live child CPU. Never enumerate unrelated processes."""
    page_size = os.sysconf("SC_PAGE_SIZE")
    ticks = os.sysconf("SC_CLK_TCK")
    pending, visited = [root], set()
    pages = cpu = 0
    while pending:
        pid = pending.pop()
        if pid in visited:
            continue
        visited.add(pid)
        directory = proc / str(pid)
        try:
            # comm can contain spaces and parentheses. The first field here is state.
            fields = (directory / "stat").read_bytes().rsplit(b") ", 1)[1].split()
            pages += int(fields[21])
            if pid != root:
                cpu += sum(map(int, fields[11:15]))
            for thread in (directory / "task").iterdir():
                pending.extend(map(int, (thread / "children").read_bytes().split()))
        except FileNotFoundError:
            if pid == root:
                raise
            # A subprocess or thread can disappear between two reads.
    return pages * page_size, cpu / ticks


def _write_tsv(path, fields, records):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n",
                                restval="NA")
        writer.writeheader()
        for row in records:
            writer.writerow({k: "NA" if value is None else value for k, value in row.items()})


def _max(a, b):
    if a is None:
        return b
    return a if b is None else max(a, b)


class Benchmark:
    """Stream measurements to disk. Bound chart memory even for multi-day runs."""

    def __init__(self, path, interval, resume):
        self.path = path
        self.interval = interval
        self.resume = resume
        self.started_utc = timestamp()
        self.start = time.monotonic()
        self.baseline = _usage()
        self.previous = (self.start, 0.0)
        self.next_sample = self.start
        self.points = []
        self.pending = None
        self.pending_count = 0
        self.stride = 1
        self.peak_rss = None
        self.peak_cpu = None
        self.peak_jobs = 0
        self.stream = (path / "resources.tsv").open("x", encoding="utf-8", newline="")
        self.writer = csv.writer(self.stream, delimiter="\t", lineterminator="\n")
        self.writer.writerow(("seconds", "active", "rss_bytes", "cpu_cores"))

    def _chart_point(self, point, final):
        # Merge adjacent intervals by maxima to keep short spikes visible.
        def peak(left, right):
            return [right[0], *(_max(a, b) for a, b in zip(left[1:], right[1:]))]

        self.pending = peak(self.pending, point) if self.pending else point
        self.pending_count += 1
        if self.pending_count >= self.stride or final:
            self.points.append(self.pending)
            self.pending = None
            self.pending_count = 0
            if len(self.points) == 1024:
                self.points = [peak(a, b) for a, b in zip(self.points[::2], self.points[1::2])]
                self.stride *= 2

    def sample(self, tasks, *, final=False):
        now = time.monotonic()
        if not final and now < self.next_sample:
            return
        self.next_sample = now + self.interval
        active = sum(t.state == "идёт" for t in tasks.values())
        self.peak_jobs = max(active, self.peak_jobs)
        cores = rss = None
        try:
            rss, live = _tree_usage(os.getpid())
            cpu_time = _usage()[0] - self.baseline[0] + live
            last, previous_cpu = self.previous
            if now - last >= 0.01 and cpu_time >= previous_cpu:
                cores = round((cpu_time - previous_cpu) / (now - last), 3)
            self.previous = (now, cpu_time)
        except (OSError, ValueError, IndexError):
            # /proc may be hidden in a container. Do not show false zeroes.
            pass
        self.peak_rss = _max(self.peak_rss, rss)
        self.peak_cpu = _max(self.peak_cpu, cores)
        point = [round(now - self.start, 3), active, rss, cores]
        self.writer.writerow(["NA" if value is None else value for value in point])
        self.stream.flush()
        self._chart_point(point, final)

    def finish(self, tasks, state):
        self.sample(tasks, final=True)
        self.stream.close()
        elapsed = time.monotonic() - self.start
        cpu, blocks_in, blocks_out = [v - base for v, base in zip(_usage(), self.baseline)]
        rows = []
        for key, t in tasks.items():
            begin = max(0, t.started - self.start) if t.started else None
            duration = (t.finished - t.started) if t.started and t.finished else None
            rows.append(dict(task=key, label=t.label, status="восстановлено" if t.restored else t.state,
                             start_s=round(begin, 3) if begin is not None else None,
                             duration_s=round(duration, 3) if duration is not None else None, exit_code=t.exit_code))
        summary = dict(run=self.path.name, started_utc=self.started_utc, status=state, resume=int(self.resume),
                       wall_s=round(elapsed, 3), cpu_s=round(cpu, 3),
                       mean_cores=round(cpu / elapsed, 3) if elapsed else None,
                       peak_cores=self.peak_cpu, peak_rss_bytes=self.peak_rss, peak_active=self.peak_jobs,
                       input_blocks=blocks_in, output_blocks=blocks_out, interval_s=self.interval,
                       tasks=len(rows), done=sum(t.state == "готово" for t in tasks.values()),
                       restored=sum(t.restored for t in tasks.values()),
                       failed=sum(t.state == "ошибка" for t in tasks.values()))
        _write_tsv(self.path / "tasks.tsv", ("task", "label", "status", "start_s", "duration_s", "exit_code"), rows)
        _write_tsv(self.path / "summary.tsv", list(summary), [summary])
        page = render_dashboard(summary, rows, self.points, self.stride)
        with (self.path / "benchmark.html").open("x", encoding="utf-8") as handle:
            handle.write(page)


class ReportObserver:
    """Observation must never replace a report failure or prevent publication."""

    def __init__(self, out, logs, *, benchmark=False, interval=5, resume=False):
        self.logs = logs
        self.run = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ-") + uuid.uuid4().hex[:8]
        self.meter = None
        if benchmark:
            try:
                base = out / "benchmark"
                if base.is_symlink():
                    raise OSError(f"Каталог бенчмарка является ссылкой: {base}")
                base.mkdir(exist_ok=True)
                path = base / self.run
                path.mkdir(mode=0o700)
                self.meter = Benchmark(path, interval, resume)
            except OSError as exc:
                self._warn(exc)

    def _warn(self, exc):
        print(f"Не удалось сохранить диагностику отчётов: {exc}", file=sys.stderr)

    def sample(self, tasks):
        if self.meter:
            try:
                self.meter.sample(tasks)
            except Exception as exc:
                self._close()
                self._warn(exc)

    def _close(self):
        if self.meter:
            try:
                self.meter.stream.close()
            except OSError as exc:
                self._warn(exc)
            self.meter = None

    @contextmanager
    def track(self, display):
        state = "завершено"
        try:
            yield
        except KeyboardInterrupt:
            state = "прервано"
            raise
        except BaseException as exc:
            state = "ошибка"
            try:
                log_failure(self.logs, self.run, display.tasks, exc)
            except Exception as error:
                self._warn(error)
            raise
        finally:
            if self.meter:
                try:
                    self.meter.finish(display.tasks, state)
                    print(f"Бенчмарк отчётов · {self.meter.path / 'benchmark.html'}", flush=True)
                except Exception as exc:
                    self._warn(exc)
                finally:
                    self._close()
