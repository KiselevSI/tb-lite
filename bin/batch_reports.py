#!/usr/bin/env python3
"""Schedule independent report writers against a completed batch outdir."""
from __future__ import annotations

import argparse
import fcntl
import importlib.util
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

from report_observer import ReportObserver
from report_registry import snapshot
from report_resume import code_signature

BIN = Path(__file__).resolve().parent


def positive(value):
    n = int(value)
    if n < 1:
        raise argparse.ArgumentTypeError("нужно положительное целое число")
    return n


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        prog="run_batch_reports.sh",
        description="Для сборки укажите --input-dir и --outdir. Для проверки окружения достаточно --check.",
        epilog="Профиль Bash-обёртки: --profile local (по умолчанию), conda, docker, singularity.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        allow_abbrev=False,
    )
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--check", action="store_true", help="проверить окружение без чтения результатов")
    modes.add_argument("--status", action="store_true", help="показать последний статус сборки в --outdir")
    modes.add_argument("--dry-run", action="store_true", help="показать источник путей и план без записи файлов")
    parser.add_argument("--watch", action="store_true", help="обновлять --status до конца сборки")
    parser.add_argument("--progress", choices=("auto", "compact", "detailed"), default="auto",
                        help="вид панели отчётов")
    parser.add_argument("--no-color", action="store_true", help="отключить цвета")
    parser.add_argument("--no-progress", action="store_true", help="скрыть панель, сохранив --status и журналы")
    parser.add_argument("--benchmark", action="store_true", help="сохранить метрики и HTML для сборки отчётов")
    parser.add_argument("--benchmark-interval", type=positive, default=5,
                        help="интервал замеров при --benchmark, секунды")
    parser.add_argument("--input-dir", default=argparse.SUPPRESS, help="каталог готовых данных батчей (чтение)")
    parser.add_argument("--resume", action="store_true", help="восстановить проверенные задачи из --outdir")
    parser.add_argument("--outdir", default=argparse.SUPPRESS, help="куда записать general/ и tb-platform/")
    parser.add_argument("--log-dir", default=argparse.SUPPRESS, help="каталог журналов (по умолчанию <outdir>/logs)")
    parser.add_argument("--report-tmpdir", default=argparse.SUPPRESS,
                        help="каталог для временных файлов (по умолчанию внутри --outdir)")
    parser.add_argument("--report-jobs", type=positive, default=3, help="одновременно работающих задач")
    parser.add_argument("--report-layout", choices=("auto", "scan", "standard", "registry"), default="auto",
                        help="auto использует реестр при наличии, иначе scan. registry требует готовый реестр. "
                             "scan ищет все совпадения, standard строит пути по именам папок образцов")
    parser.add_argument("--scan-threads", type=positive,
                        help="потоки поиска на задачу (по умолчанию как для чтения этой задачи)")
    parser.add_argument("--report-threads", type=positive, default=4, help="потоки чтения на задачу")
    parser.add_argument("--general-threads", type=positive, default=8, help="потоки чтения general")
    parser.add_argument("--profiler-jobs", type=positive, default=2, help="процессы чтения JSON")
    parser.add_argument("--snp-threads", type=positive, default=4, help="потоки sort и pigz")
    parser.add_argument("--snp-sort-mem", default="2G", help="начальный буфер на один вызов GNU sort, например 8G")
    parser.add_argument("--with-kraken", action="store_true", help="добавить готовые сводки Kraken")
    args = parser.parse_args(argv)
    if args.watch and not args.status:
        parser.error("--watch доступен только с --status")
    if args.status and not getattr(args, "outdir", ""):
        parser.error("для --status укажите --outdir")
    if not (args.check or args.status) and not (getattr(args, "input_dir", "") and getattr(args, "outdir", "")):
        parser.error("укажите --input-dir и --outdir")
    if not re.fullmatch(r"[1-9][0-9]*[KMGT%]?", args.snp_sort_mem):
        parser.error("--snp-sort-mem: ожидается положительный размер, например 2G")
    return args


@dataclass
class Task:
    label: str
    needs: tuple = ()
    state: str = "очередь"
    percent: int = 0
    detail: str = ""
    process: subprocess.Popen | None = None
    started: float = 0
    elapsed: int = 0
    restored: bool = False
    finished: float | None = None
    exit_code: int | None = None


def plan(kraken):
    tasks = {
        "samples": Task("Список для сайта"),
        "general": Task("general.tsv", ("samples",)),
        "fastp": Task("Список для Excel"),
        "profiler": Task("TB-Profiler ×3"),
        "snp": Task("SNP + SQL"),
        "is6110": Task("IS6110"),
        "spoligo": Task("Spoligo ×3"),
        "rd": Task("rd.tsv"),
        "tblg": Task("tblg.total.tsv"),
        "tbmix": Task("tbmix.total.tsv", ("samples",)),
        "filter": Task("filter.tbmix.tsv", ("tbmix", "tblg")),
    }
    if kraken:
        tasks["kraken"] = Task("Kraken")
    needs = ("fastp", "general", "profiler", "spoligo", "filter") + (("kraken",) if kraken else ())
    tasks["final"] = Task("FINAL_TABLE.xlsx", needs)
    return tasks


def format_elapsed(seconds):
    hours, rem = divmod(int(seconds), 3600)
    return f"{hours:02}:{rem // 60:02}:{rem % 60:02}"


STATUS_FILE = ".batch-reports-status.txt"


def show_status(out, watch=False):
    candidates = (out / STATUS_FILE, out / "Reports" / STATUS_FILE)
    path = next((p for p in candidates if p.is_file() and not p.is_symlink()), None)
    if path is None:
        raise RuntimeError(f"В {out} ещё нет статуса сборки отчётов")
    previous = None
    changed = time.monotonic()
    live = sys.stdout.isatty() and os.environ.get("TERM") != "dumb"
    while True:
        current = path.read_text(encoding="utf-8")
        if not current:
            raise RuntimeError(f"Пустой файл статуса {path}")
        if current != previous:
            if previous and live:
                print(f"\033[{previous.count(chr(10))}A\033[J", end="")
            print(current, end="", flush=True)
            previous = current
            changed = time.monotonic()
        if not watch:
            return 0
        phase = current.partition("\n")[0].partition(" · ")[2].partition(" · ")[0]
        if phase == "отчёты опубликованы":
            return 0
        if phase == "остановлено":
            return 1
        if time.monotonic() - changed >= 90:
            raise RuntimeError("Статус не обновлялся 90 с. Состояние сборки неизвестно.")
        time.sleep(2)


class Display:
    def __init__(self, stream, *, mode="auto", color=True, enabled=True):
        self.stream = stream
        self.mode = mode
        self.enabled = enabled
        self.started = time.monotonic()
        self.live = stream.isatty() and os.environ.get("TERM") != "dumb"
        self.color = color and self.live and "NO_COLOR" not in os.environ
        self.lines = 0
        self.previous = {}
        self.destination = None
        self.last_update = None
        self.tasks = {}

    @contextmanager
    def monitor(self, out):
        # The output lock is held for this entire interval, including publication.
        self.destination = out / STATUS_FILE
        self.save("подготовка")
        try:
            yield
        except BaseException:
            self.save("остановлено")
            raise
        else:
            self.save("отчёты опубликованы")

    def save(self, phase):
        if self.destination is None:
            return
        now = time.monotonic()
        if phase == "сборка" and self.last_update is not None and now - self.last_update < 5:
            return
        self.last_update = now if phase == "сборка" else None
        stamp = time.strftime("%Y-%m-%d %H:%M:%S %z")
        try:
            with tempfile.NamedTemporaryFile(dir=self.destination.parent, mode="w", encoding="utf-8",
                                             delete=False) as handle:
                print(f"TB-Lite · {phase} · прошло {self.elapsed()} · обновлено {stamp}", file=handle)
                for task in self.tasks.values():
                    percent = "…" if task.percent < 0 else f"{task.percent}%"
                    print(f"{task.label:<18} {task.state:<9} {percent:>4}  "
                          f"{format_elapsed(task.elapsed)}  {task.detail}".rstrip(), file=handle)
            os.replace(handle.name, self.destination)
        except OSError as exc:
            self.destination = None
            print(f"Статус для --status недоступен: {exc}", file=self.stream)

    def elapsed(self):
        return format_elapsed(time.monotonic() - self.started)

    def show(self, tasks):
        self.tasks = tasks
        self.save("сборка")
        if not self.enabled:
            return
        elapsed = self.elapsed()
        terminal = shutil.get_terminal_size((100, 24))
        width = max(1, terminal.columns - 1)
        compact = self.mode == "compact" or (self.mode == "auto" and self.live
                                            and (terminal.lines < len(tasks) + 2 or width < 68))
        if self.live or compact:
            done = sum(t.state == "готово" for t in tasks.values())
            active = sum(t.state == "идёт" for t in tasks.values())
            waiting = sum(t.state == "очередь" for t in tasks.values())
            failed = sum(t.state == "ошибка" for t in tasks.values())
            if compact:
                counts = (done, active, waiting, failed)
                if not self.live and self.previous.get("summary") == counts:
                    return
                self.previous["summary"] = counts
                title = (f"{elapsed} · готово {done}/{len(tasks)} · в работе {active}"
                         f" · в очереди {waiting} · ошибок {failed}")
            else:
                title = (f"TB-Lite Отчёты · прошло {elapsed} · готово {done}/{len(tasks)}"
                         f" · в работе {active} · в очереди {waiting}")
            if self.live:
                if self.lines:
                    clear = "\033[J" if self.lines > 1 and compact else ""
                    print(f"\033[{self.lines}A{clear}", file=self.stream, end="")
                print("\033[2K" + title[:width], file=self.stream)
                self.lines = 1 if compact else len(tasks) + 1
            else:
                print(title, file=self.stream)
            if compact:
                self.stream.flush()
                return
        for key, task in tasks.items():
            counting = task.percent < 0 and task.state == "идёт"
            step = (task.state, task.percent // 10, task.elapsed // 60 if counting else 0)
            if not self.live and self.previous.get(key) == step:
                continue
            self.previous[key] = step
            symbol, color = {"очередь": ("·", 90), "идёт": ("▶", 36), "готово": ("✓", 32),
                             "ошибка": ("✗", 31), "отменено": ("–", 33)}[task.state]
            size = max(0, min(18, width - 68)) if self.live and not counting else 0
            filled = size * max(task.percent, 0) // 100
            bar = "█" * filled + "░" * (size - filled)
            duration = format_elapsed(task.elapsed) if task.started else ""
            percentage = "   …" if task.percent < 0 else f"{task.percent:3}%"
            row = (f"{symbol} {task.label:<17} {task.state:<8} {percentage} "
                   f"{bar} {duration:>8}  {task.detail}").rstrip()
            if self.live:
                row = "\033[2K" + row[:width]
            else:
                row = time.strftime("%H:%M:%S ") + f"[прошло {elapsed}] {row}"
            if self.color:
                row = f"\033[{color}m{row}\033[0m"
            print(row, file=self.stream)
        self.stream.flush()


def stop_workers(tasks):
    running = [t for t in tasks.values() if t.process is not None]
    for t in running:
        try:
            os.killpg(t.process.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
    for t in running:
        try:
            t.process.wait(timeout=5)
        except subprocess.TimeoutExpired:
            os.killpg(t.process.pid, signal.SIGKILL)
            t.process.wait()
        t.finished, t.exit_code = time.monotonic(), t.process.returncode
        t.elapsed = int(t.finished - t.started)
        t.state, t.detail = "отменено", ""


def schedule(args, work, stage, logs, display, lock_fd, observer):
    tasks = plan(args.with_kraken)
    config = dict(vars(args), stage=str(stage), log_dir=str(logs), code_signature=code_signature(),
                  dependencies={key: t.needs for key, t in tasks.items()})
    (work / "config.json").write_text(json.dumps(config))
    display.show(tasks)
    try:
        while True:
            active = 0
            for key, t in tasks.items():
                if t.process is None:
                    continue
                t.elapsed = int(time.monotonic() - t.started)
                code = t.process.poll()
                status = work / f"{key}.status"
                if code is None:
                    active += 1
                    if status.exists():
                        value, t.detail = status.read_text().split("\t", 1)
                        t.percent = min(99, int(value))
                    continue
                t.process = None
                t.finished, t.exit_code = time.monotonic(), code
                if code:
                    t.state, t.detail = "ошибка", f"код {code}"
                    log = logs / f"{key}.log"
                    with log.open("rb") as handle:
                        handle.seek(max(0, log.stat().st_size - 1600))
                        tail = handle.read().decode(errors="replace")
                    raise RuntimeError(f"{t.label} — см. {log}\n{tail}")
                t.state, t.percent = "готово", 100
                t.restored = (work / f"{key}.restored").exists()
                t.detail = "восстановлено" if t.restored else ""
                if key in ("samples", "fastp"):
                    _, count = status.read_text().split("\t", 1)
                    t.detail = f"{count} {t.detail}".rstrip()

            for key, t in tasks.items():
                if active >= args.report_jobs:
                    break
                if t.state != "очередь" or any(tasks[n].state != "готово" for n in t.needs):
                    continue
                env = dict(os.environ, TMPDIR=str(work), TEMP=str(work), TMP=str(work),
                           TBLITE_REPORT_STATUS=str(work / f"{key}.status"),
                           OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1",
                           NUMEXPR_NUM_THREADS="1")
                with (logs / f"{key}.log").open("w") as log:
                    t.process = subprocess.Popen(
                        [sys.executable, BIN / "batch_report_tasks.py", key], cwd=work, env=env,
                        start_new_session=True, stdout=log, stderr=subprocess.STDOUT, pass_fds=(lock_fd,),
                    )
                t.started, t.state, t.detail = time.monotonic(), "идёт", "подготовка"
                active += 1
            if not active:
                if any(t.state != "готово" for t in tasks.values()):
                    raise RuntimeError("Невыполнимые зависимости отчётов")
                break
            observer.sample(tasks)
            display.show(tasks)
            time.sleep(0.5)
    finally:
        stop_workers(tasks)
        for t in tasks.values():
            if t.state == "очередь":
                t.state = "отменено"
        display.show(tasks)
        with (logs / "timings.tsv").open("w") as timing:
            print("task\tstatus\tseconds", file=timing)
            for key, task in tasks.items():
                state = "восстановлено" if task.restored else task.state
                print(key, state, task.elapsed, sep="\t", file=timing)


def select_inputs(args):
    source = Path(args.input_dir).resolve(strict=True)
    if not source.is_dir():
        raise RuntimeError(f"Нет каталога с данными {source}")
    args.registry = snapshot(source) if args.report_layout in ("registry", "auto") else None
    if args.registry:
        args.report_layout = "registry"
        print(f"Реестр публикации · {args.registry['run']} · без поиска по каталогам", flush=True)
    elif args.report_layout == "registry":
        raise RuntimeError(f"В {source} нет готового реестра публикации")
    else:
        if args.report_layout == "auto":
            args.report_layout = "scan"
        print(f"Поиск {args.report_layout} · потоки на задачу {args.scan_threads or 'как при чтении'}", flush=True)
    return source


def preview(args):
    source = select_inputs(args)
    print(f"Данные: {source}\nОтчёты: {Path(args.outdir).resolve()}")
    print("План без вычислений · проверка файлов и окружения не выполнялась")
    for task in plan(args.with_kraken).values():
        print(f"  · {task.label}")
    if args.registry:
        print("Записи в реестре публикации")
        for key, meta in args.registry["files"].items():
            print(f"  {key:<12} {meta['count']:,}")


def build(args):
    if sys.version_info < (3, 10):
        raise RuntimeError(f"{sys.executable}: нужен Python 3.10 или новее")
    missing = [m for m in ("pandas", "openpyxl", "xlsxwriter", "Bio") if not importlib.util.find_spec(m)]
    if missing:
        raise RuntimeError(f"{sys.executable}: нет модулей {', '.join(missing)}. "
                           "Укажите путь к готовой среде в TB_LITE_REPORT_CONDA. "
                           "Список зависимостей: modules/local/reports/tb_platform_tables/environment.yml")
    commands = ("bash", "sort", "zcat", "gzip", "awk")
    missing = [exe for exe in commands if not shutil.which(exe)]
    if missing:
        raise RuntimeError(f"Нет программ {', '.join(missing)}")
    for asset in ("h37rv.gbk", "spoldb4/spoldb4_reference.tsv"):
        if not (BIN.parent / "assets" / asset).is_file():
            raise RuntimeError(f"Нет файла assets/{asset}")
    scratch = getattr(args, "report_tmpdir", None)
    if scratch is not None:
        scratch = Path(scratch).resolve(strict=True)
        if scratch.is_relative_to("/tmp") or not scratch.is_dir() or not os.access(scratch, os.W_OK | os.X_OK):
            raise RuntimeError(f"Нужен доступный каталог вне /tmp для временных файлов: {scratch}")
    print(f"TB-Lite · {sys.executable} · одновременно задач {args.report_jobs} · "
          f"потоки чтения {args.report_threads}, general {args.general_threads} · "
          f"процессы JSON {args.profiler_jobs} · SNP {args.snp_threads}, sort {args.snp_sort_mem}", flush=True)
    if args.check:
        return
    display = Display(sys.stderr, mode=args.progress, enabled=not args.no_progress, color=not args.no_color)
    source = select_inputs(args)
    out = Path(args.outdir).resolve()
    logs = Path(getattr(args, "log_dir", out / "logs")).resolve()
    if out.is_relative_to("/tmp") or logs.is_relative_to("/tmp"):
        raise RuntimeError("Выберите каталоги отчётов и журналов за пределами /tmp")
    out.mkdir(parents=True, exist_ok=True)
    scratch = scratch or out
    args.input_dir, args.outdir = str(source), str(out)
    logs.mkdir(parents=True, exist_ok=True)
    print(f"Данные: {source}\nОтчёты: {out}\nВременные файлы: {scratch}/.tb-lite-work-*", flush=True)
    with (out / ".batch-reports.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError(f"Отчёты уже собираются в {out}") from None
        checkpoints = out / ".batch-reports-resume"
        if checkpoints.is_symlink():
            raise RuntimeError(f"Каталог контрольных точек не может быть ссылкой: {checkpoints}")
        checkpoints.mkdir(mode=0o700, exist_ok=True)
        print(f"Контрольные точки: {checkpoints} · "
              f"{'проверка и восстановление' if args.resume else 'новая сборка'}", flush=True)
        observer = ReportObserver(out, logs, benchmark=args.benchmark, interval=args.benchmark_interval,
                                  resume=args.resume)
        with observer.track(display), display.monitor(out), \
             tempfile.TemporaryDirectory(dir=scratch, prefix=".tb-lite-work-") as work, \
             tempfile.TemporaryDirectory(dir=out, prefix=".reports-") as stage:
            stage = Path(stage)
            (stage / "general").mkdir()
            (stage / "tb-platform").mkdir()
            # Keep the output lock alive if the parent is killed mid-checkpoint.
            try:
                schedule(args, Path(work), stage, logs, display, lock.fileno(), observer)
                display.save("публикация")
            except (OSError, RuntimeError, KeyboardInterrupt):
                print("Для продолжения повторите команду сборки с --resume и тем же --outdir.", file=sys.stderr)
                raise
            if args.registry and snapshot(source) != args.registry:
                raise RuntimeError("За время сборки изменился реестр публикации. Отчёты не заменены.")
            # Never replace the Reports tree: it contains unrelated and per-batch outputs.
            files = [(src, out / src.relative_to(stage))
                     for src in sorted(stage.rglob("*")) if src.is_file()]
            for _, dest in files:
                dest.parent.mkdir(parents=True, exist_ok=True)
                if dest.is_dir() or not os.access(dest.parent, os.W_OK):
                    raise RuntimeError(f"Не удаётся опубликовать {dest}")
            for src, dest in files:
                src.replace(dest)
    print(f"Отчёты опубликованы в {out}. Журналы в {logs}.")
    print(f"На сборку отчётов ушло {display.elapsed()}.")


if __name__ == "__main__":
    signal.signal(signal.SIGTERM, signal.default_int_handler)
    try:
        options = parse_args()
        if options.status:
            sys.exit(show_status(Path(options.outdir), options.watch))
        elif options.dry_run:
            preview(options)
        else:
            build(options)
    except KeyboardInterrupt:
        sys.exit(130)
    except (OSError, RuntimeError, ValueError) as exc:
        sys.exit(f"Ошибка сборки отчётов: {exc}")
