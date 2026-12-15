#!/usr/bin/env python3
"""Schedule independent report writers against a completed batch outdir."""
from __future__ import annotations

import argparse
import csv
import fcntl
import hashlib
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
from dataclasses import dataclass
from pathlib import Path

from report_paths import read_samplesheet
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
    parser.add_argument("--check", action="store_true", help="проверить окружение без чтения результатов")
    parser.add_argument("--input-dir", default=argparse.SUPPRESS, help="каталог готовых данных батчей (чтение)")
    parser.add_argument("--samplesheet", metavar="FILE", help="полный исходный список ID или CSV с именами образцов")
    parser.add_argument("--resume", action="store_true", help="восстановить проверенные задачи из --outdir")
    parser.add_argument("--outdir", default=argparse.SUPPRESS, help="куда записать general/ и tb-platform/")
    parser.add_argument("--log-dir", default=argparse.SUPPRESS, help="каталог журналов (по умолчанию <outdir>/logs)")
    parser.add_argument("--report-tmpdir", default=argparse.SUPPRESS,
                        help="каталог для временных файлов (по умолчанию внутри --outdir)")
    parser.add_argument("--report-jobs", type=positive, default=3, help="одновременно работающих задач")
    parser.add_argument("--report-layout", choices=("scan", "standard"), default=argparse.SUPPRESS,
                        help="scan ищет все файлы, standard строит пути по ID (по умолчанию с --samplesheet)")
    parser.add_argument("--scan-threads", type=positive,
                        help="потоки поиска на задачу (по умолчанию как для чтения этой задачи)")
    parser.add_argument("--report-threads", type=positive, default=4, help="потоки чтения на задачу")
    parser.add_argument("--general-threads", type=positive, default=8, help="потоки чтения general")
    parser.add_argument("--profiler-jobs", type=positive, default=2, help="процессы чтения JSON")
    parser.add_argument("--snp-threads", type=positive, default=4, help="потоки sort и pigz")
    parser.add_argument("--snp-sort-mem", default="2G", help="начальный буфер на один вызов GNU sort, например 8G")
    parser.add_argument("--with-kraken", action="store_true", help="добавить готовые сводки Kraken")
    args = parser.parse_args(argv)
    if not hasattr(args, "report_layout"):
        args.report_layout = "standard" if args.samplesheet else "scan"
    if not args.check and not (getattr(args, "input_dir", "") and getattr(args, "outdir", "")):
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


class Display:
    def __init__(self, stream):
        self.stream = stream
        self.started = time.monotonic()
        self.live = stream.isatty() and os.environ.get("TERM") != "dumb"
        self.color = self.live and "NO_COLOR" not in os.environ
        self.lines = 0
        self.previous = {}

    def elapsed(self):
        return format_elapsed(time.monotonic() - self.started)

    def show(self, tasks):
        elapsed = self.elapsed()
        width = shutil.get_terminal_size((100, 24)).columns - 1
        if self.live:
            if self.lines:
                print(f"\033[{self.lines}A", file=self.stream, end="")
            done = sum(t.state == "готово" for t in tasks.values())
            active = sum(t.state == "идёт" for t in tasks.values())
            waiting = sum(t.state == "очередь" for t in tasks.values())
            title = (f"TB-Lite Отчёты · прошло {elapsed} · готово {done}/{len(tasks)}"
                     f" · в работе {active} · в очереди {waiting}")
            print("\033[2K" + title[:width], file=self.stream)
            self.lines = len(tasks) + 1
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
        t.state, t.detail = "отменено", ""


def schedule(args, work, stage, logs, display, lock_fd):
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
                if code is None:
                    active += 1
                    status = work / f"{key}.status"
                    if status.exists():
                        value, t.detail = status.read_text().split("\t", 1)
                        t.percent = min(99, int(value))
                    continue
                t.process = None
                if code:
                    t.state, t.detail = "ошибка", f"код {code}"
                    log = logs / f"{key}.log"
                    with log.open("rb") as handle:
                        handle.seek(max(0, log.stat().st_size - 1600))
                        tail = handle.read().decode(errors="replace")
                    raise RuntimeError(f"{t.label} — см. {log}\n{tail}")
                t.state, t.percent = "готово", 100
                t.detail = "восстановлено" if (work / f"{key}.restored").exists() else ""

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
                state = task.detail if task.detail == "восстановлено" else task.state
                print(key, state, task.elapsed, sep="\t", file=timing)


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
    print(f"Поиск {args.report_layout} · потоки на задачу {args.scan_threads or 'как при чтении'}", flush=True)
    sheet = None
    if args.samplesheet:
        ids = read_samplesheet(args.samplesheet)
        sheet = ("\n".join(ids) + "\n").encode()
        print(f"Список образцов · {len(ids):,} уникальных ID · {args.samplesheet}", flush=True)
    args.sheet_digest = hashlib.sha256(sheet).hexdigest() if sheet else None
    if args.check:
        return
    display = Display(sys.stderr)
    source = Path(args.input_dir).resolve(strict=True)
    if not source.is_dir():
        raise RuntimeError(f"Нет каталога с данными {source}")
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
        with tempfile.TemporaryDirectory(dir=scratch, prefix=".tb-lite-work-") as work, \
             tempfile.TemporaryDirectory(dir=out, prefix=".reports-") as stage:
            stage = Path(stage)
            (stage / "general").mkdir()
            (stage / "tb-platform").mkdir()
            if sheet:
                (Path(work) / "samplesheet.ids").write_bytes(sheet)
            # Keep the output lock alive if the parent is killed mid-checkpoint.
            try:
                schedule(args, Path(work), stage, logs, display, lock.fileno())
            except (OSError, RuntimeError, KeyboardInterrupt):
                print("Для продолжения повторите команду сборки с --resume и тем же --outdir.", file=sys.stderr)
                raise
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
        build(parse_args())
    except KeyboardInterrupt:
        sys.exit(130)
    except (OSError, RuntimeError, ValueError, csv.Error) as exc:
        sys.exit(f"Ошибка сборки отчётов: {exc}")
