"""Inventory of published paths. Producers seal it once, report workers read one list each."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import stat
import sys
import tempfile
import time
from contextlib import ExitStack
from dataclasses import dataclass
from itertools import islice
from pathlib import Path

from report_io import ordered_map, progress
from report_paths import file_tag


@dataclass(frozen=True)
class Source:
    directory: str
    suffix: str | tuple
    # None means flat, "" means one folder per sample.
    subdir: str | None = None

    def matches(self, name):
        if not name.startswith(self.directory + "/") or not name.endswith(self.suffix):
            return False
        parts = name[len(self.directory) + 1:].split("/")
        if any(part.startswith(".") for part in parts):
            return False
        if self.directory == "is6110":
            from build_is6110_tables import TABLE_RE, REMOVED_RE
            return bool(TABLE_RE.fullmatch(parts[-1]) or REMOVED_RE.fullmatch(parts[-1]))
        if self.subdir is None:
            return len(parts) == 1
        if self.subdir:
            return len(parts) == 3 and parts[1] == self.subdir
        return len(parts) == 2


# Share the rules between live publications, legacy discovery and validation.
SOURCES = {
    "samples": Source("stats/bcftools", ".bcftools_stats.txt"),
    "fastp": Source("fastp", ".fastp.json", ""),
    "wgs": Source("stats/picard/wgs", ".CollectWgsMetrics.coverage_metrics", ""),
    "flagstat": Source("stats/samtools/flagstat", ".flagstat", ""),
    "rd": Source("rd", ".rd.tsv", ""),
    "tblg": Source("lineage", ".lg.tsv"),
    "tbmix": Source("tb-mix", ".mix.tsv"),
    "spoligo": Source("spotyping", (".tsv", ".log"), ""),
    "profiler": Source("tb-profiler/drug-resist", ".results.json", "results"),
    "kraken": Source("kraken2/combined", ".all_samples.txt"),
    "is6110": Source("is6110", ("_table", "_table.txt")),
    "snp": Source("snp_db/shards", ""),
}
BY_PREFIX = {}
for key, spec in SOURCES.items():
    BY_PREFIX.setdefault(spec.directory.split("/")[0], []).append(key)


def _validated(name):
    if (not name or any(c in name for c in "\t\r\n\0")
            or any(p in ("", ".", "..") for p in name.split("/"))):
        raise ValueError(f"Недопустимый путь в реестре: {name!r}")
    return name


def _marker(root):
    base = root / ".tb-lite"
    marker = base / "report-inputs.json"
    if base.is_symlink() or marker.is_symlink():
        raise ValueError(f"Недопустимая ссылка на реестр: {marker}")
    return marker


def _store(root, run, state, files=None):
    marker = _marker(root)
    data = dict(version=1, root=str(root), run=run.name, state=state, files=files)
    with tempfile.NamedTemporaryFile(dir=marker.parent, mode="w", delete=False) as tmp:
        json.dump(data, tmp)
        tmp.flush()
        os.fsync(tmp.fileno())
    os.replace(tmp.name, marker)


def begin(root):
    """Invalidate the previous snapshot before any new outputs are published."""
    root = root.resolve(strict=True)
    if root == Path("/tmp") or Path("/tmp") in root.parents:
        raise ValueError("Для реестра нужен каталог результатов вне /tmp")
    base = _marker(root).parent
    base.mkdir(exist_ok=True, mode=0o700)
    run = Path(tempfile.mkdtemp(prefix="inputs-", dir=base))
    _store(root, run, "building")
    return run


def _load(root):
    marker = _marker(root)
    try:
        data = json.loads(marker.read_bytes())
    except FileNotFoundError:
        return None
    if (not isinstance(data, dict) or data.get("version") != 1 or data.get("root") != str(root)
            or not re.fullmatch(r"inputs-[a-zA-Z0-9_-]+", str(data.get("run")))):
        raise ValueError(f"Повреждён реестр или изменился каталог результатов: {marker}")
    return data


def _run_dir(root, data):
    run = _marker(root).parent / data["run"]
    if run.is_symlink() or not run.is_dir():
        raise ValueError(f"Нет каталога реестра: {run}")
    return run


def snapshot(root):
    data = _load(root)
    if data is None or data.get("state") == "scan":
        return None
    if data.get("state") != "ready":
        raise ValueError("Реестр ещё не завершён. Проверьте состояние запуска перед сборкой отчётов.")
    run = _run_dir(root, data)
    files = data.get("files")
    if not isinstance(files, dict) or set(files) != set(SOURCES):
        raise ValueError(f"Неполный реестр: {run}")
    for key, meta in files.items():
        if (not isinstance(meta, dict) or type(meta.get("count")) is not int or meta["count"] < 0
                or not re.fullmatch("[0-9a-f]{64}", str(meta.get("sha256")))):
            raise ValueError(f"Повреждён реестр: {key}")
    return data


def _require_active(run):
    root = run.parent.parent
    data = _load(root)
    if not data or data.get("state") != "building" or _run_dir(root, data) != run:
        raise ValueError(f"Неактивный реестр: {run}")
    return root


def seal(run, published):
    """Consume a stream of actual relative destinations after producer success."""
    root = _require_active(run)
    digests = {key: hashlib.sha256() for key in SOURCES}
    counts = dict.fromkeys(SOURCES, 0)
    with ExitStack() as stack:
        outputs = {key: stack.enter_context((run / f"{key}.list").open("xb")) for key in SOURCES}
        for name in published:
            name = _validated(name)
            for key in BY_PREFIX.get(name.partition("/")[0], ()):
                if SOURCES[key].matches(name):
                    line = (name + "\n").encode()
                    outputs[key].write(line)
                    digests[key].update(line)
                    counts[key] += 1
                    break
    files = {key: dict(count=counts[key], sha256=digests[key].hexdigest()) for key in SOURCES}
    _store(root, run, "ready", files)


def _events(part):
    digest = hashlib.sha256()
    with part.open("rb") as stream:
        for line in stream:
            if line.startswith(b"#sha256\t"):
                if line == b"#sha256\t" + digest.hexdigest().encode() + b"\n" and not stream.read(1):
                    return
                break
            digest.update(line)
            yield line.decode().rstrip("\n")
    raise ValueError(f"Повреждён журнал публикации: {part}")


def finish(run, count):
    """All parts or none. A legacy/resumed producer can request the original scan."""
    root = _require_active(run)
    parts = [run / f"{n}.events" for n in range(1, count + 1)]
    if not parts or not all(p.is_file() and not p.is_symlink() for p in parts):
        _store(root, run, "scan")
        print("Нет полного набора журналов публикации. Используется обычный поиск.")
        return
    seal(run, (name for part in parts for name in _events(part)))
    print(f"Реестр опубликованных файлов готов · частей {count}")
    # Discard only the temporary event files of this completed generation.
    for part in parts:
        try:
            part.unlink()
        except OSError as exc:
            print(f"Остался временный журнал {part}: {exc}", file=sys.stderr)


HAS_PROC_FD = os.path.isdir("/proc/self/fd")


def _metadata(path):
    # On Linux get the resolved path and metadata from the same descriptor.
    # This avoids realpath's repeated remote lookups of every ancestor.
    if hasattr(os, "O_PATH") and sys.platform == "linux" and HAS_PROC_FD:
        fd = os.open(path, os.O_PATH)
        try:
            resolved = os.readlink(f"/proc/self/fd/{fd}")
            info = os.fstat(fd)
        finally:
            os.close(fd)
    else:
        resolved = str(path.resolve(strict=True))
        info = path.stat()
    if resolved != str(path) or not stat.S_ISREG(info.st_mode):
        raise ValueError(f"Реестр требует обычный файл без ссылок: {path}")
    return info


def checked_paths(root, registry, key, threads=1, start=0, end=20):
    """Stream one task's paths and file tags. Consume fully before committing output."""
    run = _run_dir(root, registry)
    source = run / f"{key}.list"
    if source.is_symlink():
        raise ValueError(f"Недопустимая ссылка в реестре: {source}")
    expected = registry["files"][key]
    digest = hashlib.sha256()
    total = expected["count"]

    def batches(stream):
        while lines := list(islice(stream, 32)):
            for line in lines:
                digest.update(line)
            yield lines

    def checked(lines):
        result = []
        for line in lines:
            name = _validated(line.decode().rstrip("\n"))
            if not SOURCES[key].matches(name):
                raise ValueError(f"Вход не соответствует реестру {key}: {name}")
            path = root / name
            result.append((path, file_tag(path, _metadata(path))))
        return result

    count = 0
    with source.open("rb") as stream:
        groups = ordered_map(checked, batches(stream), threads)
        items = (item for group in groups for item in group)
        for path, tag in progress(items, total, start, end, f"реестр {key}"):
            count += 1
            yield path, tag
    if count != total or digest.hexdigest() != expected["sha256"]:
        raise ValueError(f"Нарушена целостность списка {source}")


def registered(c, key, threads, start=0, end=20):
    started = time.monotonic()
    unique = dict(checked_paths(c.input_dir, c.registry, key, threads, start, end))
    c.signatures.extend(unique.values())
    print(f"Реестр {key} · файлов {len(unique)} · обходов папок 0 · "
          f"{time.monotonic() - started:.2f} с", flush=True)
    return list(unique)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Служебный журнал публикации отчётов")
    parser.add_argument("command", choices=["begin", "finish"])
    parser.add_argument("path", type=Path)
    parser.add_argument("--parts", type=int, default=0)
    args = parser.parse_args()
    try:
        if args.command == "begin":
            print(begin(args.path))
        else:
            finish(args.path, args.parts)
    except (OSError, ValueError) as exc:
        sys.exit(f"Ошибка реестра: {exc}")
