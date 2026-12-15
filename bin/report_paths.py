"""Discover published report inputs without assuming that all tables share one cohort."""
import hashlib
import json
import os
import stat
import tempfile
import time
from contextlib import nullcontext
from itertools import islice
from pathlib import Path

from report_io import ordered_map, status


def _signature(root, suffixes, nested):
    info = root.stat()
    return [1, str(root), list(suffixes), nested, info.st_dev, info.st_ino,
            info.st_mtime_ns, info.st_ctime_ns]


def _load_index(index, signature):
    try:
        content = index.read_bytes()
        checksum, data = content.split(b"\n", 1)
        if hashlib.sha256(data).hexdigest().encode() != checksum:
            return None
        meta, names = json.loads(data)
        if meta != signature or not isinstance(names, list) or not names:
            return None
        if any(not isinstance(n, str) or not n or n.startswith(".") or "/" in n or "\0" in n for n in names):
            return None
        return names
    except (OSError, ValueError, TypeError):
        return None


def _save_index(index, signature, names):
    # A cache miss or a full log volume must not invalidate a completed lookup.
    try:
        index.parent.mkdir(exist_ok=True)
        data = json.dumps([signature, names], separators=(",", ":")).encode()
        with tempfile.TemporaryDirectory(dir=index.parent, prefix=".index-") as work:
            tmp = Path(work) / index.name
            tmp.write_bytes(hashlib.sha256(data).hexdigest().encode() + b"\n" + data)
            tmp.replace(index)
    except OSError as exc:
        print(f"Не удалось сохранить индекс {index}: {exc}", flush=True)


def _scan_sample(directory, suffixes, subdir):
    try:
        with os.scandir(directory) as entries:
            return [Path(e.path) for e in entries if not e.name.startswith(".")
                    and e.name.endswith(suffixes) and e.is_file()]
    except FileNotFoundError:
        if subdir:
            return []
        raise


def _standard_files(directory, sample, suffixes):
    paths = []
    for suffix in suffixes:
        path = os.path.join(directory, sample + suffix)
        try:
            if not stat.S_ISREG(os.stat(path).st_mode):
                return None
        except FileNotFoundError:
            return None
        paths.append(Path(path))
    return paths


def discover(root, suffix, threads, *, nested=False, subdir="", standard=False, index_dir=None,
             start=0, end=20):
    """Scan one root in bounded batches. Only cache names from its top level.

    A directory timestamp cannot validate changes inside its children. Always
    check each nested file again, including on an index hit.
    """
    started = time.monotonic()
    label = root.name
    status(-1, f"{label} · поиск")
    suffixes = (suffix,) if isinstance(suffix, str) else suffix
    index = None
    if standard and index_dir is not None and not index_dir.is_symlink():
        candidate = index_dir / f"{label}.idx"
        if not candidate.is_symlink():
            index = candidate
    cached = None
    if index is not None:
        signature = _signature(root, suffixes, nested)
        cached = _load_index(index, signature)

    names, paths = [], []
    scans = 0
    cacheable = index is not None and cached is None
    last = 0

    def batches(entries):
        # Amortize executor overhead on flat directories, but start nested I/O
        # before the scheduler has read the entire root.
        last_count, total = started, 0
        size = 8 if nested else 128
        while batch := list(islice(entries, size)):
            total += len(batch)
            now = time.monotonic()
            if cached is None and not names and now - last_count >= 0.5:
                status(-1, f"{label} {total:,} · записей в каталоге")
                last_count = now
            yield batch

    def visit(batch):
        selected, files = [], []
        fallback = 0
        links = False
        for item in batch:
            if cached is None:
                if item.name.startswith(".") or (not nested and not item.name.endswith(suffixes)):
                    continue
                # The target of a symlink can change independently of its parent.
                if index is not None and item.is_symlink():
                    links = True
                if not (item.is_dir() if nested else item.is_file()):
                    continue
                name = item.name
            else:
                name = item
            selected.append(name)
            if not nested:
                files.append(root / name)
                continue
            directory = os.path.join(root, name, subdir)
            matches = _standard_files(directory, name, suffixes) if standard else None
            if matches is None:
                matches = _scan_sample(directory, suffixes, subdir)
                fallback += 1
            files.extend(matches)
        return selected, files, fallback, links

    with (os.scandir(root) if cached is None else nullcontext(iter(cached))) as entries:
        for selected, files, fallback, links in ordered_map(visit, batches(entries), threads):
            names.extend(selected)
            paths.extend(files)
            scans += fallback
            cacheable &= not links
            now = time.monotonic()
            if now - last >= 0.5:
                if cached is not None:
                    percent = start + (end - start) * len(names) / len(cached)
                    status(percent, f"{label} {len(names):,}/{len(cached):,}")
                else:
                    rate = int(len(names) / max(now - started, 0.001))
                    status(-1, f"{label} {len(names):,} · {rate:,}/с")
                last = now

    if cacheable and names and signature == _signature(root, suffixes, nested):
        _save_index(index, signature, names)
    status(end, f"{label} · файлов {len(paths):,}")
    print(f"Поиск {label} · файлов {len(paths)} · обходов подпапок {scans} · "
          f"индекс {'использован' if cached is not None else 'нет'} · "
          f"{time.monotonic() - started:.2f} с", flush=True)
    return paths
