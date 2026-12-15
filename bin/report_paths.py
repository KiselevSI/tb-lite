"""Discover published report inputs without assuming that all tables share one cohort."""
import csv
import hashlib
import json
import os
import stat
import sys
import tempfile
import time
from contextlib import nullcontext
from itertools import islice
from pathlib import Path

from report_io import ordered_map, status


def read_samplesheet(path):
    """Return candidate IDs only. FASTQ columns need not point to existing files."""
    ids = set()
    duplicates = 0
    header = None
    column = 0
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.reader(handle, strict=True)
        for row in rows:
            if not row or (len(row) == 1 and not row[0].strip()) or row[0].lstrip().startswith("#"):
                continue
            if header is None:
                header = [field.strip() for field in row] if len(row) > 1 else []
                if header:
                    aliases = ("sample", "Sample", "id", "ID")
                    columns = [i for i, field in enumerate(header) if field in aliases]
                    if len(columns) != 1:
                        raise ValueError("--samplesheet: нужна одна колонка sample, Sample, id или ID")
                    column = columns[0]
                    continue
            if column >= len(row) or len(row) > (len(header) or 1):
                raise ValueError(f"--samplesheet: неверное число колонок в строке {rows.line_num}")
            name = row[column].strip()
            if (not name or name.startswith(".") or "/" in name or "\\" in name
                    or not name.isprintable()):
                raise ValueError(f"--samplesheet: недопустимый ID в строке {rows.line_num}")
            if name in ids:
                duplicates += 1
            ids.add(name)
    if not ids:
        raise ValueError("--samplesheet: нет имён образцов")
    if duplicates:
        print(f"--samplesheet: повторных ID {duplicates}, каждый будет учтён один раз", file=sys.stderr)
    return sorted(ids)


def file_tag(path, info):
    """Detect changed inputs without rereading file contents or issuing a second stat."""
    signature = (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns)
    return hashlib.sha256(os.fsencode(path) + b"\0" + str(signature).encode()).digest()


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


def _scan_sample(directory, suffixes, allow_missing):
    try:
        with os.scandir(directory) as entries:
            return [(Path(e.path), e.stat()) for e in entries if not e.name.startswith(".")
                    and e.name.endswith(suffixes) and e.is_file()]
    except FileNotFoundError:
        if allow_missing:
            return []
        raise


def _standard_files(directory, sample, suffixes):
    paths = []
    for suffix in suffixes:
        path = os.path.join(directory, sample + suffix)
        try:
            info = os.stat(path)
            if not stat.S_ISREG(info.st_mode):
                return None
        except FileNotFoundError:
            return None
        paths.append((Path(path), info))
    return paths


def discover(root, suffix, threads, *, nested=False, subdir="", standard=False, index_dir=None,
             start=0, end=20, sample_ids=None, signatures=None):
    """Scan one root in bounded batches. Only cache names from its top level.

    A directory timestamp cannot validate changes inside its children. Always
    check each nested file again, including on an index hit.
    """
    started = time.monotonic()
    label = root.name
    status(-1, f"{label} · поиск")
    suffixes = (suffix,) if isinstance(suffix, str) else suffix
    index = None
    if sample_ids is None and standard and index_dir is not None and not index_dir.is_symlink():
        candidate = index_dir / f"{label}.idx"
        if not candidate.is_symlink():
            index = candidate
    cached = sample_ids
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
        selected, files, tags = [], [], []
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
            if nested:
                directory = os.path.join(root, name, subdir)
                matches = _standard_files(directory, name, suffixes) if standard else None
                if matches is None:
                    matches = _scan_sample(directory, suffixes, bool(subdir) or sample_ids is not None)
                    fallback += 1
            elif sample_ids is not None:
                matches = _standard_files(root, name, suffixes) or []
            else:
                path = root / name
                matches = [(path, item.stat() if cached is None else path.stat())]
            for path, info in matches:
                files.append(path)
                if signatures is not None:
                    tags.append(file_tag(path, info))
        return selected, files, fallback, links, tags

    with (os.scandir(root) if cached is None else nullcontext(iter(cached))) as entries:
        for selected, files, fallback, links, tags in ordered_map(visit, batches(entries), threads):
            names.extend(selected)
            paths.extend(files)
            if signatures is not None:
                signatures.extend(tags)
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
    method = "samplesheet" if sample_ids is not None else ("индекс использован" if cached is not None else "индекс нет")
    print(f"Поиск {label} · файлов {len(paths)} · обходов подпапок {scans} · {method} · "
          f"{time.monotonic() - started:.2f} с", flush=True)
    return paths
