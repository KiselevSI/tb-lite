"""Owned staging, atomic files, non-destructive publication and cooperative locks."""
from __future__ import annotations

import fcntl
import hashlib
import json
import os
import shutil
import tempfile
from contextlib import contextmanager
from pathlib import Path


def digest(path):
    value = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            value.update(chunk)
    return value.hexdigest()


def safe_path(path):
    path = Path(path).absolute()
    for component in (path, *path.parents):
        if component.is_symlink():
            raise ValueError(f'Ссылки в управляемом пути запрещены: {component}')
    return Path(os.path.abspath(path))


def atomic_text(path, text):
    path = safe_path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    name = None
    try:
        with tempfile.NamedTemporaryFile(dir=path.parent, mode='w', encoding='utf-8', delete=False) as stream:
            name = stream.name
            stream.write(text)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(name, path)
        fd = os.open(path.parent, os.O_RDONLY | os.O_DIRECTORY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)
    finally:
        if name and os.path.exists(name):
            os.unlink(name)


def atomic_json(path, value):
    atomic_text(path, json.dumps(value, ensure_ascii=False, sort_keys=True, indent=2) + '\n')


def sync_directory(path):
    fd = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


@contextmanager
def output_lock(out):
    out = safe_path(out)
    if out == Path('/tmp') or Path('/tmp') in out.parents:
        raise ValueError('Управляемый outdir должен находиться вне /tmp')
    out.mkdir(parents=True, exist_ok=True)
    base = safe_path(out / '.tb-lite')
    base.mkdir(exist_ok=True)
    # Share the publication lock with the existing batch producer.
    handles = []
    try:
        for path in (out / '.tb-lite-publish.lock', base / 'lock'):
            fd = os.open(safe_path(path), os.O_CREAT | os.O_RDWR | os.O_NOFOLLOW, 0o600)
            handles.append(fd)
            try:
                fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError as exc:
                raise RuntimeError(f'Каталог занят другим запуском: {out}') from exc
        yield tuple(handles)
    finally:
        for fd in reversed(handles):
            os.close(fd)


def publish(task, out, run, state):
    artifacts = {}
    for alias, name in task.module['outputs'].items():
        source = safe_path(task.work / name)
        if not source.is_file():
            raise FileNotFoundError(f'{task.key}: отсутствует обязательный output {name}')
        checksum = digest(source)
        spec = task.module['publish'].get(alias)
        dest = source
        if spec and spec['policy'] == 'keep':
            relative = spec['path'].format(item=task.item['id'])
            dest = safe_path(out / relative)
            owner = state.owner(relative)
            if owner and owner != task.key:
                raise RuntimeError(f'Публикация {relative} принадлежит задаче {owner}')
            if dest.exists() and not owner:
                raise RuntimeError(f'Защищён существующий пользовательский файл: {dest}')
            if dest.exists() and digest(dest) != checksum:
                history = safe_path(out / '.tb-lite/history' / run / relative)
                history.parent.mkdir(parents=True, exist_ok=True)
                # Preserve all earlier content, including manually edited owned results.
                if not history.exists():
                    shutil.copy2(dest, history)
                    with history.open('rb') as previous:
                        os.fsync(previous.fileno())
                    sync_directory(history.parent)
            state.claim(relative, task.key, checksum)
            dest.parent.mkdir(parents=True, exist_ok=True)
            if not dest.exists() or digest(dest) != checksum:
                with tempfile.NamedTemporaryFile(dir=dest.parent, delete=False) as stream:
                    staging = Path(stream.name)
                    try:
                        with source.open('rb') as src:
                            shutil.copyfileobj(src, stream)
                        stream.flush()
                        os.fsync(stream.fileno())
                    except BaseException:
                        staging.unlink(missing_ok=True)
                        raise
                try:
                    os.replace(staging, dest)
                    sync_directory(dest.parent)
                finally:
                    staging.unlink(missing_ok=True)
        artifacts[alias] = dict(path=str(dest), sha256=checksum, published=dest != source)
    return artifacts


def valid_artifacts(artifacts):
    try:
        return all(safe_path(v['path']).is_file() and digest(v['path']) == v['sha256'] for v in artifacts.values())
    except (OSError, ValueError, KeyError, TypeError):
        return False


def cleanup(work):
    # Only the caller's freshly allocated run directory. Never traverse results/input.
    work = safe_path(work)
    if work.parent.name != '.tb-lite-work' or not (work / '.owned').is_file():
        raise RuntimeError(f'Отказ очистки неуправляемого каталога: {work}')
    shutil.rmtree(work)
