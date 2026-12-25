"""Owned staging, atomic files, non-destructive publication and cooperative locks."""
from __future__ import annotations

import fcntl
import hashlib
import json
import os
import shutil
import stat
import tempfile
from contextlib import contextmanager
from pathlib import Path


def digest(path, progress=None, *, expected_stamp=None):
    with Path(path).open('rb') as stream:
        if expected_stamp is not None and file_stamp(os.fstat(stream.fileno())) != expected_stamp:
            raise OSError(f'Файл заменён перед проверкой: {path}')
        checksum = stream_digest(stream, path, progress)
        if expected_stamp is not None and file_stamp(os.fstat(stream.fileno())) != expected_stamp:
            raise OSError(f'Файл изменился во время проверки: {path}')
        return checksum


def stream_digest(stream, path, progress=None):
    value = hashlib.sha256()
    for chunk in iter(lambda: stream.read(1024 * 1024), b''):
        value.update(chunk)
        if progress:
            progress(path, len(chunk))
    return value.hexdigest()


def file_stamp(info):
    if not stat.S_ISREG(info.st_mode):
        raise ValueError('Ожидался обычный файл')
    return (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns)


class FileChecks:
    """Reuse verified file contents within one process and batch."""

    def __init__(self, progress=None, *, verified=None, saved=None):
        self.verified = {} if verified is None else verified
        self.progress = progress
        self.saved = saved
        self.reused = self.reads = self.bytes_read = 0

    def checksum(self, path, progress=None):
        before = file_stamp(path.lstat())
        if self.saved:
            record = self.saved.get(str(path))
            if record and tuple(record[:-1]) == before:
                if self.verified.setdefault(before, record[-1]) == record[-1]:
                    self.reused += 1
        if before in self.verified:
            if self.progress:
                self.progress(path, 0)
            return self.verified[before]
        checksum = digest(path, progress or self.progress, expected_stamp=before)
        if file_stamp(path.lstat()) != before:
            raise OSError(f'Файл изменился во время проверки: {path}')
        self.verified[before] = checksum
        self.reads += 1
        self.bytes_read += before[2]
        return checksum

    def copy(self, source, stream, expected):
        # Hash the bytes already passing through the publication copy.
        value = hashlib.sha256()
        with source.open('rb') as src:
            before = file_stamp(os.fstat(src.fileno()))
            for chunk in iter(lambda: src.read(1024 * 1024), b''):
                stream.write(chunk)
                value.update(chunk)
            if file_stamp(os.fstat(src.fileno())) != before or file_stamp(source.lstat()) != before:
                raise OSError(f'Файл изменился во время публикации: {source}')
        checksum = value.hexdigest()
        if expected is not None and checksum != expected:
            raise OSError(f'Файл изменился во время публикации: {source}')
        stream.flush()
        return file_stamp(os.fstat(stream.fileno())), checksum

    def published(self, dest, copied, checksum):
        # rename can change ctime. Check identity, size and mtime of the copy.
        current = file_stamp(dest.lstat())
        if current[:-1] != copied[:-1]:
            raise OSError(f'Файл изменился во время публикации: {dest}')
        self.verified[current] = checksum


def stat_token(stamp):
    return 'stat-v1:' + ','.join(map(str, stamp))


def tree_paths(path):
    """Enumerate regular members without following links or opening payloads."""
    path = safe_path(path)
    def walk_error(exc):
        raise exc
    for parent, directories, names in os.walk(path, followlinks=False, onerror=walk_error):
        for name in directories:
            if not safe_path(Path(parent) / name).is_dir():
                raise ValueError(f'Unsupported output directory: {name}')
        for name in sorted(names):
            child = safe_path(Path(parent) / name)
            if not child.is_file():
                raise ValueError(f'Unsupported output type: {child}')
            yield child.relative_to(path).as_posix()


def tree_files(path, progress=None, *, checks=None):
    path = Path(path)
    checksum = checks.checksum if checks is not None else digest
    return {name: checksum(path / name, progress) for name in sorted(tree_paths(path))}


def matches_tree(path, expected, checks=None, *, partial=False):
    names = set(tree_paths(path))
    if (not partial and names != expected.keys()) or not names.issubset(expected):
        return False
    checksum = checks.checksum if checks is not None else digest
    for name in names:
        member = path / name
        actual = stat_token(file_stamp(member.lstat())) if expected[name].startswith('stat-v1:') else checksum(member)
        if actual != expected[name]:
            return False
    return True


def tree_digest(files):
    return hashlib.sha256(json.dumps(files, sort_keys=True).encode()).hexdigest()


def _publish_file(source, dest, relative, checksum, task, out, run, state, checks):
    dest = safe_path(dest)
    owner = state.owner(relative)
    if owner and owner != task.key:
        raise RuntimeError(f'Публикация {relative} принадлежит задаче {owner}')
    if dest.exists() and not owner:
        raise RuntimeError(f'Защищён существующий пользовательский файл: {dest}')
    existing = (checks.checksum(dest) if checks else digest(dest)) if dest.exists() else None
    if checksum is not None and checksum == existing:
        state.claim(relative, task.key, checksum)
        return checksum

    dest.parent.mkdir(parents=True, exist_ok=True)
    staging = None
    try:
        with tempfile.NamedTemporaryFile(dir=dest.parent, delete=False) as stream:
            staging = Path(stream.name)
            if checks:
                copied, checksum = checks.copy(source, stream, checksum)
            else:
                with source.open('rb') as src:
                    shutil.copyfileobj(src, stream)
            stream.flush()
            os.fsync(stream.fileno())
        if existing == checksum:
            state.claim(relative, task.key, checksum)
            return checksum
        if existing is not None:
            history = safe_path(out / '.tb-lite/history' / run / relative)
            history.parent.mkdir(parents=True, exist_ok=True)
            if not history.exists():
                shutil.copy2(dest, history)
                with history.open('rb') as previous:
                    os.fsync(previous.fileno())
                sync_directory(history.parent)
        state.claim(relative, task.key, checksum)
        os.replace(staging, dest)
        if checks:
            checks.published(dest, copied, checksum)
        sync_directory(dest.parent)
        return checksum
    finally:
        if staging is not None:
            staging.unlink(missing_ok=True)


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
def source_lock(config):
    """Hold an existing producer's cooperative lock for the entire read generation."""
    source = config.get('pipeline', {}).get('input_dir')
    handles = []
    try:
        if source and Path(source).resolve() != Path(config['outdir']).resolve():
            lock = Path(source) / '.tb-lite-publish.lock'
            if lock.exists():
                fd = os.open(safe_path(lock), os.O_RDONLY | os.O_NOFOLLOW)
                handles.append(fd)
                try:
                    fcntl.flock(fd, fcntl.LOCK_SH | fcntl.LOCK_NB)
                except BlockingIOError as exc:
                    raise RuntimeError(f'Источник занят публикацией: {source}') from exc
        yield tuple(handles)
    finally:
        for fd in handles:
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


def publish(task, out, run, state, *, checks=None, metadata_private=False):
    artifacts = {}
    for alias, name in task.module['outputs'].items():
        source = safe_path(task.work / name)
        if source.is_dir():
            spec = task.module['publish'].get(alias)
            private = metadata_private and task.module.get('adapter') and not spec
            if private:
                files = {m: stat_token(file_stamp((source / m).lstat())) for m in tree_paths(source)}
            elif checks and spec and spec['policy'] == 'keep' and not spec['path'] and alias == 'public':
                files = dict.fromkeys(tree_paths(source))  # hash during the publication copy
            else:
                files = tree_files(source, checks=checks)
            published = {}
            if spec and spec['policy'] == 'keep':
                prefix = spec['path'].format(item=task.item['id'])
                for member, checksum in files.items():
                    relative = str(Path(prefix) / member) if prefix else member
                    dest = safe_path(out / relative)
                    published[relative] = _publish_file(source / member, dest, relative, checksum, task, out, run, state, checks)
            if task.module.get('adapter') and alias == 'public' and spec and not spec['path']:
                # Scientific consumers use the exact publication manifest. Keep
                # one durable copy in results instead of duplicating it in cache.
                artifacts[alias] = dict(path=str(out), sha256=tree_digest(published), kind='publications',
                                        files=published, publications=published, published=bool(published))
                shutil.rmtree(source)
                continue
            # Retain exact declared intermediates for resume, outside disposable work.
            # Unique run paths keep earlier attempts intact and avoid replacing a live cache.
            import hashlib
            cache = safe_path(out / '.tb-lite/cache' / run / hashlib.sha256(task.key.encode()).hexdigest() / alias)
            cache.parent.mkdir(parents=True, exist_ok=True)
            for member in files:
                with (source / member).open('rb') as stream:
                    os.fsync(stream.fileno())
            for parent, directories, _ in os.walk(source, topdown=False):
                sync_directory(parent)
            os.replace(source, cache)
            sync_directory(cache.parent)
            artifacts[alias] = dict(path=str(cache), sha256=tree_digest(files), kind='directory',
                                    files=files, publications=published, published=bool(published))
            continue
        if not source.is_file():
            raise FileNotFoundError(f'{task.key}: отсутствует обязательный output {name}')
        checksum = checks.checksum(source) if checks is not None else digest(source)
        spec = task.module['publish'].get(alias)
        dest = source
        if spec and spec['policy'] == 'keep':
            relative = spec['path'].format(item=task.item['id'])
            dest = safe_path(out / relative)
            _publish_file(source, dest, relative, checksum, task, out, run, state, checks)
        artifacts[alias] = dict(path=str(dest), sha256=checksum, published=dest != source)
    return artifacts


def valid_artifacts(artifacts, *, allow_pruned=False, checks=None):
    file_digest = checks.checksum if checks is not None else digest
    try:
        for value in artifacts.values():
            if value.get('pruned'):
                if not allow_pruned:
                    return False
                continue
            path = safe_path(value['path'])
            if value.get('kind') == 'publications':
                if tree_digest(value['files']) != value['sha256'] or value['files'] != value['publications']:
                    return False
                for name, checksum in value['files'].items():
                    member = safe_path(path / name)
                    if not member.is_relative_to(path) or not member.is_file() or file_digest(member) != checksum:
                        return False
            elif value.get('kind') == 'directory':
                if not path.is_dir() or not matches_tree(path, value['files'], checks) or tree_digest(value['files']) != value['sha256']:
                    return False
                # Cache path is OUT/.tb-lite/cache/RUN/TASK/ALIAS.
                out = path.parents[4]
                for name, checksum in value.get('publications', {}).items():
                    published = safe_path(out / name)
                    if not published.is_file() or file_digest(published) != checksum:
                        return False
            elif not path.is_file() or file_digest(path) != value['sha256']:
                return False
        return True
    except (OSError, ValueError, KeyError, TypeError):
        return False


def publication_manifest(tasks, out):
    result = {}
    for task in tasks.values():
        if task.state not in ('success', 'restored'):
            continue
        for artifact in task.artifacts.values():
            if artifact.get('kind') in ('directory', 'publications'):
                for name, checksum in artifact.get('publications', {}).items():
                    result[name] = dict(task=task.key, sha256=checksum)
            elif artifact['published']:
                result[str(Path(artifact['path']).relative_to(out))] = dict(task=task.key, sha256=artifact['sha256'])
    return result


def reconcile_publications(current, out, run, state, workflow):
    """Retire only our previous generation; retain other workflows and all user files."""
    previous = {}
    for name in ('last-success-publications.json', 'publications.json'):
        marker = safe_path(out / '.tb-lite' / name)
        old = json.loads(marker.read_text()) if marker.exists() else {}
        previous.update({name: dict(value, workflow=value.get('workflow', old.get('workflow'))) for name, value in old.get('files', {}).items()})
    # Ownership is committed before file replacement, so include even publications
    # made by a failed/killed generation which never wrote a final manifest.
    for row in state.db.execute('SELECT p.*, c.workflow FROM publications p LEFT JOIN publication_context c USING(path)'):
        context = row['workflow'] or previous.get(row['path'], {}).get('workflow')
        if not context:
            record = state.db.execute('SELECT r.config FROM attempts a JOIN runs r ON r.id=a.run WHERE a.key=? ORDER BY a.started DESC LIMIT 1', (row['owner'],)).fetchone()
            context = json.loads(record[0])['workflow'] if record else None
        if not context:
            raise RuntimeError(f'Не определён workflow владельца публикации: {row["path"]}')
        previous[row['path']] = dict(task=row['owner'], sha256=row['sha256'], workflow=context)
    merged = {name: dict(value, workflow=workflow) for name, value in current.items()}
    for name, value in previous.items():
        if name in merged:
            continue
        if value.get('workflow') != workflow:
            merged[name] = value
            continue
        source = safe_path(out / name)
        if state.owner(name) is None and not source.exists():
            continue  # An interrupted reconciliation already archived this member.
        if state.owner(name) != value['task']:
            raise RuntimeError(f'Владелец устаревшей публикации не подтверждён: {name}')
        if source.exists():
            target = safe_path(out / '.tb-lite/history' / run / 'retired' / name)
            target.parent.mkdir(parents=True, exist_ok=True)
            if target.exists():
                raise RuntimeError(f'Конфликт архива публикации: {target}')
            os.replace(source, target)
            sync_directory(source.parent)
            sync_directory(target.parent)
        with state.db:
            state.db.execute('DELETE FROM publications WHERE path=?', (name,))
            state.db.execute('DELETE FROM publication_context WHERE path=?', (name,))
    return merged


def cleanup(work):
    # Only the caller's freshly allocated run directory. Never traverse results/input.
    work = safe_path(work)
    if work.parent.name != '.tb-lite-work' or not (work / '.owned').is_file():
        raise RuntimeError(f'Отказ очистки неуправляемого каталога: {work}')
    shutil.rmtree(work)
