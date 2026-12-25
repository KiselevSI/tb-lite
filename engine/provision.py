"""Locked, restartable preparation of immutable environments and databases."""
from __future__ import annotations

import fcntl
import hashlib
import json
import os
import platform
import re
import shlex
import shutil
import signal
import subprocess
import time
import uuid
from contextlib import contextmanager
from pathlib import Path

from .config import read_yaml
from .storage import atomic_json, atomic_text, digest, safe_path


def cache_root(config):
    options = config['conda']
    if options['cache_dir']:
        path = Path(options['cache_dir']).expanduser()
    elif options['cache'] == 'run':
        if not config.get('outdir'):
            raise ValueError('--conda-cache run требует --outdir')
        path = Path(config['outdir']) / '.tb-lite/conda'
    else:
        path = Path.home() / '.cache/tb-lite/conda'
    return safe_path(path)


def key_for(recipe):
    return hashlib.sha256(json.dumps(recipe, sort_keys=True).encode()).hexdigest()


def conda_environment(prefix=None, base=None):
    environment = dict(os.environ if base is None else base)
    # Host Python packages can be ABI/API-incompatible with an isolated env.
    for key in ('PYTHONPATH', 'PYTHONHOME'):
        environment.pop(key, None)
    environment['PYTHONNOUSERSITE'] = '1'
    if prefix:
        environment['PATH'] = str(Path(prefix) / 'bin') + ':' + environment.get('PATH', '')
        environment['CONDA_PREFIX'] = str(prefix)
    return environment


def announce(message, progress=None):
    if progress:
        progress(message)
    else:
        import sys
        print(f'Окружения: {message}', file=sys.stderr, flush=True)


@contextmanager
def lock(path, timeout, progress=None):
    path = safe_path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('a') as handle:
        deadline, notice = time.monotonic() + timeout, 0
        while True:
            try:
                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
                break
            except BlockingIOError:
                now = time.monotonic()
                if now >= deadline:
                    raise TimeoutError(f'Истекло ожидание подготовки окружения: {path}')
                if now >= notice:
                    announce(f'Ожидание другого процесса: {path.name}', progress)
                    notice = now + 20
                time.sleep(.1)
        yield handle.fileno()


def run_command(argv, cwd, env, log, timeout, lock_fd, progress=None):
    """Keep the cache lock in the child too; reap its process group on interruption."""
    with log.open('a') as stream:
        stream.write('$ ' + shlex.join(map(str, argv)) + '\n')
        stream.flush()
        process = subprocess.Popen(list(map(str, argv)), cwd=cwd, env=env, stdout=stream,
                                   stderr=subprocess.STDOUT, start_new_session=True, pass_fds=(lock_fd,))
        deadline, notice = time.monotonic() + timeout, time.monotonic() + 20
        try:
            while process.poll() is None:
                now = time.monotonic()
                if now >= deadline:
                    raise TimeoutError(f'Превышено время подготовки ({timeout}s); журнал {log}')
                if now >= notice:
                    announce(f'Подготовка продолжается; журнал {log}', progress)
                    notice = now + 20
                time.sleep(.1)
            if process.returncode:
                raise RuntimeError(f'{Path(str(argv[0])).name}: exit {process.returncode}; журнал {log}')
        except BaseException:
            try:
                os.killpg(process.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
            try:
                process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                pass
            # The direct child can exit while its descendants ignore TERM.
            # Always kill the whole group before releasing its cache lock.
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            process.wait()
            raise


def cached_build(config, kind, recipe, build, validate, *, create=False, progress=None):
    root = cache_root(config)
    key = key_for(recipe)
    record = safe_path(root / 'ready' / f'{kind}-{key}.json')

    def existing():
        if not record.exists():
            return None
        info = json.loads(record.read_text())
        path = safe_path(info['path'])
        if info.get('recipe') != recipe or path.parent != root / kind or not path.name.startswith(key + '-'):
            raise ValueError(f'Некорректный владелец кэша: {record}')
        if validate(path) != info['validation']:
            raise ValueError(f'Подготовленный кэш изменён или неполон: {path}; используйте другой --conda-cache-dir')
        return info

    if not create:
        info = existing()
        if info is None:
            raise ValueError(f'Нет подготовленного {kind}: {key[:12]}. Обычный запуск или --prepare-environments создаст его автоматически.')
        return info
    timeout = config['conda']['timeout']
    with lock(root / 'locks' / f'{kind}-{key}.lock', timeout, progress) as fd:
        info = existing()
        if info:
            if kind == 'envs' and hasattr(progress, 'prefix'):
                progress.prefix(info['path'], False)
            announce(f'Используется готовый {kind}: {info["path"]}', progress)
            return info
        safe_path(root / kind).mkdir(parents=True, exist_ok=True)
        safe_path(root / 'logs').mkdir(parents=True, exist_ok=True)
        for attempt in (1, 2):
            # Conda prefixes cannot be renamed: installed scripts embed their
            # absolute path. Only the ready receipt is published atomically.
            path = root / kind / f'{key}-{uuid.uuid4().hex[:12]}'
            log = root / 'logs' / f'{kind}-{path.name}.log'
            announce(f'Подготовка {kind}, попытка {attempt}/2: {path}; журнал {log}', progress)
            try:
                build(path, log, fd)
                validation = validate(path)
                info = dict(recipe=recipe, path=str(path), validation=validation, log=str(log))
                atomic_json(record, info)
                if kind == 'envs' and hasattr(progress, 'prefix'):
                    progress.prefix(path, True)
                return info
            except (OSError, ValueError, RuntimeError) as exc:
                # Failed prefixes/logs are retained, never reused as ready.
                announce(str(exc), progress)
                if attempt == 2:
                    raise RuntimeError(f'Подготовка {kind} не удалась после двух попыток: {exc}') from exc


def conda_inventory(prefix):
    directory = safe_path(prefix / 'conda-meta')
    metadata = sorted(directory.glob('*.json'))
    if not (directory / 'history').is_file() or not metadata:
        raise ValueError(f'Неполное Conda-окружение: {prefix}')
    return {p.name: digest(p) for p in metadata}


def apply_package_versions(data, pins):
    """Replace direct requirements in a private, freshly loaded specification."""
    required = set()
    for i, spec in enumerate(data['dependencies']):
        if not isinstance(spec, str):  # pip dependencies use a different resolver.
            if isinstance(spec, dict):
                for req in spec.get('pip', []):
                    if re.split(r'[<=>!~ ;\[]', req, maxsplit=1)[0].lower() in pins:
                        raise ValueError(f'Пакет pip {req} нельзя переопределить пином Conda')
            continue
        channel, sep, body = spec.rpartition('::')
        match = re.match(r'([a-zA-Z0-9._-]+)(.*)', body)
        if not match or match[1] not in pins:
            continue
        name, constraint = match.groups()
        required.add(name)
        version = pins[name]
        # Retain an explicit build when pinning the same version. A different
        # version may need a different build, which the solver selects.
        fixed = re.fullmatch(r'={1,2}([^=<>!, ]+)(?:=([^= ]+))?', constraint)
        build = f'={fixed[2]}' if fixed and fixed[1] == version and fixed[2] else ''
        data['dependencies'][i] = f'{channel}{sep}{name}=={version}{build}'
    return required


def verify_package_versions(prefix, pins, required):
    if not pins:
        return
    installed = {}
    for path in (prefix / 'conda-meta').glob('*.json'):
        meta = json.loads(path.read_bytes())
        name = meta.get('name')
        if name in pins:
            installed[name] = meta.get('version')
    for name in sorted(required | installed.keys()):
        if installed.get(name) != pins[name]:
            raise ValueError(f'{prefix}: {name}={installed.get(name, "отсутствует")}, требуется {pins[name]}')


def conda_pins(config, name):
    policy = config['tools']
    pins = dict(policy['versions'], **policy['environment_versions'].get(name, {}))
    pins.update(config['conda'].get('version_profile', {}).get('packages', {}).get(name, {}))
    return pins


def conda_prefix(config, name, definition, *, create=False, progress=None, pins=None):
    if create and hasattr(progress, 'prefix'):
        progress(f'Проверка Conda-окружения {name}')
    if pins is None:
        pins = conda_pins(config, name)
    explicit = definition.get('conda_prefix')
    if explicit:
        prefix = Path(explicit).expanduser().resolve()
        if not (prefix / 'conda-meta').is_dir():
            raise ValueError(f'{name}: нужен существующий conda_prefix: {prefix}')
        required = set()
        source = definition.get('environment_file')
        if pins and source and Path(source).is_file():
            required = apply_package_versions(read_yaml(source), pins)
        verify_package_versions(prefix, pins, required)
        if hasattr(progress, 'prefix'):
            progress.prefix(prefix, False)
        return prefix, None
    source = definition.get('environment_file')
    if not source:
        raise ValueError(f'{name}: укажите environment_file или существующий conda_prefix')
    source = Path(source)
    data = read_yaml(source)
    if set(data) - {'channels', 'dependencies', 'name'} or not isinstance(data.get('dependencies'), list) or not data['dependencies']:
        raise ValueError(f'Некорректная Conda-спецификация: {source}')
    data.pop('name', None)
    required = apply_package_versions(data, pins) if pins else set()
    content = __import__('yaml').safe_dump(data, sort_keys=True)
    recipe = dict(version=1, specification=data, platform=platform.system(), machine=platform.machine(),
                  subdir=os.environ.get('CONDA_SUBDIR', ''))

    if pins:
        recipe['pinned_packages'] = pins
    ambient_pins = os.environ.get('CONDA_PINNED_PACKAGES')
    if ambient_pins:
        recipe['ambient_pins'] = ambient_pins

    def validate(prefix):
        verify_package_versions(prefix, pins, required)
        return conda_inventory(prefix)

    def build(prefix, log, fd):
        executable = shutil.which(config['conda']['executable'])
        if not executable:
            raise ValueError('Conda не найдена; установите Conda или задайте --conda-executable')
        root = cache_root(config)
        specification = safe_path(root / 'specifications' / f'{key_for(recipe)}.yaml')
        atomic_text(specification, content)
        env = dict(conda_environment(), CONDA_PKGS_DIRS=str(root / 'pkgs'), CONDA_CHANNEL_PRIORITY='strict',
                   CONDA_REMOTE_MAX_RETRIES='0', PYTHONNOUSERSITE='1')
        if pins:
            constraints = [f'{pkg}=={version}' for pkg, version in sorted(pins.items())]
            if ambient_pins:
                constraints.insert(0, ambient_pins)
            env['CONDA_PINNED_PACKAGES'] = '&'.join(constraints)
        run_command([executable, 'env', 'create', '--yes', '--prefix', prefix, '--file', specification],
                    root, env, log, config['conda']['timeout'], fd, progress)

    info = cached_build(config, 'envs', recipe, build, validate, create=create, progress=progress)
    return Path(info['path']), dict(recipe_sha256=key_for(recipe), specification=str(source), packages=info['validation'])
