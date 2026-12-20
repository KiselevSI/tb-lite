"""Prepare the selected TBDB revision in a private, versioned cache."""
import json
import os
import shutil
import subprocess
from pathlib import Path

from ..provision import cached_build, conda_environment, conda_pins, run_command
from ..storage import safe_path, tree_files

COMMIT = '13b6ed451a796bacd75320cd59acac788826a891'
REPOSITORY = 'https://github.com/jodyphelan/tbdb.git'


def validate_database(path, expected=COMMIT, *, flat=False):
    path = safe_path(path)
    variables = json.loads((path / ('tbdb.variables.json' if flat else 'variables.json')).read_text())
    commit = variables.get('version', {}).get('commit', '')
    if commit not in (expected, expected[:8]):
        raise ValueError(f'TB-Profiler: нужна база {expected[:8]}, обнаружена {commit!r} в {path}')
    files = variables.get('files', {})
    required = {'ref', 'json_db'} if flat else {'ref', 'json_db', 'snpEff_config'}
    if not isinstance(files, dict) or not required <= files.keys():
        raise ValueError(f'Неполная база TB-Profiler: {path}')
    for value in files.values():
        if not isinstance(value, str):
            raise ValueError(f'Некорректный файл TB-Profiler: {value!r}')
        member = safe_path(path / value)
        if not member.is_relative_to(path) or not member.is_file():
            raise ValueError(f'Отсутствует файл TB-Profiler: {member}')
    if not Path(str(path / files['ref']) + '.fai').is_file():
        raise ValueError(f'Не подготовлен индекс референса TB-Profiler: {path}')
    if flat and not (path / 'snpeff/snpEff.config').is_file():
        raise ValueError(f'Отсутствует конфигурация SnpEff в {path}')
    return tree_files(path)


def prepare(config, environment, *, create=False, progress=None):
    expected = config['conda'].get('version_profile', {}).get('tbdb', COMMIT)
    version = environment.get('tool_versions', {}).get('tb-profiler')
    if environment['profile'] == 'conda':
        version = conda_pins(config, 'profiler').get('tb-profiler', version)
    flat = version in ('6.6.3', '6.6.4', '6.6.5')
    layout = {'flat': True} if flat else {}
    explicit = config['pipeline']['profiler_db']
    if explicit:
        path = Path(explicit)
        return dict(path=str(path), commit=expected, files=validate_database(path, expected, flat=flat), **layout)
    if environment['profile'] == 'docker':
        # Images are immutable by ID. Verify their embedded database in the
        # actual result; a different commit fails instead of passing silently.
        return dict(commit=expected, embedded=True)
    recipe = dict(version=1, repository=REPOSITORY, commit=expected, environment=environment)

    relative = 'flat' if flat else 'source/tbdb'

    def build(path, log, fd):
        git = shutil.which('git')
        if not git:
            raise ValueError('Для подготовки закреплённой tbdb нужен git в PATH')
        source = path / 'source'
        source.mkdir(parents=True)
        env = dict(os.environ, GIT_TERMINAL_PROMPT='0', PYTHONNOUSERSITE='1')
        timeout = config['conda']['timeout']
        for args in ([git, 'init', '-q'], [git, 'fetch', '--depth', '1', REPOSITORY, expected],
                     [git, 'checkout', '--detach', 'FETCH_HEAD']):
            run_command(args, source, env, log, timeout, fd, progress)
        actual = subprocess.check_output([git, 'rev-parse', 'HEAD'], cwd=source, text=True, timeout=30).strip()
        if actual != expected:
            raise ValueError(f'Неверный commit tbdb: {actual}')
        # Older releases index on --load and write <prefix>.variables.json.
        # Always direct their writes into this cache build, outside the Conda prefix.
        index_args = ['--load', '--db_dir', str(path / relative)] if flat else ['--create_index']
        command = ['tb-profiler', 'create_db', '--prefix', 'tbdb', '--csv', 'mutations.csv',
                   '--watchlist', 'watchlist.csv', *index_args, '--db_commit', expected[:8]]
        prefix = environment.get('conda_prefix')
        if prefix:
            env = conda_environment(prefix, env)
        command[0] = environment['executables']['tb-profiler']['path']
        run_command(command, source, env, log, timeout, fd, progress)

    info = cached_build(config, 'databases', recipe, build,
                        lambda path: validate_database(path / relative, expected, flat=flat), create=create, progress=progress)
    return dict(path=str(Path(info['path']) / relative), commit=expected, files=info['validation'], **layout)
