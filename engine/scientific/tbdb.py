"""Build and validate the exact TB-Profiler database used by the legacy run."""
import json
import os
import shutil
import subprocess
from pathlib import Path

from ..provision import cached_build, conda_environment, run_command
from ..storage import safe_path, tree_files

COMMIT = '13b6ed451a796bacd75320cd59acac788826a891'
REPOSITORY = 'https://github.com/jodyphelan/tbdb.git'


def validate_database(path):
    path = safe_path(path)
    variables = json.loads((path / 'variables.json').read_text())
    commit = variables.get('version', {}).get('commit', '')
    if commit not in (COMMIT, COMMIT[:8]):
        raise ValueError(f'TB-Profiler: нужна база {COMMIT[:8]}, обнаружена {commit!r} в {path}')
    files = variables.get('files', {})
    if not files or not {'ref', 'json_db', 'snpEff_config'} <= files.keys():
        raise ValueError(f'Неполная база TB-Profiler: {path}')
    for value in files.values():
        if not isinstance(value, str):
            raise ValueError(f'Некорректный файл TB-Profiler: {value!r}')
        member = safe_path(path / value)
        if not member.is_relative_to(path) or not member.is_file():
            raise ValueError(f'Отсутствует файл TB-Profiler: {member}')
    if not Path(str(path / files['ref']) + '.fai').is_file():
        raise ValueError(f'Не подготовлен индекс референса TB-Profiler: {path}')
    return tree_files(path)


def prepare(config, environment, *, create=False, progress=None):
    explicit = config['pipeline']['profiler_db']
    if explicit:
        path = Path(explicit)
        return dict(path=str(path), commit=COMMIT, files=validate_database(path))
    if environment['profile'] == 'docker':
        # Images are immutable by ID. Verify their embedded database in the
        # actual result; a different commit fails instead of passing silently.
        return dict(commit=COMMIT, embedded=True)
    recipe = dict(version=1, repository=REPOSITORY, commit=COMMIT, environment=environment)

    def build(path, log, fd):
        git = shutil.which('git')
        if not git:
            raise ValueError('Для подготовки закреплённой tbdb нужен git в PATH')
        source = path / 'source'
        source.mkdir(parents=True)
        env = dict(os.environ, GIT_TERMINAL_PROMPT='0', PYTHONNOUSERSITE='1')
        timeout = config['conda']['timeout']
        for args in ([git, 'init', '-q'], [git, 'fetch', '--depth', '1', REPOSITORY, COMMIT],
                     [git, 'checkout', '--detach', 'FETCH_HEAD']):
            run_command(args, source, env, log, timeout, fd, progress)
        actual = subprocess.check_output([git, 'rev-parse', 'HEAD'], cwd=source, text=True, timeout=30).strip()
        if actual != COMMIT:
            raise ValueError(f'Неверный commit tbdb: {actual}')
        command = ['tb-profiler', 'create_db', '--prefix', 'tbdb', '--csv', 'mutations.csv',
                   '--watchlist', 'watchlist.csv', '--create_index', '--db_commit', COMMIT[:8]]
        prefix = environment.get('conda_prefix')
        if prefix:
            env = conda_environment(prefix, env)
        command[0] = environment['executables']['tb-profiler']['path']
        run_command(command, source, env, log, timeout, fd, progress)

    info = cached_build(config, 'databases', recipe, build,
                        lambda path: validate_database(path / 'source/tbdb'), create=create, progress=progress)
    return dict(path=str(Path(info['path']) / 'source/tbdb'), commit=COMMIT, files=info['validation'])
