"""Resolve SpoTyping's Python 2 interpreter independently from its BLAST tools."""
import os
import re
from pathlib import Path
import subprocess

from .config import ROOT
from .provision import conda_environment, conda_pins, conda_prefix
from .storage import digest

RECIPE = ROOT / 'environments/conda/spotyping/environment.yaml'
BLAST_TOOLS = ('blastn', 'makeblastdb')


def managed_pair(definition):
    source = definition.get('environment_file')
    return bool(source and not definition.get('conda_prefix') and Path(source).resolve() == RECIPE)


def primary_pins(config, definition):
    pins = conda_pins(config, 'spotyping')
    python = pins.get('python')
    if python and not re.fullmatch(r'2\.7(?:\.\d+)?', python):
        raise ValueError(f'SpoTyping 2.1: нужен Python 2.7, запрошен {python}')
    if managed_pair(definition):
        pins.pop('blast', None)  # Actual BLAST tools are resolved in a separate prefix.
    return pins


def banner(args, env):
    try:
        proc = subprocess.run(args, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              timeout=30, text=True, errors='replace')
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise ValueError(f'SpoTyping: не удалось проверить {args[0]}: {exc}') from exc
    if proc.returncode or not proc.stdout.strip():
        raise ValueError(f'SpoTyping: проверка {args[0]} завершилась с кодом {proc.returncode}: {proc.stdout.strip()}')
    return proc.stdout.strip()


def owned_executable(prefix, name):
    path = prefix / 'bin' / name
    if not path.is_file() or not os.access(path, os.X_OK):
        raise ValueError(f'SpoTyping: отсутствует {path}')
    return path


def inspect_runtime(config, definition, info, create, progress):
    prefix = Path(info['conda_prefix'])
    env = conda_environment(prefix)
    python = owned_executable(prefix, 'python')
    version = banner([python, '-c', 'import sys; sys.stdout.write(sys.version.split()[0])'], env)
    if not version.startswith('2.7.'):
        raise ValueError(f'SpoTyping 2.1: нужен Python 2.7, обнаружен {version} в {prefix}. '
                         'Используйте штатный рецепт или укажите совместимый conda_prefix.')
    program = owned_executable(prefix, 'SpoTyping.py')
    tool = banner([program, '--version'], env)
    match = re.search(r'^SpoTyping(?:\.py)?\s+(?:version\s+)?v?([0-9][\w.]*)\s*$', tool, re.M | re.I)
    if not match:
        raise ValueError(f'SpoTyping: неожиданный ответ на --version: {tool[:200]}')
    # External prefixes and custom recipes supply the whole stack themselves.
    blast = prefix
    if managed_pair(definition):
        pins = conda_pins(config, 'spotyping')
        for key in ('python', 'spotyping'):
            pins.pop(key, None)  # Owned by the script prefix.
        blast, receipt = conda_prefix(config, 'spotyping', {'environment_file': str(RECIPE.with_name('blast.yaml'))},
                                      create=create, progress=progress, pins=pins)
        info['blast_environment'] = dict(prefix=str(blast), preparation=receipt)
    versions = {'SpoTyping': match[1], 'python': version}
    info['executables']['python'] = dict(path=str(python), sha256=digest(python.resolve()))
    for name in BLAST_TOOLS:
        path = owned_executable(blast, name)
        output = banner([path, '-version'], conda_environment(blast))
        match = re.search(rf'^{name}:\s*([0-9][^\s]*)', output, re.M)
        if not match:
            raise ValueError(f'SpoTyping: неожиданный ответ {name} -version: {output[:200]}')
        versions[name] = match[1]
        info['executables'][name] = dict(path=str(path), sha256=digest(path.resolve()))
    info['tool_versions'] = versions
