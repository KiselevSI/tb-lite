"""One supervised process group per task; argv only, no shell interpolation."""
from __future__ import annotations

import ctypes
import hashlib
import os
import signal
import subprocess
import sys
from pathlib import Path

from . import environments
from .config import ROOT
from .storage import atomic_json, safe_path


def _parent_death_signal(parent):
    if sys.platform == 'linux':
        if ctypes.CDLL(None, use_errno=True).prctl(1, signal.SIGTERM) != 0:
            raise OSError(ctypes.get_errno(), 'prctl(PR_SET_PDEATHSIG)')
        if os.getppid() != parent:
            os.kill(os.getpid(), signal.SIGTERM)


def task_slug(key):
    return hashlib.sha256(key.encode()).hexdigest()


def start(task, config, tasks, env_info, run_work, logs, lock_fds=()):
    task.work = run_work / task_slug(task.key) / str(task.attempt)
    task.work.mkdir(parents=True)
    metadata = task.work / '.engine'
    metadata.mkdir()
    (task.work / 'tmp').mkdir()
    inputs = {}
    for alias, source in task.module['inputs'].items():
        producer, output = source.split('.')
        inputs[alias] = [tasks[key].artifacts[output]['path'] for key in task.needs
                         if tasks[key].module['name'] == producer and output in tasks[key].artifacts]
        if not inputs[alias] and not task.module.get('join'):
            raise ValueError(f'{task.key}: отсутствует обязательный вход {alias}')
    for name, value in (('record', task.item), ('inputs', inputs), ('settings', config['settings'])):
        atomic_json(metadata / f'{name}.json', value)
    values = dict(root=str(ROOT), work=str(task.work), outdir=config['outdir'], item=task.item['id'],
                  attempt=str(task.attempt), python=env_info['python'],
                  record=str(metadata / 'record.json'), inputs=str(metadata / 'inputs.json'),
                  settings=str(metadata / 'settings.json'))
    if task.module.get('adapter'):
        from .scientific.commands import prepare
        argv = prepare(task, config, tasks, env_info)
    else:
        argv = [arg.format_map(values) for arg in task.module['command']]
    task.container_name = 'tb-lite-' + run_work.name.lower() + '-' + task_slug(task.key)[:16] + f'-{task.attempt}'
    argv = environments.command(task, argv, config, env_info)
    worker_config = dict(argv=argv, locks=list(lock_fds), parent=os.getpid(),
                         cleanup=[env_info['docker'], 'rm', '-f', task.container_name] if env_info['profile'] == 'docker' else None,
                         cleanup_guard=None, failure=str(metadata / 'supervisor-failure.json'))
    if config['benchmark']['enabled']:
        worker_config['measure'] = dict(output=str(metadata / 'usage.json'), interval=config['benchmark']['interval'],
                                       docker=env_info.get('docker') if env_info['profile'] == 'docker' else None,
                                       container=task.container_name)
    task.cleanup_guard = None
    if env_info['profile'] == 'docker':
        guard = safe_path(Path(config['outdir']) / '.tb-lite/cleanup' / (task.container_name + '.json'))
        atomic_json(guard, dict(name=task.container_name, image_id=env_info['image_id']))
        worker_config['cleanup_guard'] = str(guard)
        task.cleanup_guard = guard
    atomic_json(metadata / 'command.json', worker_config)
    task.log_path = logs / f'{task_slug(task.key)}.{task.attempt}.log'
    task.log = task.log_path.open('x')
    environment = dict(os.environ, TMPDIR=str(task.work / 'tmp'), TMP=str(task.work / 'tmp'), TEMP=str(task.work / 'tmp'),
                       OMP_NUM_THREADS=str(task.cpus), OPENBLAS_NUM_THREADS=str(task.cpus),
                       PYTHONDONTWRITEBYTECODE='1')
    if env_info.get('conda_prefix'):
        environment['PATH'] = env_info['conda_prefix'] + '/bin:' + environment.get('PATH', '')
        environment['CONDA_PREFIX'] = env_info['conda_prefix']
    parent = os.getpid()
    try:
        task.process = subprocess.Popen([sys.executable, ROOT / 'engine/worker.py', metadata / 'command.json'],
                                        cwd=task.work, env=environment, stdout=task.log, stderr=subprocess.STDOUT,
                                        start_new_session=True, pass_fds=tuple(lock_fds),
                                        preexec_fn=lambda: _parent_death_signal(parent))
    except BaseException:
        task.log.close()
        raise


def stop(task):
    if task.process is None:
        return
    try:
        os.killpg(task.process.pid, signal.SIGTERM)
    except ProcessLookupError:
        pass
    try:
        task.process.wait(timeout=35)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(task.process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        task.process.wait(timeout=3)
    if task.log:
        task.log.close()
