"""Prepared local/Conda/Docker environments. Never create envs or pull images."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

from .storage import digest


def probe(argv, env=None):
    result = subprocess.run(argv, capture_output=True, text=True, timeout=30, env=env)
    if result.returncode:
        raise ValueError(f'Проверка окружения завершилась {result.returncode}: {result.stderr.strip()}')
    return result.stdout.strip()


def inspect(config, specs):
    result = {}
    for spec in specs:
        name = spec['environment']
        if name in result or not spec['enabled'] or (spec.get('report') and config['reports']['skip']):
            continue
        definition = config['environments'][name]
        profile = config['profile']
        info = dict(profile=profile)
        if profile == 'docker':
            image = definition.get('image')
            if not image or (':' not in image and '@sha256:' not in image) or image.endswith(':latest'):
                raise ValueError(f'{name}: нужен подготовленный Docker image с фиксированным tag/digest')
            docker = shutil.which('docker')
            if not docker:
                raise ValueError('Docker недоступен в PATH')
            metadata = json.loads(probe([docker, 'image', 'inspect', image]))[0]
            info.update(image=image, image_id=metadata['Id'], python=definition.get('executable') or 'python3', docker=docker)
            # Image identity is verified without launching or downloading a container.
            info['version'] = metadata['Id']
        else:
            if profile == 'conda':
                prefix = definition.get('conda_prefix')
                if not prefix or not (Path(prefix) / 'conda-meta').is_dir():
                    raise ValueError(f'{name}: укажите существующий environments.{name}.conda_prefix; создание среды отключено')
                executable = str(Path(prefix) / 'bin/python')
                info['conda_prefix'] = str(Path(prefix).resolve())
                info['conda_packages'] = {p.name: digest(p) for p in sorted((Path(prefix) / 'conda-meta').glob('*.json'))}
            else:
                executable = definition.get('executable') or sys.executable
            executable = shutil.which(executable)
            if not executable:
                raise ValueError(f'{name}: интерпретатор не найден')
            info.update(python=executable, version=probe([executable, '--version']))
            info['executable_sha256'] = digest(Path(executable).resolve())
        result[name] = info
    # Optional tool version commands are part of the environment signature.
    from .config import ROOT
    for spec in specs:
        if (not spec['enabled'] or (spec.get('report') and config['reports']['skip'])
                or not spec.get('version_command') or spec['environment'] not in result):
            continue
        info = result[spec['environment']]
        if info['profile'] == 'docker':
            raise ValueError('version_command в Docker пока не поддержан; используйте фиксированный image digest')
        values = {'python': info['python'], 'root': str(ROOT)}
        command = [arg.format_map(values) for arg in spec['version_command']]
        environment = dict(os.environ)
        if info.get('conda_prefix'):
            environment['PATH'] = info['conda_prefix'] + '/bin:' + environment.get('PATH', '')
            environment['CONDA_PREFIX'] = info['conda_prefix']
        info.setdefault('tools', {})[spec['name']] = probe(command, environment)
    return result


def command(task, argv, config, environment):
    if environment['profile'] != 'docker':
        return argv
    from .config import ROOT
    mounts = {str(ROOT): 'ro', str(Path(config['input']).parent): 'ro', config['outdir']: 'rw'}
    docker = [environment['docker'], 'run', '--rm', '--pull=never', '--network=none',
              '--name', task.container_name, '--label', 'tb-lite.engine=true',
              '--user', f'{os.getuid()}:{os.getgid()}',
              '--cpus', str(task.cpus), '--memory', str(task.memory), '--memory-swap', str(task.memory)]
    for path, mode in mounts.items():
        if ':' in path or ',' in path:
            raise ValueError(f'Путь Docker mount содержит разделитель: {path}')
        docker += ['-v', f'{path}:{path}:{mode}']
    for variable in ('TMPDIR', 'TMP', 'TEMP'):
        docker += ['-e', f'{variable}={task.work / "tmp"}']
    return docker + ['-w', str(task.work), environment['image_id'], *argv]


def recover_containers(out):
    """Only exact owned names with matching image and label; called under the output lock."""
    from .storage import safe_path
    import re
    directory = safe_path(out / '.tb-lite/cleanup')
    if not directory.exists():
        return
    for guard in directory.glob('*.json'):
        data = json.loads(safe_path(guard).read_text())
        name = data.get('name', '')
        if not re.fullmatch(r'tb-lite-[a-z0-9-]+', name) or guard.name != name + '.json':
            raise RuntimeError(f'Некорректная запись очистки: {guard}')
        docker = shutil.which('docker')
        if not docker:
            raise RuntimeError(f'Не подтверждена очистка {name}: Docker недоступен')
        result = subprocess.run([docker, 'container', 'inspect', name], capture_output=True, text=True, timeout=20)
        if result.returncode:
            if 'No such container' in result.stderr or 'No such object' in result.stderr:
                guard.unlink()
                continue
            raise RuntimeError(f'Не подтверждена очистка {name}: {result.stderr}')
        container = json.loads(result.stdout)[0]
        if container.get('Config', {}).get('Labels', {}).get('tb-lite.engine') != 'true' or container.get('Image') != data['image_id']:
            raise RuntimeError(f'Владелец контейнера {name} не подтверждён')
        result = subprocess.run([docker, 'rm', '-f', name], capture_output=True, text=True, timeout=20)
        if result.returncode:
            raise RuntimeError(f'Не подтверждена очистка {name}: {result.stderr}')
        guard.unlink()
