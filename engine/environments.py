"""Inspect tool identity; optionally prepare pinned Conda environments and tbdb."""
from __future__ import annotations

import json
import os
import re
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


def check_ismapper_samtools(info, env):
    """Match ISMapper's own startup probe: SAMtools help on stderr, without arguments."""
    expected = Path(info['conda_prefix']) / 'bin/samtools'
    command = shutil.which(env.get('SAMTOOLS', 'samtools'), path=env['PATH'])
    if not command or not expected.is_file() or Path(command).resolve() != expected.resolve():
        raise ValueError(f'ISMapper: нужен SAMtools из {expected}; проверьте conda_prefix и SAMTOOLS')
    try:
        proc = subprocess.run([command], stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                              stderr=subprocess.PIPE, timeout=30, env=env)
        stderr = proc.stderr.decode('utf-8')
    except (OSError, UnicodeError, subprocess.TimeoutExpired) as exc:
        raise ValueError(f'ISMapper: не удалось проверить {command}: {exc}') from exc
    # A working SAMtools prints its usage and exits 1. A broken dynamic loader
    # exits 127; ismap --version alone never detects that failure.
    version = re.search(r'^Version:[ \t]+([01]\.\d+[^\s]*)', stderr, re.MULTILINE)
    if proc.returncode not in (0, 1) or not version:
        raise ValueError(f'ISMapper: {command}, код {proc.returncode}, нет ожидаемого ответа Version: '
                         f'{stderr.strip()[:400]}. Используйте штатный рецепт или совместимый conda_prefix.')
    info['executables']['samtools'] = dict(path=command, sha256=digest(expected.resolve()))
    info['tool_versions']['samtools'] = version[1]


def inspect(config, specs, *, create=False, progress=None):
    result = {}
    specs = list(specs)

    def conda(name):
        return config['environments'][name].get('profile', config['profile']) == 'conda'

    has_bwa = any(s.get('adapter') and s['environment'] == 'bwa' and s['enabled'] for s in specs)
    bwa_conda = has_bwa and conda('bwa') and conda('samtools')
    streamed_sort = bwa_conda and any(s.get('adapter') == 'mapping' and s['enabled'] for s in specs)
    if streamed_sort and not any(s['environment'] == 'samtools' and s['enabled'] for s in specs):
        specs.append({'environment': 'samtools', 'adapter': 'samtools_stats', 'enabled': True})
    for spec in specs:
        name = spec['environment']
        if name in result or not spec['enabled'] or (spec.get('report') and config['reports']['skip']):
            continue
        definition = config['environments'][name]
        profile = definition.get('profile', config['profile'])
        info = dict(profile=profile)
        if profile == 'docker':
            image = definition.get('image')
            if not image or (':' not in image and '@sha256:' not in image) or image.endswith(':latest'):
                raise ValueError(f'{name}: нужен подготовленный Docker image с фиксированным tag/digest')
            docker = shutil.which('docker')
            if not docker:
                raise ValueError('Docker недоступен в PATH')
            try:
                metadata = json.loads(probe([docker, 'image', 'inspect', image]))[0]
            except ValueError as exc:
                action = (f'bash build-docker-images.sh engine {name}' if image.startswith('tb-lite/engine-')
                          else f'Подготовьте образ {image}')
                raise ValueError(f'{exc}\nДля подготовки образа {image}: {action}') from exc
            info.update(image=image, image_id=metadata['Id'], python=definition.get('executable') or 'python3', docker=docker)
            if spec.get('adapter'):
                from .docker_images import validate_image
                contract = validate_image(name, image, metadata['Config'].get('Labels') or {}, config['tools'])
                if contract:
                    info['docker_lock_sha256'] = contract
            # Image identity is verified without launching or downloading a container.
            info['version'] = metadata['Id']
        else:
            if profile == 'conda':
                from .provision import conda_prefix
                pins = None
                if name == 'spotyping' and spec.get('adapter'):
                    from .spotyping_runtime import primary_pins
                    pins = primary_pins(config, definition)
                prefix, preparation = conda_prefix(config, name, definition, create=create, progress=progress, pins=pins)
                if preparation:
                    info['preparation'] = preparation
                executable = (definition.get('executable') or '/bin/bash') if spec.get('adapter') else str(Path(prefix) / 'bin/python')
                info['conda_prefix'] = str(Path(prefix).resolve())
                info['conda_packages'] = {p.name: digest(p) for p in sorted((Path(prefix) / 'conda-meta').glob('*.json'))}
            else:
                executable = definition.get('executable') or sys.executable
            executable = shutil.which(executable)
            if not executable:
                raise ValueError(f'{name}: интерпретатор не найден')
            info.update(python=executable, version=probe([executable, '--version']))
            if profile == 'conda' and spec.get('adapter'):
                info['python'] = definition.get('executable') or str(Path(prefix) / 'bin/python')
            info['executable_sha256'] = digest(Path(executable).resolve())
        result[name] = info
        if spec.get('adapter') and profile in ('local', 'conda'):
            from .scientific.catalog import TOOLS
            from .scientific.commands import VERSIONS
            from .config import ROOT
            environment = dict(os.environ)
            if info.get('conda_prefix'):
                from .provision import conda_environment
                environment = conda_environment(info['conda_prefix'], environment)
            path = environment.get('PATH', '')
            path = str(ROOT / 'bin') + ':' + path
            environment['PATH'] = path
            info['executables'] = {}
            tools = ('bwa',) if name == 'bwa' and bwa_conda else TOOLS.get(name, ())
            # Reject incomplete Conda prefixes even if a different host binary is on PATH.
            lookup = (str(ROOT / 'bin') + os.pathsep + str(Path(info['conda_prefix']) / 'bin')
                      if profile == 'conda' else path)
            for tool in tools:
                executable = shutil.which(tool, path=lookup)
                if tool == 'SnpSift' and not executable:
                    executable = shutil.which('snpSift', path=lookup)
                if not executable:
                    raise ValueError(f'{name}: необходимая программа не найдена: {tool}')
                info['executables'][tool] = dict(path=executable, sha256=digest(Path(executable).resolve()))
            if name == 'spotyping' and profile == 'conda':
                from .spotyping_runtime import inspect_runtime
                inspect_runtime(config, definition, info, create, progress)
            elif name in VERSIONS:
                program, command_text = VERSIONS[name]
                info['tool_versions'] = {program: probe(['bash', '-c', '( ' + command_text + ' ) || true'], environment)}
            if name == 'ismapper' and profile == 'conda':
                check_ismapper_samtools(info, environment)
            import shlex
            for program, command_text in ({'SnpSift': shlex.quote(info['executables']['SnpSift']['path']) + ' -version 2>&1'} if name == 'ann_table' else
                                           {'picard': 'picard MarkDuplicates --version 2>&1'} if name == 'picard' else {}).items():
                info.setdefault('tool_versions', {})[program] = probe(['bash', '-c', '( ' + command_text + ' ) || true'], environment)
            # Java launchers can remain unchanged while their JAR is replaced.
            # Hash their conventional adjacent installations in prepared local/Conda envs.
            if name in ('ann_table', 'picard', 'snpeff'):
                jars = set()
                for entry in info['executables'].values():
                    executable = Path(entry['path']).resolve()
                    candidates = [executable.parent]
                    if info.get('conda_prefix'):
                        candidates.append(Path(info['conda_prefix']) / 'share')
                    for directory in candidates:
                        for pattern in ('*picard*.jar', '*snpEff*.jar', '*SnpSift*.jar', 'picard*/*.jar', 'snpeff*/*.jar', 'snpsift*/*.jar'):
                            jars.update(directory.glob(pattern))
                info['java_artifacts'] = {str(path): digest(path) for path in sorted(jars) if path.is_file()}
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
            from .provision import conda_environment
            environment = conda_environment(info['conda_prefix'], environment)
        info.setdefault('tools', {})[spec['name']] = probe(command, environment)
    if streamed_sort:
        # Keep the second executable, package inventory and prefix in the
        # mapping fingerprint (also covers resume and batch checkpoints).
        peer = result['samtools']
        executable = Path(peer['conda_prefix']) / 'bin/samtools'
        if not executable.is_file() or not os.access(executable, os.X_OK):
            raise ValueError(f'В выбранном префиксе нет исполняемого SAMtools: {executable}')
        result['bwa']['sort_environment'] = peer
    if 'profiler' in result and config['workflow'] not in ('demo', 'custom'):
        from .scientific.tbdb import prepare
        result['profiler']['tbdb'] = prepare(config, result['profiler'], create=create, progress=progress)
    return result


def command(task, argv, config, environment):
    if environment['profile'] != 'docker':
        return argv
    from .config import ROOT
    mounts = {str(ROOT): 'ro'}
    if config.get('input'):
        mounts[str(Path(config['input']).resolve().parent)] = 'ro'
    for path in task.module.get('external', []) + getattr(task, 'external_inputs', []) + task.item.get('reads', []) + ([task.item['vcf']] if task.item.get('vcf') else []):
        path = Path(path).resolve()
        mounts[str(path if path.is_dir() else path.parent)] = 'ro'
    if config.get('pipeline', {}).get('input_dir'):
        mounts[config['pipeline']['input_dir']] = 'ro'
    mounts[config['outdir']] = 'rw'
    if environment.get('tbdb', {}).get('path'):
        mounts[environment['tbdb']['path']] = 'ro'
    # A parent bind already exposes its descendants. Preserve nested RW overrides
    # and resolved targets outside input_dir, without O(samples) redundant mounts.
    compact = {}
    for path, mode in sorted(mounts.items(), key=lambda entry: (len(Path(entry[0]).parts), entry[0])):
        parent_mode = next((compact[str(parent)] for parent in Path(path).parents if str(parent) in compact), None)
        if parent_mode != mode:
            compact[path] = mode
    mounts = compact
    docker = [environment['docker'], 'run', '--rm', '--pull=never',
              '--network=bridge' if task.module.get('network') else '--network=none',
              '--name', task.container_name, '--label', 'tb-lite.engine=true',
              '--user', f'{os.getuid()}:{os.getgid()}',
              '--cpus', str(task.cpus), '--memory', str(task.memory), '--memory-swap', str(task.memory)]
    for path, mode in mounts.items():
        if ':' in path or ',' in path:
            raise ValueError(f'Путь Docker mount содержит разделитель: {path}')
        docker += ['-v', f'{path}:{path}:{mode}']
    for variable in ('TMPDIR', 'TMP', 'TEMP'):
        docker += ['-e', f'{variable}={task.work / "tmp"}']
    docker += ['-e', f'OMP_NUM_THREADS={task.cpus}', '-e', f'OPENBLAS_NUM_THREADS={task.cpus}',
               '-e', f'HOME={task.work / "tmp"}']
    if task.module['environment'] in ('snpeff', 'profiler'):
        docker += ['-e', '_JAVA_OPTIONS=-Xlog:perf+memops=off']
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
        from .worker import remove_container
        remove_container([docker, 'rm', '-f', name])
        guard.unlink()
