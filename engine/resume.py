"""Content-addressed input, declared code, environment and dependency validation."""
import hashlib
import json
from pathlib import Path

from .config import ROOT
from .storage import digest, valid_artifacts
from .checkpoint_compat import compatible_digest


def code_signature():
    # UI/telemetry changes do not invalidate scientific work.
    return {name: script_digest('engine/' + name) for name in
            ('config.py', 'model.py', 'resources.py', 'scheduler.py', 'executor.py', 'worker.py', 'environments.py', 'storage.py', 'resume.py')}


def script_digest(name):
    checksum = digest(ROOT / name)
    return compatible_digest(name, checksum)


def fingerprint(task, config, tasks, environment, code, input_hash, *, script_hash=script_digest):
    module = {k: v for k, v in task.module.items() if k not in ('label', 'group')}
    scripts = {str((ROOT / p).resolve()): script_hash(p) for p in module.get('code', [])}
    # Pruning is a storage lifecycle event, not a change to the output content.
    dependencies = {key: {'fingerprint': tasks[key].fingerprint,
                          'artifacts': {name: {k: v for k, v in artifact.items() if k != 'pruned'}
                                        for name, artifact in tasks[key].artifacts.items()}}
                    for key in task.needs}
    payload = dict(module=module, item=task.item, settings=config['settings'], environment=environment,
                   code=code, scripts=scripts, input=input_hash, dependencies=dependencies)
    if task.module.get('adapter'):
        if hasattr(input_hash, 'for_task'):
            input_hash.for_task(task)
        payload['scientific'] = {key: value for key, value in config['pipeline'].items() if key != 'resume_from'}
        direct = set(task.module.get('external', []) + task.item.get('reads', []) + task.item.get('vcfs', []))
        if task.item.get('vcf'):
            direct.add(task.item['vcf'])
        payload['input'] = {path: input_hash[path] for path in sorted(direct)}
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()


def restore(task, previous, *, checks=None, result_cache=None):
    if previous and previous['status'] in ('success', 'restored') and previous['fingerprint'] == task.fingerprint:
        artifacts = previous['artifacts']
        if set(artifacts) != set(task.module['outputs']):
            return False
        valid = (result_cache.valid(task.key, artifacts, checks) if result_cache is not None
                 else valid_artifacts(artifacts, checks=checks))
        if valid:
            task.artifacts = previous['artifacts']
            task.state = 'restored'
            return True
    return False
