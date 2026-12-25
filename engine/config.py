"""Strict YAML loading and CLI > user > machine profile > defaults precedence."""
from __future__ import annotations

import copy
import math
import re
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
STRATEGIES = {"terminate", "ignore", "retry", "retry_ignore", "retry_terminate"}


class ConfigError(ValueError):
    pass


class UniqueLoader(yaml.SafeLoader):
    pass


def _mapping(loader, node, deep=False):
    result = {}
    for key_node, value_node in node.value:
        key = loader.construct_object(key_node, deep=deep)
        if not isinstance(key, str) or key in result:
            raise ConfigError(f"YAML: повторный или нестроковый ключ {key!r}")
        result[key] = loader.construct_object(value_node, deep=deep)
    return result


UniqueLoader.add_constructor(yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG, _mapping)


def read_yaml(path):
    try:
        data = yaml.load(Path(path).read_text(encoding="utf-8"), Loader=UniqueLoader)
    except (OSError, yaml.YAMLError) as exc:
        raise ConfigError(f"Не удалось прочитать YAML {path}: {exc}") from exc
    if not isinstance(data, dict):
        raise ConfigError(f"{path}: ожидается YAML mapping")
    return data


def merge(base, update, path=()):
    result = copy.deepcopy(base)
    for key, value in update.items():
        field = (*path, key)
        # A generated Conda selection replaces the preceding one on resume.
        if field != ('conda', 'version_profile') and isinstance(value, dict) and isinstance(result.get(key), dict):
            result[key] = merge(result[key], value, field)
        else:
            result[key] = copy.deepcopy(value)
    return result


def size_bytes(value):
    if type(value) is int and value >= 0:
        return value
    match = re.fullmatch(r"(\d+(?:\.\d+)?)\s*(B|[KMGT](?:I?B)?)?", str(value).upper())
    if not match:
        raise ConfigError(f"Неверный размер {value!r}; примеры: 512MB, 2GB")
    number, unit = match.groups()
    amount = float(number) * 1024 ** ("BKMGT".index((unit or "B")[0]))
    if not math.isfinite(amount):
        raise ConfigError(f"Слишком большой размер: {value!r}")
    return int(amount)


def positive(value, name, zero=False):
    if type(value) is not int or value < (0 if zero else 1):
        raise ConfigError(f"{name}: нужно {'неотрицательное' if zero else 'положительное'} целое")


def _keys(data, template, prefix=""):
    for key, value in data.items():
        if key not in template:
            raise ConfigError(f"Неизвестная настройка: {prefix}{key}")
        if isinstance(template[key], dict) and key not in ("settings", "environments") and prefix + key not in ('conda.version_profile', 'pipeline.resources', 'tools.versions', 'tools.environment_versions', 'tools.options'):
            if not isinstance(value, dict):
                raise ConfigError(f"{prefix}{key}: ожидается mapping")
            _keys(value, template[key], f"{prefix}{key}.")


def validate(config):
    conda = config['conda']
    if conda['cache'] not in ('shared', 'run'):
        raise ConfigError('conda.cache: shared или run')
    if conda['cache_dir'] is not None and (not isinstance(conda['cache_dir'], str) or not conda['cache_dir']):
        raise ConfigError('conda.cache_dir: нужен непустой путь')
    if not isinstance(conda['executable'], str) or not conda['executable']:
        raise ConfigError('conda.executable: нужна программа conda')
    positive(conda['timeout'], 'conda.timeout')
    for key in ('profile', 'workflow', 'machine_profile'):
        if not isinstance(config[key], str):
            raise ConfigError(f'{key}: нужна строка')
    if config["profile"] not in ("local", "conda", "docker"):
        raise ConfigError("profile: local, conda или docker (это окружение, не машина)")
    if config["workflow"] not in ("demo", "custom", "wgs", "annotation", "matrix", "reports", "snp-db"):
        raise ConfigError("workflow: wgs, annotation, matrix, reports, snp-db, demo или custom")
    resources = config["resources"]
    positive(resources["max_cpus"], "max_cpus")
    if resources["max_jobs"] is not None:
        positive(resources["max_jobs"], "max_jobs")
    resources["max_memory"] = size_bytes(resources["max_memory"])
    positive(resources["max_memory"], "max_memory")
    if config["storage"]["batch_verify"] not in ("auto", "full"):
        raise ConfigError("storage.batch_verify: auto или full")
    positive(config["storage"]["hash_workers"], "storage.hash_workers")
    config["storage"]["min_free_disk"] = size_bytes(config["storage"]["min_free_disk"])
    if not isinstance(config["errors"]["strategy"], str) or config["errors"]["strategy"] not in STRATEGIES:
        raise ConfigError(f"error strategy: {', '.join(sorted(STRATEGIES))}")
    positive(config["errors"]["max_retries"], "max_retries", zero=True)
    if config["display"]["mode"] not in ("auto", "compact", "detailed"):
        raise ConfigError("progress: auto, compact или detailed")
    for section, key in (("display", "refresh_interval"), ("benchmark", "interval")):
        value = config[section][key]
        if type(value) not in (int, float) or not math.isfinite(value) or value <= 0:
            raise ConfigError(f"{section}.{key}: нужно положительное число")
    for section, key in (("display", "enabled"), ("display", "colors"), ("storage", "keep_temp"),
                         ("benchmark", "enabled"), ("reports", "skip")):
        if type(config[section][key]) is not bool:
            raise ConfigError(f"{section}.{key}: нужен boolean")
    for key in ("input", "outdir", "stage_file"):
        if config[key] is not None and not isinstance(config[key], str):
            raise ConfigError(f"{key}: нужен путь")
    if not config["stage_file"]:
        raise ConfigError("stage_file обязателен")
    for key in ("settings", "environments"):
        if not isinstance(config[key], dict):
            raise ConfigError(f"{key}: ожидается mapping")
    for name, env in config["environments"].items():
        if not isinstance(env, dict) or set(env) - {"executable", "conda_prefix", "environment_file", "image", "profile"}:
            raise ConfigError(f"Некорректное окружение {name}")
        if any(v is not None and not isinstance(v, str) for v in env.values()):
            raise ConfigError(f"{name}: значения окружения должны быть строками")
    from . import tool_settings
    tool_settings.validate(config)
    return config


def load_config(user_path=None, overrides=None, saved=None):
    defaults = read_yaml(ROOT / "config/defaults.yaml")
    user = read_yaml(user_path) if user_path else {}
    overrides = overrides or {}
    for layer in (user, overrides, saved or {}):
        _keys(layer, defaults)
    machine = overrides.get("machine_profile", user.get("machine_profile", (saved or defaults)["machine_profile"]))
    if machine not in ("local", "cluster"):
        raise ConfigError("machine_profile: local или cluster")
    config = merge(defaults, read_yaml(ROOT / "config/profiles" / f"{machine}.yaml"))
    config = merge(config, saved or {})
    if user.get("stage_file") and isinstance(user["stage_file"], str):
        user["stage_file"] = str((Path(user_path).resolve().parent / user["stage_file"]).resolve())
    user_environments = user.get('environments', {})
    if isinstance(user_environments, dict):
        for definition in user_environments.values():
            if isinstance(definition, dict) and isinstance(definition.get('environment_file'), str):
                definition['environment_file'] = str((Path(user_path).resolve().parent / definition['environment_file']).resolve())
    config = merge(merge(config, user), overrides)
    if config['workflow'] not in ('demo', 'custom'):
        from .scientific.inputs import configure
        configure(config)
    validate(config)
    for key in ("input", "outdir", "stage_file"):
        if config[key]:
            base = ROOT if key == "stage_file" else Path.cwd()
            # Keep raw paths until safe_path checks every symlink component, including before '..'.
            config[key] = str((base / config[key]).absolute())
    for definition in config['environments'].values():
        if definition.get('environment_file'):
            definition['environment_file'] = str((ROOT / definition['environment_file']).absolute())
    if config['conda']['cache_dir']:
        # Persist an absolute path for resume from another working directory;
        # keep symlink components for the managed cache's safe_path check.
        config['conda']['cache_dir'] = str(Path(config['conda']['cache_dir']).expanduser().absolute())
    return validate(config)
