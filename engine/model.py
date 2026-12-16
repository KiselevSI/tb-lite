"""Validated module declarations and deterministic per-record DAG expansion."""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field
from pathlib import Path

from .config import ConfigError, STRATEGIES, positive, read_yaml, size_bytes

TERMINAL = {"success", "restored", "failed", "skipped", "blocked", "cancelled"}
GOOD = {"success", "restored"}
IDENTIFIER = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*\Z")


def relative_path(value):
    if not isinstance(value, str) or not value or Path(value).is_absolute() or any(
        part in ("", ".", "..") for part in value.split("/")
    ) or any(c in value for c in "\r\n\t\0"):
        raise ConfigError(f"Нужен безопасный относительный путь: {value!r}")
    return value


def modules(config):
    if config['workflow'] not in ('demo', 'custom'):
        from .scientific.graph import build
        return list({task.module['name']: task.module for task in build(config).values()}.values())
    data = read_yaml(config["stage_file"])
    if set(data) != {"modules"} or not isinstance(data["modules"], list) or not data["modules"]:
        raise ConfigError("stage_file должен содержать непустой список modules")
    required = {"name", "label", "group", "inputs", "outputs", "dependencies", "environment", "resources",
                "error_strategy", "publish", "enabled", "command"}
    optional = {"scope", "code", "max_retries", "skip_exit_codes", "report", "version_command"}
    result = {}
    for raw in data["modules"]:
        if not isinstance(raw, dict) or required - set(raw) or set(raw) - required - optional:
            raise ConfigError(f"Описание модуля: обязательные поля {sorted(required)}; неизвестные поля запрещены")
        module = dict(raw)
        name = module["name"]
        if not isinstance(name, str) or not IDENTIFIER.fullmatch(name) or name in result:
            raise ConfigError(f"Недопустимое или повторное имя модуля: {name}")
        for key in ("label", "group", "environment"):
            if not isinstance(module[key], str) or not module[key]:
                raise ConfigError(f"{name}.{key}: нужна строка")
        for key in ("enabled", "report"):
            if key in module and type(module[key]) is not bool:
                raise ConfigError(f"{name}.{key}: нужен boolean")
        for key in ("command", "dependencies", "code", "version_command"):
            if key in module and (not isinstance(module[key], list) or any(not isinstance(v, str) for v in module[key])):
                raise ConfigError(f"{name}.{key}: нужен список строк")
        if not module["command"]:
            raise ConfigError(f"{name}: пустая команда")
        if module.get("scope", "item") not in ("item", "cohort"):
            raise ConfigError(f"{name}: scope должен быть item или cohort")
        for key in ("inputs", "outputs", "publish", "resources"):
            if not isinstance(module[key], dict):
                raise ConfigError(f"{name}.{key}: нужен mapping")
        if set(module["resources"]) != {"cpus", "memory"}:
            raise ConfigError(f"{name}: resources требует cpus, memory")
        positive(module["resources"]["cpus"], f"{name}.cpus")
        module["resources"] = dict(module["resources"], memory=size_bytes(module["resources"]["memory"]))
        positive(module["resources"]["memory"], f"{name}.memory")
        if not isinstance(module["error_strategy"], str) or module["error_strategy"] not in STRATEGIES | {"inherit"}:
            raise ConfigError(f"{name}: неизвестная стратегия ошибок")
        if "max_retries" in module:
            positive(module["max_retries"], f"{name}.max_retries", zero=True)
        codes = module.get("skip_exit_codes", [])
        if not isinstance(codes, list) or any(type(c) is not int or c < 1 or c > 255 for c in codes):
            raise ConfigError(f"{name}: skip_exit_codes должны быть ненулевыми кодами выхода")
        if module["environment"] not in config["environments"]:
            raise ConfigError(f"{name}: неизвестное окружение")
        for alias, value in module["outputs"].items():
            if not IDENTIFIER.fullmatch(alias):
                raise ConfigError(f"{name}: недопустимое имя выхода {alias}")
            relative_path(value)
            if value.split('/')[0] in ('.engine', 'tmp'):
                raise ConfigError(f'{name}: output конфликтует с управляемым каталогом {value}')
        if len(set(module["outputs"].values())) != len(module["outputs"]):
            raise ConfigError(f"{name}: выходы должны иметь разные пути")
        for alias, pub in module["publish"].items():
            if alias not in module["outputs"] or not isinstance(pub, dict) or set(pub) != {"path", "policy"}:
                raise ConfigError(f"{name}: публикация требует известный output и path/policy")
            relative_path(pub["path"])
            if not isinstance(pub["policy"], str) or pub["policy"] not in ("keep", "temporary", "disabled"):
                raise ConfigError(f"{name}: policy должна быть keep, temporary или disabled")
            if pub["path"].split("/")[0] in {"logs", "benchmark", ".tb-lite", ".tb-lite-work", "configuration.yaml", "summary.txt", "versions.txt"}:
                raise ConfigError(f"{name}: конфликт со служебным путём")
        result[name] = module
    visited, visiting, ordered = set(), set(), []

    def visit(name):
        if name not in result:
            raise ConfigError(f"Неизвестная зависимость {name}")
        if name in visiting:
            raise ConfigError(f"Цикл зависимостей: {name}")
        if name in visited:
            return
        visiting.add(name)
        module = result[name]
        for dependency in module["dependencies"]:
            visit(dependency)
        for alias, source in module["inputs"].items():
            if not isinstance(source, str) or source.count(".") != 1:
                raise ConfigError(f"{name}: вход {alias} должен иметь вид module.output")
            producer, output = source.split(".")
            if producer not in module["dependencies"] or output not in result[producer]["outputs"]:
                raise ConfigError(f"{name}: вход {source} не объявлен в зависимостях")
        visiting.remove(name)
        visited.add(name)
        ordered.append(module)

    for name in result:
        visit(name)
    return ordered


@dataclass
class Task:
    key: str
    module: dict
    item: dict
    needs: tuple
    state: str = "pending"
    attempt: int = 0
    started: float = 0
    first_started: float = 0
    finished: float | None = None
    queued: float = 0
    exit_code: int | None = None
    reason: str = ""
    fingerprint: str = ""
    artifacts: dict = field(default_factory=dict)
    process: object = None
    work: Path | None = None
    log: object = None
    usage: dict = field(default_factory=dict)

    @property
    def cpus(self):
        return self.module["resources"]["cpus"]

    @property
    def memory(self):
        factor = max(1, self.attempt + (self.state == 'retry')) if self.module.get('memory_per_attempt') else 1
        return self.module["resources"]["memory"] * factor


def plan(config):
    if config['workflow'] not in ('demo', 'custom'):
        from .scientific.graph import build
        return build(config)
    specs = modules(config)
    if not config["input"]:
        raise ConfigError("Для плана и запуска нужен --input CSV с колонками id,value")
    with Path(config["input"]).open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames) or not {"id", "value"} <= set(reader.fieldnames):
            raise ConfigError("Демонстрационный вход требует колонки id,value; для WGS samplesheet используйте --workflow wgs")
        items = list(reader)
    ids = set()
    for item in items:
        identifier = item.get("id")
        if None in item or None in item.values() or not IDENTIFIER.fullmatch(identifier or "") or identifier in ids:
            raise ConfigError(f"Неполная строка или повторный/недопустимый id {identifier!r}")
        ids.add(identifier)
    if not items:
        raise ConfigError("Входной CSV пуст")
    tasks, by_module, destinations = {}, {}, set()
    for spec in specs:
        cohort = spec.get("scope") == "cohort"
        records = [{"id": "cohort", "value": ""}] if cohort else items
        by_module[spec["name"]] = []
        for item in records:
            dependencies = []
            for name in spec["dependencies"]:
                dependencies.extend(t.key for t in by_module[name] if cohort or t.item["id"] == item["id"] or t.module.get("scope") == "cohort")
            key = f"{spec['name']}:{item['id']}"
            task = Task(key, spec, item, tuple(dependencies))
            if not spec["enabled"] or (config["reports"]["skip"] and spec.get("report", False)):
                task.state, task.reason = "skipped", "модуль отключён настройкой"
            for pub in spec["publish"].values():
                dest = relative_path(pub["path"].format(item=item["id"]))
                if pub["policy"] == "keep":
                    if dest in destinations:
                        raise ConfigError(f"Конфликт публикации: {dest}")
                    destinations.add(dest)
            tasks[key] = task
            by_module[spec["name"]].append(task)
    return tasks
