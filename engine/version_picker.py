"""Choose Conda tool versions without changing installed prefixes or recipes."""
import argparse
import json
import sys
from pathlib import Path


from .config import ConfigError, ROOT, read_yaml
from .storage import atomic_text

CATALOG = ROOT / 'config/conda-versions.yaml'
ALIASES = {'tbprofiler': 'tb-profiler', 'ismap': 'ismapper', 'smapper': 'ismapper'}


def normalize(catalog, choices):
    selected = {}
    for raw, value in choices.items():
        name = str(raw).lower()
        name = ALIASES.get(name, name)
        if name not in catalog or name in selected:
            raise ConfigError(f'Неизвестная или повторная программа: {raw}')
        entry = catalog[name]
        if not isinstance(value, str):
            raise ConfigError(f'{name}: укажите версию строкой в кавычках')
        if value == 'default':
            value = entry['default']
        if name == 'tbdb' and len(value) >= 8:
            matches = [sha for sha in entry['versions'] if sha.startswith(value)]
            if len(matches) == 1:
                value = matches[0]
        if value != entry['default'] and value not in entry['versions']:
            raise ConfigError(f'{name}: версия {value!r} отсутствует в каталоге. См. ./tb-lite.sh versions --list')
        selected[name] = value
    return selected


def database_choices(catalog, profiler):
    db = catalog['tbdb']
    major = profiler.split('.')[0]
    return [sha for sha in db['versions'] if db['profiler_major'][sha] == major]


def combine(catalog, current, changes):
    changes = normalize(catalog, changes)
    selected = {**current, **changes}
    profiler = selected.get('tb-profiler', catalog['tb-profiler']['default'])
    db = catalog['tbdb']
    sha = selected.get('tbdb', db['default'])
    allowed = database_choices(catalog, profiler)
    if sha not in allowed:
        if 'tb-profiler' in changes and 'tbdb' not in changes:
            selected['tbdb'] = db['default'] if db['default'] in allowed else allowed[0]
        else:
            raise ConfigError(f'TB-Profiler {profiler} несовместим с TBDB {sha[:8]}. '
                              f'Доступные коммиты: {", ".join(s[:8] for s in allowed)}')
    return selected


def compile_profile(choices):
    """Expand a portable selection before persisting the effective run config."""
    catalog = read_yaml(CATALOG)
    result = {}
    for name, value in combine(catalog, {}, choices).items():
        entry = catalog[name]
        if value == entry['default']:
            continue  # Preserve the exact recipe, build string and cache key.
        if name == 'tbdb':
            result['tbdb'] = value
            continue
        pins = {name: value, **entry.get('companions', {}).get(value, {})}
        for owner in entry['environments']:
            target = result.setdefault('packages', {}).setdefault(owner, {})
            for package, version in pins.items():
                if package in target and target[package] != version:
                    raise ConfigError(f'{owner}: несовместимые версии {package}')
                target[package] = version
    return result


def display(entry, version):
    return f"{version[:8]} ({entry['dates'][version]})" if 'dates' in entry else version


def show(catalog, selected):
    print(f'{"Программа":14} {"Выбрано":26} {"Штатная":26} Доступные версии')
    for name, entry in catalog.items():
        current = display(entry, selected.get(name, entry['default']))
        baseline = display(entry, entry['default'])
        choices = ', '.join(display(entry, v) for v in entry['versions'])
        print(f'{name:14} {current:26} {baseline:26} {choices}')


def menu(catalog, selected):
    names = list(catalog)
    while True:
        print('\nВыбор версий Conda')
        for idx, name in enumerate(names, 1):
            entry = catalog[name]
            value = selected.get(name, entry['default'])
            print(f"{idx:2}. {name:12} {display(entry, value)}"
                  + ('  [штатная]' if value == entry['default'] else ''))
        cmd = input('Номер программы, D — сбросить всё, S — сохранить, Q — выйти: ').strip().lower()
        if cmd == 's':
            return True
        if cmd == 'q':
            return False
        if cmd == 'd':
            selected.clear()
            continue
        if not cmd.isascii() or not cmd.isdigit() or not 1 <= int(cmd) <= len(names):
            print('Введите номер из списка или одну из указанных букв.')
            continue
        name = names[int(cmd) - 1]
        entry = catalog[name]
        available = list(dict.fromkeys([entry['default'], *entry['versions']]))
        if name == 'tbdb':
            profiler = selected.get('tb-profiler', catalog['tb-profiler']['default'])
            available = database_choices(catalog, profiler)
        baseline = entry['default'] if entry['default'] in available else available[0]
        versions = [v for v in available if v != baseline]
        print(f" 0. По умолчанию для этого выбора: {display(entry, baseline)}")
        for idx, version in enumerate(versions, 1):
            print(f' {idx}. {display(entry, version)}')
        answer = input(f'{name}: номер версии (Enter — назад): ').strip()
        if answer.isascii() and answer.isdigit() and 0 <= int(answer) <= len(versions):
            selected.update(combine(catalog, selected, {name: ([baseline] + versions)[int(answer)]}))
        elif answer:
            print('Номер версии вне списка.')


def main(argv=None):
    parser = argparse.ArgumentParser(prog='./tb-lite.sh versions', description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument('--list', action='store_true', help='Показать версии и выбор в файле')
    action.add_argument('--set', metavar='ИМЯ=ВЕРСИЯ', nargs='+', help='Изменить одну или несколько версий')
    action.add_argument('--reset', action='store_true', help='Вернуть штатные версии всех программ и TBDB')
    parser.add_argument('--output', type=Path, default=Path('conda-versions.local.yaml'),
                        help='Редактируемый профиль (по умолчанию %(default)s)')
    args = parser.parse_args(argv)
    try:
        catalog = read_yaml(CATALOG)
        saved = read_yaml(args.output) if args.output.exists() else {}
        selected = combine(catalog, {}, saved)
        if args.list:
            show(catalog, selected)
            return 0
        if args.reset:
            selected.clear()
        elif args.set:
            changes = {}
            for item in args.set:
                name, separator, version = item.partition('=')
                if not separator or name in changes:
                    raise ConfigError(f'Ожидается однократное ИМЯ=ВЕРСИЯ: {item}')
                changes[name] = version
            selected = combine(catalog, selected, changes)
        elif not sys.stdin.isatty():
            show(catalog, selected)
            return 0
        elif not menu(catalog, selected):
            return 0
        values = {name: selected.get(name, item['default']) for name, item in catalog.items()}
        atomic_text(args.output, ''.join(f'{k}: {json.dumps(v)}\n' for k, v in values.items()))
        print(f'Сохранено: {args.output}. Для запуска добавьте --profile conda --conda-versions "{args.output}".')
    except (OSError, ValueError) as exc:
        parser.exit(2, f'TB-Lite: {exc}\n')
    except (EOFError, KeyboardInterrupt):
        return 130
    return 0


if __name__ == '__main__':
    sys.exit(main())
