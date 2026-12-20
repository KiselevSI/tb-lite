"""User-tunable analysis options and exact Conda package version policy."""
import math
import re

from .config import ConfigError

# Per invocation, in command-line order. None means omitted. Files, pipes,
# thread budgets and output formats belong to adapters, never to this table.
OPTIONS = {
    'freebayes': {
        '--ploidy': (int, 1), '--min-mapping-quality': (int, 20),
        '--min-base-quality': (int, 20), '--min-coverage': (int, 10),
        '--min-alternate-fraction': (float, 0.80), '--max-complex-gap': (int, 3),
        '--min-alternate-count': (int, None), '--use-best-n-alleles': (int, None),
        '--haplotype-length': (int, None), '--use-duplicate-reads': (bool, None),
    },
    'fastp': {'--trim_poly_g': (bool, True), '--qualified_quality_phred': (int, None),
              '--length_required': (int, None), '--cut_tail': (bool, None)},
    'bwa_mem': {'-M': (bool, True), '-k': (int, None), '-T': (int, None)},
    'bcftools_view': {'-i': (str, 'QUAL>=10 && INFO/DP>=10')},
    'kraken2': {'--confidence': (float, 0.05), '--use-names': (bool, True),
                '--minimum-hit-groups': (int, None)},
    'bracken': {'-r': (int, 50), '-l': (str, 'S'), '-t': (int, 1)},
}
ADAPTER_PROGRAM = {'mapping': 'bwa_mem', 'view': 'bcftools_view', 'kraken': 'kraken2',
                   'freebayes': 'freebayes', 'fastp': 'fastp', 'bracken': 'bracken'}


def arguments(program, values):
    args = []
    for option, (kind, default) in OPTIONS[program].items():
        value = values.get(option, default)
        if value is not None and value is not False:
            args.append(option)
            if kind is not bool:
                args.append(str(value))
    return args


def validate_options(options):
    for name, values in options.items():
        if name not in OPTIONS or not isinstance(values, dict):
            raise ConfigError(f'tools.options.{name}: неизвестная программа или неверный mapping')
        for option, value in values.items():
            if option not in OPTIONS[name]:
                raise ConfigError(f'{name}: неподдерживаемая опция {option}; допустимы {", ".join(OPTIONS[name])}')
            if value is None:
                continue
            kind, _ = OPTIONS[name][option]
            valid = type(value) is kind or (kind is float and type(value) is int)
            if valid and kind in (float, int):
                valid = value >= 0 and (type(value) is int or math.isfinite(value))
                if option in ('--confidence', '--min-alternate-fraction'):
                    valid = valid and value <= 1
                if option in ('--ploidy', '-k', '-r'):
                    valid = valid and value > 0
            if valid and kind is str:
                valid = bool(value.strip()) and not any(c in value for c in '\0\n\r')
            if not valid:
                raise ConfigError(f'{name}.{option}: недопустимое значение {value!r} ({kind.__name__} или null)')


def validate_versions(versions):
    for package, version in versions.items():
        if not isinstance(package, str) or not re.fullmatch(r'[a-z0-9][a-z0-9._-]*', package) or not isinstance(version, str) or not re.fullmatch(r'[A-Za-z0-9]+(?:[._+-][A-Za-z0-9]+)*', version):
            raise ConfigError(f'Некорректный пин Conda: {package}={version!r}; нужна точная версия в кавычках')


def validate(config):
    settings = config['tools']
    for name, values in settings.items():
        if not isinstance(values, dict):
            raise ConfigError(f'tools.{name}: ожидается mapping')
    validate_options(settings['options'])
    validate_versions(settings['versions'])
    for env, versions in settings['environment_versions'].items():
        if env not in config['environments'] or not isinstance(versions, dict):
            raise ConfigError(f'tools.environment_versions.{env}: неизвестное окружение или неверный mapping')
        validate_versions(versions)

    profile = config['conda']['version_profile']
    if not isinstance(profile, dict) or set(profile) - {'packages', 'tbdb'}:
        raise ConfigError('conda.version_profile: ожидаются packages и/или tbdb')
    packages = profile.get('packages', {})
    if not isinstance(packages, dict):
        raise ConfigError('conda.version_profile.packages: ожидается mapping')
    for name, pins in packages.items():
        if name not in config['environments'] or not isinstance(pins, dict):
            raise ConfigError(f'Некорректная среда в профиле версий Conda: {name}')
        validate_versions(pins)
    if 'tbdb' in profile and not (isinstance(profile['tbdb'], str) and re.fullmatch('[0-9a-f]{40}', profile['tbdb'])):
        raise ConfigError('Версия TBDB должна быть полным Git SHA')
    owners = set(packages)
    if 'tbdb' in profile:
        owners.add('profiler')
    for name in owners:
        if config['environments'].get(name, {}).get('profile', config['profile']) != 'conda':
            raise ConfigError(f'{name}: --conda-versions требует профиль conda')
