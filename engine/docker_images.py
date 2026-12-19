"""Identity of scientific Docker images built from the reviewed linux-64 locks."""
from functools import lru_cache
import hashlib
from pathlib import Path
import re

CONTEXT = Path(__file__).resolve().parents[1] / 'environments/docker'
EXTRAS = {'spotyping': 'linux-64/spotyping-python2.lock', 'tblg': 'tblg-requirements.txt'}


def lock_file(name):
    if not re.fullmatch(r'[a-z][a-z0-9_]*', name):
        raise ValueError(f'Некорректное имя среды: {name}')
    return CONTEXT / 'linux-64' / (name + '.lock')


@lru_cache(maxsize=None)
def identity(name):
    h = hashlib.sha256()
    files = [CONTEXT / 'Dockerfile', lock_file(name)]
    if name in EXTRAS:
        files.append(CONTEXT / EXTRAS[name])
    for path in files:
        h.update(str(path.relative_to(CONTEXT)).encode() + b'\0' + path.read_bytes() + b'\0')
    return h.hexdigest()


def image_name(name):
    return f'tb-lite/engine-{name}:linux64-{identity(name)[:16]}'


def archive_versions(path):
    versions = {}
    for record in path.read_text().splitlines():
        if record.startswith('https://'):
            archive = record.partition('#')[0].rsplit('/', 1)[-1]
            package, version, _ = archive.removesuffix('.conda').removesuffix('.tar.bz2').rsplit('-', 2)
            versions[package] = version
    return versions


def package_versions(name):
    versions = archive_versions(lock_file(name))
    if name == 'spotyping':
        for pkg, version in archive_versions(CONTEXT / EXTRAS[name]).items():
            versions.setdefault(pkg, version)
    if name == 'tblg':
        for line in (CONTEXT / EXTRAS[name]).read_text().splitlines():
            pkg, version = line.split()[0].split('==')
            versions[pkg.lower()] = version
    return versions


def validate_image(name, image, labels, tools):
    """Match the image contract without starting a container during preflight."""
    pins = dict(tools['versions'], **tools['environment_versions'].get(name, {}))
    if not lock_file(name).is_file():
        if pins:
            raise ValueError(f'{name}: невозможно проверить пины для пользовательского Docker-образа')
        return
    expected = identity(name)
    if labels.get('org.tb-lite.conda-lock-sha256') != expected:
        if image == image_name(name) or pins:
            raise ValueError(f'{name}: Docker-образ не соответствует lock-файлу; '
                             f'выполните bash build-docker-images.sh engine {name}')
        return  # Explicit custom image without a request for pinned packages.
    prefixes = [package_versions(name)]
    if name == 'spotyping':
        prefixes.append(archive_versions(CONTEXT / EXTRAS[name]))
    for versions in prefixes:
        for pkg, wanted in pins.items():
            if pkg in versions and versions[pkg] != wanted:
                raise ValueError(f'{name}: в Docker-образе {pkg}={versions[pkg]}, запрошено {wanted}. '
                                 'Для другой версии нужно обновить lock и пересобрать образ.')
    return expected
