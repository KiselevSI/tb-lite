"""Audit installed packages and probe executables without network, mounts or samples."""
import argparse
import csv
import json
from pathlib import Path
import re
import subprocess
import shlex
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from engine.scientific.catalog import TOOLS
from engine.docker_images import CONTEXT, image_name, identity, lock_file, package_versions

# Some applications print an upstream CLI version different from the Conda
# distribution version. Keep both in the output.
PROBES = {
    'python': ('python --version', r'Python (\S+)'),
    'coreutils': ('sort --version', r'coreutils\) (\S+)'),
    'samtools': ('samtools --version', r'^samtools (\S+)'),
    'htslib': ('bgzip --version', r'bgzip \(htslib\) (\S+)'),
    'bwa': ('bwa', r'Version: (\S+)'),
    'bcftools': ('bcftools --version', r'^bcftools (\S+)'),
    'blast': ('blastn -version', r'blastn: (\S+)'),
    'bedtools': ('bedtools --version', r'bedtools v(\S+)'),
    'bracken': ('bracken -v', r'(?i)bracken\s+v?([0-9.]+)'),
    'kraken2': ('kraken2 --version', r'Kraken version (\S+)'),
    'freebayes': ('freebayes --version', r'version:\s*v?(\S+)'),
    'mosdepth': ('mosdepth --version', r'mosdepth (\S+)'),
    'multiqc': ('multiqc --version', r'(?i)version\s+v?(\S+)'),
    'ismapper': ('ismap --version', r'(?i)ismap(?:per)?\s+v?([0-9.]+)'),
    'tb-profiler': ('tb-profiler --version', r'(?i)version\s+v?(\S+)'),
    'spotyping': ('SpoTyping.py --version', r'(?i)SpoTyping[.]py\s+(?:version\s+)?v?([0-9.]+)'),
    'tblg': ('tblg --version', r'(?i)version\s+v?(\S+)'),
    'snpeff': ('snpEff -version', r'(?i)snpeff\s+v?([0-9.]+[a-z]?)'),
    'snpsift': ('(command -v SnpSift >/dev/null && SnpSift -version || snpSift -version)', r'(?i)snpsift version\s+v?([0-9.]+[a-z]?)'),
    'fastp': ('fastp --version', r'fastp (\S+)'),
    'fastqc': ('fastqc --version', r'FastQC v(\S+)'),
    'bbmap': ('bbversion.sh', r'(?m)^([0-9]+\.[0-9]+)\s*$'),
    'pigz': ('pigz --version', r'pigz (\S+)'),
    'picard': ('picard MarkDuplicates --version', r'Version:(\S+)'),
    'sra-tools': ('fasterq-dump --version', r':\s*([0-9.]+)'),
    'curl': ('curl --version', r'^curl (\S+)'),
    'pandas': ("python -c 'import pandas; print(pandas.__version__)'", r'^([0-9][\w.]+)'),
    'pysam': ("python -c 'import pysam; print(pysam.__version__)'", r'^([0-9][\w.]+)'),
    'biopython': ("python -c 'import Bio; print(Bio.__version__)'", r'^([0-9][\w.]+)'),
}
# Known upstream version banners. Package/build equality is independently
# checked against conda-meta, including for programs with abbreviated banners.
BANNERS = {('ismapper','2.0.2'):'2.0', ('snpeff','5.4.0c'):'5.4c',
           ('snpsift','5.4.0c'):'5.4c', ('bracken','3.1'):'3.0.1'}


def locked_builds(lock):
    urls = (line.partition('#')[0] for line in lock.read_text().splitlines() if line.startswith('https://'))
    return {url.rsplit('/', 1)[1].removesuffix('.conda').removesuffix('.tar.bz2') for url in urls}


def installed_inventory(name, image_id, prefixes, versions):
    script = ['export LC_ALL=C']
    for tool in TOOLS.get(name, ()):
        if tool in ('tb_mix.py', 'rd_scan.py'):
            continue  # These repository scripts are mounted by the scheduler.
        alternatives = ['SnpSift', 'snpSift'] if tool == 'SnpSift' else [tool]
        lookup = ' || '.join('command -v ' + shlex.quote(t) + ' >/dev/null' for t in alternatives)
        script.append(lookup + ' || { echo "missing ' + tool + '" >&2; exit 2; }')
    for label, (prefix, _) in prefixes.items():
        script.extend([f'echo @@{label}', f'for f in {prefix}/conda-meta/*.json; '
                       'do f=${f##*/}; echo "${f%.json}"; done'])
    for pkg, (command, _) in PROBES.items():
        if pkg in versions:
            # A few version probes (including bwa with no arguments) exit nonzero.
            script.extend([f'echo @@tool:{pkg}', command + ' 2>&1 || :'])
    if name == 'tblg':
        script.extend(['echo @@pip', 'python -m pip check && python -m pip list --format=json --disable-pip-version-check'])
    if name == 'profiler':
        script.extend(['echo @@db_files', 'cd /opt/tblite/share/tbprofiler/tbdb && '
                       'find . -type f -print0 | sort -z | xargs -0 sha256sum'])
    args = ['docker', 'run', '--rm', '--pull=never', '--network=none', '--read-only', '--tmpfs', '/tmp:rw,exec',
            '--user', '65534:65534', '-e', 'HOME=/tmp', '--entrypoint', '/bin/bash', image_id, '-c', '\n'.join(script)]
    output = subprocess.check_output(args, timeout=180, text=True, errors='replace')
    groups = {}
    for part in output.split('@@')[1:]:
        key, _, content = part.partition('\n')
        groups[key] = content.strip()
    return groups


def check_banner(name, pkg, output, versions):
    match = re.search(PROBES[pkg][1], output, re.M)
    if not match:
        raise ValueError(f'{name}/{pkg}: no version banner in {output[:350]!r}')
    value = match[1]
    clean = value
    if pkg == 'bwa':
        clean = value.split('-r')[0]
    elif pkg == 'blast':
        clean = value.rstrip('+')
    wanted = BANNERS.get((pkg, versions[pkg]), versions[pkg])
    if clean not in (versions[pkg], wanted):
        raise ValueError(f'{name}/{pkg}: CLI {value}, expected {wanted} for package {versions[pkg]}')
    if pkg in ('samtools', 'bcftools') and ('Using htslib ' + versions['htslib']) not in output.splitlines():
        raise ValueError(f'{name}/{pkg}: does not report linked HTSlib {versions["htslib"]}')
    return value


def audit(name, writer):
    image = image_name(name)
    meta = json.loads(subprocess.check_output(['docker', 'inspect', '--type=image', image]))[0]
    if (meta['Config'].get('Labels') or {}).get('org.tb-lite.conda-lock-sha256') != identity(name):
        raise ValueError(f'{image}: incorrect lock label')
    versions = package_versions(name)
    prefixes = {'prefix': ('/opt/tblite', lock_file(name))}
    if name == 'spotyping':
        prefixes['python2'] = ('/opt/spot-python', CONTEXT / 'linux-64/spotyping-python2.lock')
    groups = installed_inventory(name, meta['Id'], prefixes, versions)
    for label, (_, lock) in prefixes.items():
        differences = set(groups[label].splitlines()) ^ locked_builds(lock)
        if differences:
            raise ValueError(f'{image}: package build mismatch in {label}: {sorted(differences)}')
    if name == 'profiler' and groups['db_files'] != (CONTEXT / 'tbdb.sha256').read_text().strip():
        raise ValueError(f'{image}: embedded database tree differs from the pinned source')
    if name == 'tblg':
        installed = {p['name'].lower(): p['version'] for p in json.loads(groups['pip'].splitlines()[-1])}
        for line in (CONTEXT / 'tblg-requirements.txt').read_text().splitlines():
            pkg, version = line.split()[0].split('==')
            if installed.get(pkg.lower()) != version:
                raise ValueError(f'{image}: wrong {pkg}')
    for pkg in PROBES:
        if pkg in versions:
            value = check_banner(name, pkg, groups['tool:' + pkg], versions)
            writer.writerow((name, image, meta['Id'], pkg, versions[pkg], value))
    print(f'{name}: verified', file=sys.stderr, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('env', nargs='*')
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')
    writer.writerow(('env', 'image', 'id', 'program', 'package', 'runtime'))
    names = args.env or sorted(p.stem for p in (CONTEXT / 'linux-64').glob('*.lock') if '-' not in p.stem)
    failed = []
    for name in names:
        try:
            audit(name, writer)
        except (ValueError, KeyError, OSError, subprocess.SubprocessError) as exc:
            failed.append(name)
            print(f'ERROR: {name}: {exc}', file=sys.stderr, flush=True)
    return bool(failed)


if __name__ == '__main__':
    raise SystemExit(main())
