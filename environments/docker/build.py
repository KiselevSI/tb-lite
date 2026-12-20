"""Build TB-Lite Docker images from the checked-in linux-64 locks."""
import argparse
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from engine.docker_images import CONTEXT, image_name, identity


def main():
    names = sorted(p.stem for p in (CONTEXT / 'linux-64').glob('*.lock') if '-' not in p.stem)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('env', nargs='*', help='environment names, default: all')
    args = parser.parse_args()
    for name in args.env:
        if name not in names:
            parser.error(f'Unknown environment {name}; choose from {", ".join(names)}')
    for name in args.env or names:
        tag = image_name(name)
        stage = name if name in ('profiler', 'spotyping', 'tblg') else 'runtime'
        print(f'{name} → {tag}', flush=True)
        subprocess.run(['docker', 'build', '--platform', 'linux/amd64', '--target', stage,
                        '--build-arg', f'TB_ENV={name}', '--build-arg', f'LOCK_SHA256={identity(name)}',
                        '-t', tag, str(CONTEXT)], check=True)


if __name__ == '__main__':
    main()
