"""Verify the database actually reported by a completed TB-Profiler task."""
import argparse
import json


def verify(path, expected):
    with open(path) as stream:
        actual = json.load(stream).get('pipeline', {}).get('db_version', {}).get('commit')
    if actual not in (expected, expected[:8]):
        raise ValueError(f'TB-Profiler used database {actual!r}; required {expected}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('result')
    parser.add_argument('commit')
    args = parser.parse_args()
    verify(args.result, args.commit)
