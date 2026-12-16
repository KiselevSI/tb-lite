#!/usr/bin/env python3
"""Isolated cross-host flock/SQLite crash probe; writes only an explicitly chosen probe directory."""
import argparse
import fcntl
import json
import os
import signal
import sqlite3
import time
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory', required=True, type=Path)
    parser.add_argument('--action', required=True, choices=('init', 'hold', 'contend', 'recover'))
    parser.add_argument('--seconds', default=30, type=float)
    args = parser.parse_args()
    directory = args.directory.absolute()
    if args.action == 'init':
        directory.mkdir(parents=False, exist_ok=False)
        (directory / 'probe.json').write_text(json.dumps({'purpose': 'TB-Lite isolated storage probe', 'version': 1}))
        with sqlite3.connect(directory / 'probe.sqlite') as db:
            db.execute('PRAGMA journal_mode=DELETE')
            db.execute('PRAGMA synchronous=FULL')
            db.execute('CREATE TABLE records (id INTEGER PRIMARY KEY, value TEXT)')
            db.execute("INSERT INTO records VALUES (1,'committed')")
        print('Initialized. This directory contains probe data only; keep it for the audit.')
        return 0
    if json.loads((directory / 'probe.json').read_text()).get('purpose') != 'TB-Lite isolated storage probe':
        raise ValueError('Not a probe directory')
    if args.action == 'recover':
        with sqlite3.connect(directory / 'probe.sqlite', timeout=2) as db:
            assert db.execute('PRAGMA integrity_check').fetchone()[0] == 'ok'
            assert db.execute('SELECT * FROM records').fetchall() == [(1, 'committed')]
        print('PASS: committed row intact; uncommitted transaction rolled back.')
        return 0
    with (directory / 'probe.lock').open('a') as lock:
        if args.action == 'contend':
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                pass
            else:
                raise RuntimeError('FAIL: competing flock succeeded; holder absent or locks unreliable')
            with sqlite3.connect(directory / 'probe.sqlite', timeout=0.2) as db:
                try:
                    db.execute('BEGIN IMMEDIATE')
                except sqlite3.OperationalError as exc:
                    if 'locked' not in str(exc):
                        raise
                else:
                    raise RuntimeError('FAIL: competing SQLite writer succeeded')
            print('PASS: flock and SQLite both reject the competing writer.')
            return 0
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        db = sqlite3.connect(directory / 'probe.sqlite')
        db.execute('PRAGMA synchronous=FULL')
        db.execute('BEGIN IMMEDIATE')
        db.execute("INSERT INTO records VALUES (2,'must roll back')")
        (directory / 'holder.json').write_text(json.dumps({'pid': os.getpid(), 'hostname': os.uname().nodename}))
        print(f'HOLDING pid={os.getpid()}; contender must run from another host on the same filesystem.', flush=True)
        try:
            time.sleep(args.seconds)
        finally:
            db.rollback()
            db.close()
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
