"""Local SQLite state; DELETE journal. NFS support requires the supplied probe."""
from __future__ import annotations

import json
import sqlite3
import time
from pathlib import Path

from .storage import safe_path

SCHEMA = 1


class State:
    def __init__(self, path, *, full_check=True):
        path = safe_path(path)
        for suffix in ('-journal', '-wal', '-shm'):
            safe_path(str(path) + suffix)
        self.pending_stamps = {}
        exists = path.exists()
        self.db = sqlite3.connect(path, timeout=5)
        try:
            self.db.execute('PRAGMA journal_mode=DELETE')
            self.db.execute('PRAGMA synchronous=FULL')
            if full_check and self.db.execute('PRAGMA integrity_check').fetchone()[0] != 'ok':
                raise RuntimeError('Повреждено состояние SQLite')
            if exists:
                version = self.db.execute('PRAGMA user_version').fetchone()[0]
                if version != SCHEMA:
                    raise RuntimeError(f'Неизвестная версия состояния {version}')
            else:
                self.db.executescript('''
                    CREATE TABLE runs (id TEXT PRIMARY KEY, started REAL, ended REAL, status TEXT, config TEXT);
                    CREATE TABLE tasks (key TEXT PRIMARY KEY, fingerprint TEXT, status TEXT, artifacts TEXT, reason TEXT);
                    CREATE TABLE attempts (run TEXT, key TEXT, attempt INTEGER, started REAL, ended REAL,
                        status TEXT, exit_code INTEGER, queue_s REAL, cpus INTEGER, memory INTEGER,
                        PRIMARY KEY(run,key,attempt));
                    CREATE TABLE publications (path TEXT PRIMARY KEY, owner TEXT, sha256 TEXT);
                    CREATE TABLE events (id INTEGER PRIMARY KEY, run TEXT, time REAL, task TEXT, status TEXT, message TEXT);
                    PRAGMA user_version=1;
                ''')
            self.db.row_factory = sqlite3.Row
            self.db.execute('CREATE TABLE IF NOT EXISTS result_stamps '
                            '(task TEXT, alias TEXT, files TEXT NOT NULL, PRIMARY KEY(task,alias))')
            self.db.execute('CREATE TABLE IF NOT EXISTS asset_checksums '
                            '(path TEXT PRIMARY KEY, stamp TEXT NOT NULL, sha256 TEXT NOT NULL)')
            self.db.execute('CREATE TABLE IF NOT EXISTS fastq_checksums '
                            '(path TEXT PRIMARY KEY, stamp TEXT NOT NULL, sha256 TEXT NOT NULL)')
            self.db.execute('CREATE TABLE IF NOT EXISTS task_usage (run TEXT, key TEXT, attempt INTEGER, data TEXT, PRIMARY KEY(run,key,attempt))')
            self.db.execute('CREATE TABLE IF NOT EXISTS publication_context (path TEXT PRIMARY KEY, workflow TEXT)')
            self.db.execute('CREATE TABLE IF NOT EXISTS batch_checkpoints (number INTEGER PRIMARY KEY, payload TEXT)')
        except BaseException:
            self.db.close()
            raise

    def close(self):
        try:
            with self.db:
                self._flush_result_stamps()
        finally:
            self.db.close()

    def result_stamps(self, key):
        rows = self.db.execute('SELECT alias, files FROM result_stamps WHERE task=?', (key,))
        records = {}
        for alias, raw in rows:
            try:
                entry = json.loads(raw)
            except (TypeError, ValueError):
                continue
            if isinstance(entry, dict):
                records[alias] = entry
        for (task, alias), raw in self.pending_stamps.items():
            if task == key:
                records[alias] = json.loads(raw)
        return records

    def note_result_stamps(self, key, alias, records):
        self.pending_stamps[key, alias] = json.dumps(records, separators=(',', ':'))
        if len(self.pending_stamps) >= 128:
            with self.db:
                self._flush_result_stamps()

    def _flush_result_stamps(self):
        if self.pending_stamps:
            self.db.executemany('INSERT OR REPLACE INTO result_stamps(task,alias,files) VALUES (?,?,?)',
                                ((k, a, v) for (k, a), v in self.pending_stamps.items()))
            self.pending_stamps.clear()

    def start_run(self, run, config):
        self.workflow = config['workflow']
        with self.db:
            self.db.execute("UPDATE attempts SET status='interrupted', ended=? WHERE status='running' "
                            "AND run IN (SELECT id FROM runs WHERE status IN ('running','paused'))", (time.time(),))
            self.db.execute("UPDATE runs SET status='interrupted', ended=? WHERE status IN ('running','paused')", (time.time(),))
            self.db.execute('INSERT INTO runs VALUES (?,?,NULL,?,?)', (run, time.time(), 'running', json.dumps(config)))

    def finish_run(self, run, status):
        with self.db:
            self.db.execute('UPDATE runs SET ended=?,status=? WHERE id=?', (time.time(), status, run))

    def fastq_checksums(self):
        rows = self.db.execute('SELECT path, stamp, sha256 FROM fastq_checksums')
        return {row['path']: (row['stamp'], row['sha256']) for row in rows}

    def save_fastq_checksums(self, rows):
        with self.db:
            self.db.executemany('INSERT OR REPLACE INTO fastq_checksums (path, stamp, sha256) VALUES (?,?,?)', rows)

    def existing_tasks(self, keys):
        found = set()
        for start in range(0, len(keys), 500):
            chunk = keys[start:start + 500]
            marks = ','.join('?' for _ in chunk)
            rows = self.db.execute(f'SELECT key FROM tasks WHERE key IN ({marks})', chunk)
            found.update(row[0] for row in rows)
        return found

    def previous(self, key):
        row = self.db.execute('SELECT * FROM tasks WHERE key=?', (key,)).fetchone()
        if not row:
            return None
        result = dict(row)
        result['artifacts'] = json.loads(row['artifacts'])
        return result

    def save(self, task):
        with self.db:
            self._flush_result_stamps()
            self.db.execute('INSERT OR REPLACE INTO tasks VALUES (?,?,?,?,?)',
                            (task.key, task.fingerprint, task.state, json.dumps(task.artifacts), task.reason))

    def batch_checkpoint(self, number):
        row = self.db.execute('SELECT payload FROM batch_checkpoints WHERE number=?', (number,)).fetchone()
        return json.loads(row[0]) if row else None

    def save_batch_checkpoint(self, number, payload):
        # A committed receipt must precede every destructive cleanup operation.
        with self.db:
            self._flush_result_stamps()
            self.db.executemany('DELETE FROM result_stamps WHERE task=? AND alias=?',
                                ((entry['key'], 'data') for entry in payload['cleanup'] if entry['kind'] == 'data'))
            self.db.execute('INSERT OR REPLACE INTO batch_checkpoints VALUES (?,?)', (number, json.dumps(payload)))
            self.db.executemany('INSERT OR REPLACE INTO tasks VALUES (?,?,?,?,?)',
                [(key, value['fingerprint'], value['status'], json.dumps(value['artifacts']), value['reason'])
                 for key, value in payload['tasks'].items()])

    def forget_batch_checkpoint(self, number, keys):
        with self.db:
            self.db.executemany("UPDATE tasks SET status='pending', fingerprint='', artifacts='{}', reason='' WHERE key=?",
                                [(key,) for key in keys])
            self.db.execute('DELETE FROM batch_checkpoints WHERE number=?', (number,))

    def attempt_start(self, run, task):
        with self.db:
            self.db.execute('INSERT INTO attempts VALUES (?,?,?,?,NULL,?,NULL,?,?,?)',
                            (run, task.key, task.attempt, time.time(), 'running',
                             task.started - task.queued, task.cpus, task.memory))

    def attempt_end(self, run, task):
        with self.db:
            self.db.execute('UPDATE attempts SET ended=?,status=?,exit_code=? WHERE run=? AND key=? AND attempt=?',
                            (time.time(), task.state, task.exit_code, run, task.key, task.attempt))
            if task.usage:
                self.db.execute('INSERT OR REPLACE INTO task_usage VALUES (?,?,?,?)', (run, task.key, task.attempt, json.dumps(task.usage)))

    def event(self, run, task, status, message):
        with self.db:
            self.db.execute('INSERT INTO events(run,time,task,status,message) VALUES (?,?,?,?,?)',
                            (run, time.time(), task, status, message))

    def owner(self, path):
        row = self.db.execute('SELECT owner FROM publications WHERE path=?', (path,)).fetchone()
        return row[0] if row else None

    def claim(self, path, owner, checksum):
        with self.db:
            self.db.execute('INSERT OR REPLACE INTO publications VALUES (?,?,?)', (path, owner, checksum))
            self.db.execute('INSERT OR REPLACE INTO publication_context VALUES (?,?)', (path, getattr(self, 'workflow', None)))
