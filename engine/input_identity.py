"""Resolve scientific input identities on demand inside the current scheduling window."""
import json
from pathlib import Path

from .fastq_cache import FastqCache
from .storage import digest, file_stamp, tree_paths, stat_token


class WindowInputs(dict):
    def __init__(self, state, resume, strict_reads, strict_assets, progress):
        super().__init__()
        self.state, self.strict_reads, self.strict_assets = state, strict_reads, strict_assets
        self.progress = progress
        self.window_stamps = {}
        self.observed_reads = {}
        self.read_count = self.reused = self.metadata = self.bytes = 0
        # Older task signatures use content digests for assets. Learn those lazily
        # once and retain the evidence even when interrupted during a later batch.
        with state.db:
            state.db.execute('CREATE TABLE IF NOT EXISTS input_policy (legacy INTEGER NOT NULL)')
            row = state.db.execute('SELECT legacy FROM input_policy').fetchone()
            if row is None:
                state.db.execute('INSERT INTO input_policy VALUES (?)', (int(resume),))
        self.legacy_assets = bool(row[0]) if row is not None else resume

    def reading(self, path, count):
        self.bytes += count
        self.progress(path, count)

    def file(self, path, *, fastq=False):
        stamp = file_stamp(path.stat())
        name = str(path)
        force = self.strict_reads if fastq else self.strict_assets
        cache = 'fastq_checksums' if fastq else 'asset_checksums'
        row = self.state.db.execute(f'SELECT stamp,sha256 FROM {cache} WHERE path=?', (name,)).fetchone()
        if (not force and row and row[0] == json.dumps(stamp) and isinstance(row[1], str)
                and len(row[1]) == 64 and all(c in '0123456789abcdef' for c in row[1])):
            value = row[1]
            if fastq:
                self.reused += 1
        elif force or (not fastq and self.legacy_assets and row is None):
            value = digest(path, self.reading, expected_stamp=stamp)
            if file_stamp(path.stat()) != stamp:
                raise OSError(f'Вход изменился при проверке: {path}')
            with self.state.db:
                self.state.db.execute(f'INSERT OR REPLACE INTO {cache} VALUES (?,?,?)',
                                      (name, json.dumps(stamp), value))
            if fastq:
                self.read_count += 1
        else:
            value = stat_token(stamp)
            if fastq:
                self.metadata += 1
        if fastq:
            self.window_stamps[name] = stamp
            self.observed_reads[name] = stamp
        return value

    def prepare(self, config, window):
        self.window_stamps.clear()
        reads = {name for t in window for name in t.item.get('reads', ())}
        if self.strict_reads:
            for name in reads.intersection(self.observed_reads):
                stamp = file_stamp(Path(name).stat())
                if stamp != self.observed_reads[name]:
                    raise OSError(f'FASTQ изменился во время запуска: {name}')
                self.window_stamps[name] = stamp
            reads.difference_update(self.window_stamps)
        if self.strict_reads and reads:
            from .scientific.inputs import input_signature
            from types import SimpleNamespace
            cache = FastqCache(self.state, reuse=False)
            selected = {'reads': SimpleNamespace(module={}, item={'reads': sorted(reads)})}
            self.update(input_signature(config, selected, self.reading, fastq_cache=cache))
            self.window_stamps.update(cache.stamps)
            self.read_count += cache.hashed
            self.observed_reads.update(cache.stamps)

    def for_task(self, task):
        for name in task.item.get('reads', ()):
            if name in self.window_stamps:
                continue
            path = Path(name)
            stamp = file_stamp(path.stat())
            if name in self.observed_reads:
                if self.observed_reads[name] != stamp:
                    raise OSError(f'FASTQ изменился во время запуска: {path}')
                self.window_stamps[name] = stamp
            else:
                self[name] = self.file(path, fastq=True)

    def check_stable(self):
        for name, stamp in self.window_stamps.items():
            if file_stamp(Path(name).stat()) != stamp:
                raise OSError(f'FASTQ изменился во время обработки: {name}')

    def __missing__(self, name):
        path = Path(name)
        if path.is_dir():
            value = {member: self.file(path / member) for member in tree_paths(path)}
        else:
            value = self.file(path)
        self[name] = value
        return value
