"""Cross-run FASTQ checksums scoped to the locked output directory."""
import json
import os
import re
import time
from pathlib import Path

from .storage import file_stamp, stream_digest


class FastqCache:
    def __init__(self, state, *, reuse):
        self.state = state
        self.reuse = reuse
        self.stamps = {}
        self.pending = []
        self.last_flush = time.monotonic()
        self.reused = 0
        self.hashed = 0

    def lookup(self, reads, progress):
        previous = self.state.fastq_checksums() if self.reuse and reads else {}
        hashes = {}
        for name in sorted(reads):
            path = Path(name)
            stamp = file_stamp(path.stat())
            self.stamps[name] = stamp
            if name in previous:
                saved, checksum = previous[name]
                if (saved == json.dumps(stamp) and isinstance(checksum, str)
                        and re.fullmatch('[a-f0-9]{64}', checksum)):
                    hashes[name] = checksum
                    self.reused += 1
            if progress:
                progress(path, 0)
        return hashes

    def read(self, name, progress):
        path = Path(name)
        expected = self.stamps[name]
        with path.open('rb') as stream:
            if file_stamp(os.fstat(stream.fileno())) != expected:
                raise OSError(f'FASTQ изменился перед чтением: {path}')
            checksum = stream_digest(stream, path, progress)
            if file_stamp(os.fstat(stream.fileno())) != expected or file_stamp(path.stat()) != expected:
                raise OSError(f'FASTQ изменился во время чтения: {path}')
        return checksum

    def record(self, name, checksum):
        # Only the scheduler thread writes SQLite. Keep completed files on interruption.
        self.pending.append((name, json.dumps(self.stamps[name]), checksum))
        self.hashed += 1
        if len(self.pending) >= 32 or time.monotonic() - self.last_flush >= 5:
            self.flush()

    def flush(self):
        if self.pending:
            self.state.save_fastq_checksums(self.pending)
            self.pending.clear()
            self.last_flush = time.monotonic()

    def check_stable(self, progress):
        # A cache hit or early finisher may change while other files are being read.
        for name, stamp in self.stamps.items():
            path = Path(name)
            if file_stamp(path.stat()) != stamp:
                raise OSError(f'FASTQ изменился во время проверки входов: {path}')
            if progress:
                progress(path, 0)
