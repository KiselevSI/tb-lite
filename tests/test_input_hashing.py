import hashlib
import tempfile
import threading
import time
import unittest
from collections import Counter
from concurrent.futures import CancelledError
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from engine.config import load_config
from engine.scientific import inputs


class ParallelInputHashTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        self.reads = [root / name for name in ('R1.fq.gz', 'R2.fq.gz', 'empty')]
        for path, content in zip(self.reads, (b'1' * 2**21, b'2' * 2**20, b'')):
            path.write_bytes(content)
        self.reference = root / 'reference'
        self.reference.mkdir()
        (self.reference / 'index').write_bytes(b'index')
        self.tasks = {'sample': SimpleNamespace(module={'external': [str(self.reference)]},
                     item={'reads': [str(p) for p in [*self.reads, self.reads[0]]]})}

    def test_hashes_order_unique_paths_cpu_cap_and_progress(self):
        config = load_config(overrides={'resources': {'max_cpus': 2}, 'storage': {'hash_workers': 1}})
        sizes = Counter()
        def serial_progress(path, count):
            sizes[path] += count
        expected = inputs.input_signature(config, self.tasks, serial_progress)
        for path in self.reads:
            self.assertEqual(expected[str(path)], hashlib.sha256(path.read_bytes()).hexdigest())
        self.assertEqual(expected[str(self.reference)], {'index': hashlib.sha256(b'index').hexdigest()})
        original = inputs._hash_input
        for workers, cpus in ((8, 2), (2, 100)):
            with self.subTest(workers=workers, cpus=cpus):
                config['storage']['hash_workers'] = workers
                config['resources']['max_cpus'] = cpus
                barrier = threading.Barrier(2, timeout=5)
                calls, threads, read_bytes = [], set(), Counter()
                lock = threading.Lock()

                def hash_path(value, report):
                    with lock:
                        calls.append(value)
                        threads.add(threading.get_ident())
                        first_pair = len(calls) <= 2
                    if first_pair:
                        barrier.wait()
                    return original(value, report)

                def progress(path, count):
                    self.assertIs(threading.current_thread(), threading.main_thread())
                    read_bytes[path] += count

                with patch.object(inputs, '_hash_input', side_effect=hash_path):
                    result = inputs.input_signature(config, self.tasks, progress)
                self.assertEqual(len(threads), 2)
                self.assertCountEqual(calls, list(expected))
                self.assertEqual(list(result.items()), list(expected.items()))
                self.assertEqual(read_bytes, sizes)

    def test_interruption_stops_readers_and_read_errors_propagate(self):
        config = load_config(overrides={'storage': {'hash_workers': 2}})
        cancelled = threading.Event()

        def busy(value, report):
            deadline = time.monotonic() + 5
            try:
                while time.monotonic() < deadline:
                    report(Path(value), 1)
                    time.sleep(.005)
            except CancelledError:
                cancelled.set()
                raise
            self.fail('Reader did not stop at the next chunk')

        def interrupt(path, count):
            raise KeyboardInterrupt()

        with patch.object(inputs, '_hash_input', side_effect=busy), self.assertRaises(KeyboardInterrupt):
            inputs.input_signature(config, self.tasks, interrupt)
        self.assertTrue(cancelled.is_set())

        self.reads[0].unlink()
        with self.assertRaises(FileNotFoundError):
            inputs.input_signature(config, self.tasks)


class PersistentFastqTests(unittest.TestCase):
    def setUp(self):
        from engine.state import State
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.db = self.root / 'state.sqlite'
        state = State(self.db)
        # Reproduce an outdir made before the additive cache table existed.
        with state.db:
            state.db.execute('DROP TABLE fastq_checksums')
        state.close()
        self.reads = [self.root / (name + '.fq.gz') for name in ('A', 'B', 'C')]
        for path in self.reads:
            path.write_bytes(path.name.encode())
        self.ref = self.root / 'reference'
        self.ref.write_bytes(b'reference')
        self.tasks = {'t': SimpleNamespace(module={'external': [str(self.ref)]},
                      item={'reads': [str(p) for p in [*self.reads, self.reads[0]]]})}

    def scan(self, workers=2, *, reuse=True, progress=None):
        from contextlib import closing
        from engine.fastq_cache import FastqCache
        from engine.state import State
        config = load_config(overrides={'storage': {'hash_workers': workers}})
        with closing(State(self.db)) as state:
            self.cache = FastqCache(state, reuse=reuse)
            return inputs.input_signature(config, self.tasks, progress, fastq_cache=self.cache)

    def test_old_state_cold_warm_changed_and_forced_reread(self):
        import os
        from engine.fastq_cache import FastqCache
        from engine.storage import digest
        expected = self.scan()
        self.assertEqual((self.cache.reused, self.cache.hashed), (0, 3))
        sizes = Counter()
        def count(path, n):
            sizes[path] += n
        with patch.object(FastqCache, 'read', side_effect=AssertionError('unexpected FASTQ read')):
            self.assertEqual(self.scan(1, progress=count), expected)
        self.assertEqual((self.cache.reused, self.cache.hashed), (3, 0))
        self.assertEqual(sizes[self.ref], self.ref.stat().st_size)
        self.assertEqual(sum(sizes[p] for p in self.reads), 0)

        a, b, c = self.reads
        info = a.stat()
        a.write_bytes(b'x' * info.st_size)
        os.utime(a, ns=(info.st_atime_ns, info.st_mtime_ns))
        replaced = self.root / 'replaced'
        replaced.write_bytes(b.read_bytes())
        replaced.replace(b)
        changed = self.scan()
        self.assertEqual((self.cache.reused, self.cache.hashed), (1, 2))
        self.assertEqual(changed, dict(expected, **{str(a): digest(a)}))
        self.assertEqual(self.scan(reuse=False), changed)
        self.assertEqual((self.cache.reused, self.cache.hashed), (0, 3))
        self.assertEqual(self.scan(), changed)
        self.assertEqual(self.cache.reused, 3)
        c.unlink()
        with self.assertRaises(FileNotFoundError):
            self.scan()

    def test_interruption_commits_only_completed_files(self):
        def interrupt(path, count):
            if count and path == self.reads[1]:
                raise KeyboardInterrupt()
        with self.assertRaises(KeyboardInterrupt):
            self.scan(1, progress=interrupt)
        self.scan()
        self.assertEqual((self.cache.reused, self.cache.hashed), (1, 2))

    def test_change_during_read_is_not_cached(self):
        def change(path, count):
            if count and path == self.reads[0]:
                path.write_bytes(b'changed')
        with self.assertRaisesRegex(OSError, 'FASTQ изменился'):
            self.scan(1, progress=change)
        self.scan()
        self.assertEqual(self.cache.hashed, 3)

    def test_rechecks_early_hits_before_accepting_manifest(self):
        self.scan()
        def change(path, count):
            if count and path == self.ref:
                self.reads[0].write_bytes(b'changed during other reads')
        with self.assertRaisesRegex(OSError, 'FASTQ изменился'):
            self.scan(1, progress=change)
        self.scan()
        self.assertEqual((self.cache.reused, self.cache.hashed), (2, 1))

    def test_malformed_cache_entry_falls_back_to_hashing(self):
        import sqlite3
        from contextlib import closing
        expected = self.scan()
        with closing(sqlite3.connect(self.db)) as db, db:
            db.execute("UPDATE fastq_checksums SET sha256='broken' WHERE path=?", (str(self.reads[0]),))
        self.assertEqual(self.scan(), expected)
        self.assertEqual((self.cache.reused, self.cache.hashed), (2, 1))
