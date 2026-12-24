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
