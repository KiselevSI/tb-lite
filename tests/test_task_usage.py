"""Telemetry must distinguish unavailable counters, lower bounds and zero usage."""
import tempfile
import unittest
from pathlib import Path
from engine.benchmark import usage_totals
from engine.task_usage import cgroup_values


class TaskMeasurements(unittest.TestCase):
    def test_cgroup_v2_counters_and_zero_io(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / 'cpu.stat').write_text('usage_usec 1250000\nuser_usec 1000000\nsystem_usec 250000\n')
            (root / 'memory.peak').write_text('8192\n')
            (root / 'io.stat').write_text('8:0 rbytes=1024 wbytes=4096 rios=1 wios=4\n8:1 rbytes=512 wbytes=0\n')
            self.assertEqual(cgroup_values(root), dict(cpu_s=1.25, memory_peak_bytes=8192, read_bytes=1536, write_bytes=4096))
            (root / 'io.stat').write_text('')
            self.assertEqual(cgroup_values(root)['read_bytes'], 0)
            (root / 'cpu.stat').unlink()
            with self.assertRaises(OSError):
                cgroup_values(root)

    def test_aggregate_missing_values_are_not_zero_or_summed_memory(self):
        self.assertEqual(usage_totals([])['cpu_s'], 'NA')
        values = usage_totals([dict(source='docker-cgroup-v2', complete=False, cpu_s=1, memory_peak_bytes=100),
                               dict(source='docker-cgroup-v2', complete=False, cpu_s=2, memory_peak_bytes=200)])
        self.assertEqual(values['cpu_s'], 3)
        self.assertEqual(values['memory_peak_bytes'], 200)
        self.assertEqual(values['read_bytes'], 'NA')
        self.assertEqual(values['complete_attempts'], 0)
        self.assertEqual(usage_totals([dict(source='docker-cgroup-v2', cpu_s=None)])['measured_attempts'], 0)
