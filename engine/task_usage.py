"""Opt-in per-task measurements; Docker payload counters come from cgroup v2."""
import json
import resource
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
from report_observer import _tree_usage


def cgroup_values(directory):
    cpu = dict(line.split() for line in (directory / 'cpu.stat').read_text().splitlines())
    memory_file = directory / 'memory.peak'
    memory = int((memory_file if memory_file.exists() else directory / 'memory.current').read_text())
    reads = writes = 0
    for line in (directory / 'io.stat').read_text().splitlines():
        values = dict(cell.split('=', 1) for cell in line.split()[1:])
        reads += int(values.get('rbytes', 0))
        writes += int(values.get('wbytes', 0))
    return dict(cpu_s=int(cpu['usage_usec']) / 1e6, memory_peak_bytes=memory, read_bytes=reads, write_bytes=writes)


class TaskUsage:
    def __init__(self, process, config):
        self.process, self.config = process, config
        self.next_sample = 0
        self.interval = config.get('interval', 1)
        self.group = None
        self.value = dict(cpu_s=None, memory_peak_bytes=None, read_bytes=None, write_bytes=None,
                          samples=0, source='docker-cgroup-v2' if config.get('docker') else 'local-process-tree', complete=False)

    def sample(self, force=False):
        now = time.monotonic()
        if not force and now < self.next_sample:
            return
        self.next_sample = now + self.interval
        try:
            if self.config.get('docker'):
                if self.group is None:
                    result = subprocess.run([self.config['docker'], 'inspect', '--format', '{{.State.Pid}}',
                                             self.config['container']], capture_output=True, text=True, timeout=2)
                    if result.returncode or not result.stdout.strip().isdigit() or int(result.stdout.strip()) <= 0:
                        return
                    pid = int(result.stdout.strip())
                    entries = (Path('/proc') / str(pid) / 'cgroup').read_text().splitlines()
                    relative = next(line[3:] for line in entries if line.startswith('0::'))
                    if '..' in Path(relative).parts:
                        raise ValueError('Unsafe cgroup path')
                    self.group = Path('/sys/fs/cgroup') / relative.lstrip('/')
                measured = cgroup_values(self.group)
            else:
                memory, cpu = _tree_usage(self.process.pid)
                measured = dict(memory_peak_bytes=memory, cpu_s=cpu)
            for key, value in measured.items():
                self.value[key] = max(self.value[key] or 0, value)
            self.value['samples'] += 1
        except (OSError, ValueError, KeyError, StopIteration, subprocess.TimeoutExpired) as exc:
            self.value['unavailable_reason'] = str(exc)

    def finish(self):
        self.sample(force=True)
        if not self.config.get('docker'):
            usage = resource.getrusage(resource.RUSAGE_CHILDREN)
            self.value.update(cpu_s=usage.ru_utime + usage.ru_stime,
                              memory_peak_bytes=max(self.value['memory_peak_bytes'] or 0, usage.ru_maxrss * 1024),
                              read_bytes=usage.ru_inblock * 512, write_bytes=usage.ru_oublock * 512,
                              complete=self.process.returncode == 0)
        # A disappearing Docker cgroup leaves sampled lower bounds, never invented zeros.
        Path(self.config['output']).write_text(json.dumps(self.value, sort_keys=True) + '\n')
