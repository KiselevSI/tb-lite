"""Regression tests from the independent engine review; artificial subprocesses only."""
import copy
import csv
import json
import os
import signal
import sqlite3
import subprocess
import sys
import time
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from test_engine import Fixture, ROOT, ENGINE_PYTHON
from engine.compatibility import compare
from engine.config import load_config
from engine.environments import inspect
from engine.executor import task_slug
from engine.model import modules, plan
from engine.scheduler import run
from engine.storage import safe_path


class SafetyTests(Fixture):
    def test_hash_paths_are_unambiguous(self):
        self.assertNotEqual(task_slug('a__b:c'), task_slug('a:b__c'))

    def test_dotdot_tmp_path_is_rejected(self):
        destination = '/home/zerg/../../tmp/tb-lite-forbidden'
        self.assertEqual(safe_path(destination), Path('/tmp/tb-lite-forbidden'))
        result = self.invoke(command=[str(ROOT / 'tb-lite.sh'), '--config', str(self.config),
                            '--input', str(self.input), '--outdir', destination], expected=2)
        self.assertIn('вне /tmp', result.stderr)
        self.assertFalse(Path(destination).exists())

    def test_metadata_cannot_satisfy_missing_outputs(self):
        self.specs['modules'] = [self.specs['modules'][0]]
        module = self.specs['modules'][0]
        module.update(command=['{python}', '-c', 'pass'], outputs={'record': 'inputs.json'})
        self.write()
        self.invoke(expected=1)
        self.assertEqual(self.state()['tasks']['failed'], 1)
        self.assertFalse((self.out / 'demo/input/A.json').exists())

    def test_reserved_metadata_output_rejected(self):
        self.specs['modules'][0]['outputs'] = {'record': '.engine/inputs.json'}
        self.write()
        self.invoke('--dry-run', expected=2)
        self.assertFalse(self.out.exists())

    def test_status_visible_after_no_progress(self):
        self.invoke('--no-progress')
        result = self.invoke(command=[str(ROOT / 'tb-lite.sh'), '--status', '--outdir', str(self.out)])
        self.assertIn('TB-Lite', result.stdout)
        self.assertIn('Завершено', result.stdout)

    def test_finalization_failure_never_reports_success(self):
        import engine.scheduler as scheduler
        c = load_config(self.config, {'input': str(self.input), 'outdir': str(self.out), 'benchmark': {'enabled': True}})
        original = scheduler.atomic_text
        def fail_versions(path, text):
            if Path(path).name == 'versions.txt':
                raise OSError('synthetic finalization failure')
            return original(path, text)
        with patch.object(scheduler, 'atomic_text', side_effect=fail_versions):
            with self.assertRaisesRegex(OSError, 'finalization'):
                run(c, plan(c), inspect(c, modules(c)))
        self.assertEqual(self.state()['phase'], 'failed')
        with closing(sqlite3.connect(self.out / '.tb-lite/state.sqlite')) as db:
            self.assertEqual(db.execute('SELECT status FROM runs').fetchone()[0], 'failed')
        self.assertIn('финализации', (self.out / 'logs/error.log').read_text())
        self.assertIn('status=failed', (self.out / 'summary.txt').read_text())
        with next((self.out / 'benchmark').glob('*/summary.tsv')).open() as stream:
            self.assertEqual(next(csv.DictReader(stream, delimiter='\t'))['status'], 'failed')
        self.assertIn('"status": "failed"', next((self.out / 'benchmark').glob('*/benchmark.html')).read_text())

    def test_resume_preparation_failure_replaces_previous_success(self):
        script = self.base / 'declared-code.py'
        script.write_text('# synthetic code dependency\n')
        self.specs['modules'][0]['code'].append(str(script))
        self.write()
        self.invoke()
        previous = self.state()['run']
        script.unlink()
        self.invoke('--resume', '--benchmark', expected=2)
        self.assertEqual(self.state()['phase'], 'failed')
        self.assertNotEqual(self.state()['run'], previous)
        self.assertIn('status=failed', (self.out / 'summary.txt').read_text())
        self.assertIn('declared-code.py', (self.out / 'logs/error.log').read_text())
        with next((self.out / 'benchmark').glob('*/summary.tsv')).open() as stream:
            self.assertEqual(next(csv.DictReader(stream, delimiter='\t'))['status'], 'failed')

    def test_benchmark_includes_restoration_preparation(self):
        import engine.scheduler as scheduler
        c = load_config(self.config, {'input': str(self.input), 'outdir': str(self.out), 'benchmark': {'enabled': True}})
        original = scheduler.fingerprint
        waited = False
        def delayed(*args, **kwargs):
            nonlocal waited
            if not waited:
                waited = True
                time.sleep(0.3)
            return original(*args, **kwargs)
        with patch.object(scheduler, 'fingerprint', side_effect=delayed):
            self.assertEqual(run(c, plan(c), inspect(c, modules(c))), 0)
        with next((self.out / 'benchmark').glob('*/tasks.tsv')).open() as stream:
            first = min(float(row['start_s']) for row in csv.DictReader(stream, delimiter='\t'))
        self.assertGreaterEqual(first, 0.3)

    def test_report_legacy_resume_preview_routing(self):
        source = self.base / 'source'
        source.mkdir()
        result = self.invoke(command=[str(ROOT / 'tb-lite.sh'), '--dry-run', '--input-dir', str(source),
                                     '--outdir', str(self.out), '--resume'])
        self.assertIn('FINAL_TABLE.xlsx', result.stdout)
        self.assertFalse(self.out.exists())

    def test_supervisor_reaps_grandchild_after_scheduler_sigkill(self):
        child = self.base / 'children.py'
        child.write_text('import subprocess,sys,time,os\nfrom pathlib import Path\n'
                         'p=subprocess.Popen([sys.executable,"-c","import time; time.sleep(20)"])\n'
                         'Path("child.pid").write_text(str(p.pid))\n'
                         'time.sleep(20)\n')
        self.specs['modules'] = [self.specs['modules'][0]]
        module = self.specs['modules'][0]
        module.update(command=['{python}', str(child)], outputs={'record': 'result.json'}, code=[str(child)])
        self.write()
        process = self.start('--max-jobs', '1')
        self.wait_running()
        deadline = time.monotonic() + 5
        child_files = []
        while not child_files and time.monotonic() < deadline:
            child_files = list((self.out / '.tb-lite-work').glob('*/**/child.pid'))
            time.sleep(0.03)
        self.assertTrue(child_files)
        pid = int(child_files[0].read_text())
        process.kill()
        process.communicate(timeout=10)
        deadline = time.monotonic() + 5
        while time.monotonic() < deadline:
            stat = Path(f'/proc/{pid}/stat')
            if not stat.exists() or stat.read_text().rsplit(') ', 1)[1].split()[0] == 'Z':
                break
            time.sleep(0.03)
        else:
            os.kill(pid, signal.SIGKILL)
            self.fail('grandchild remained running')
        # Worker releases inherited locks only after descendant teardown.
        from engine.storage import output_lock
        deadline = time.monotonic() + 5
        while True:
            try:
                with output_lock(self.out):
                    break
            except RuntimeError:
                if time.monotonic() >= deadline:
                    raise
                time.sleep(0.03)

    def test_publication_manifest_keeps_nonreport_artifacts(self):
        self.invoke('--skip-reports')
        manifest = json.loads((self.out / '.tb-lite/publications.json').read_text())
        self.assertEqual(len(manifest['files']), 9)
        self.assertNotIn('report-inputs.json', manifest['files'])
        self.assertIn('demo/inspection/A.json', manifest['files'])

    def test_publication_comparator_detects_missing_nonreport_file_and_broken_link(self):
        expected, actual = self.base / 'old', self.base / 'new'
        expected.mkdir()
        actual.mkdir()
        for root in (expected, actual):
            (root / 'Reports').mkdir()
            (root / 'Reports/table.tsv').write_text('sample\tvalue\nA\t1\n')
        (expected / 'kept.html').write_text('<html>nonreport output</html>')
        report = compare(expected, actual)
        self.assertEqual(report['missing'], ['kept.html'])
        self.assertFalse(report['compatible'])
        (actual / 'kept.html').write_text('<html>nonreport output</html>')
        self.assertTrue(compare(expected, actual)['compatible'])
        (actual / 'broken').symlink_to(actual / 'absent')
        self.assertEqual(compare(expected, actual)['broken_actual'], ['broken'])

    def test_small_fixture_parity_two_separate_demo_runs(self):
        self.invoke()
        old = self.out
        self.out = self.base / 'second'
        self.invoke()
        result = compare(old, self.out)
        self.assertTrue(result['compatible'], result)
        self.assertTrue(result['new_service_files'])

    def test_sqlite_probe_local_crash(self):
        directory = self.base / 'storage-probe'
        command = [ENGINE_PYTHON, str(ROOT / 'examples/check_state_storage.py'), '--directory', str(directory)]
        subprocess.run([*command, '--action', 'init'], check=True, capture_output=True)
        hold = subprocess.Popen([*command, '--action', 'hold', '--seconds', '20'], stdout=subprocess.PIPE, text=True)
        self.addCleanup(lambda: hold.poll() is None and (hold.kill(), hold.wait()))
        self.assertIn('HOLDING', hold.stdout.readline())
        result = subprocess.run([*command, '--action', 'contend'], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        hold.kill()
        hold.communicate(timeout=5)
        recovered = subprocess.run([*command, '--action', 'recover'], capture_output=True, text=True)
        self.assertEqual(recovered.returncode, 0, recovered.stderr)

    def test_log_io_failure_still_stops_all_workers(self):
        import engine.scheduler as scheduler
        self.settings['settings']['delay'] = 5
        self.write()
        c = load_config(self.config, {'input': str(self.input), 'outdir': str(self.out), 'resources': {'max_jobs': 2}})
        started = []
        original = scheduler.executor.start
        def start(*args, **kwargs):
            original(*args, **kwargs)
            started.append(args[0])
        calls = 0
        def broken_log(*args, **kwargs):
            nonlocal calls
            calls += 1
            if calls > 1:
                raise OSError('synthetic full disk')
        with patch.object(scheduler.executor, 'start', side_effect=start), \
             patch.object(scheduler.Logger, 'event', side_effect=broken_log), \
             patch.object(scheduler.Logger, 'warning', side_effect=OSError('synthetic full disk')):
            with self.assertRaises(OSError):
                run(c, plan(c), inspect(c, modules(c)))
        self.assertEqual(len(started), 2)
        self.assertTrue(all(t.process.poll() is not None for t in started))
        self.assertEqual(self.state()['resources']['jobs'], 0)

    def test_container_cleanup_failure_is_engine_fatal_even_with_ignore(self):
        import engine.environments as environments
        fake = self.base / 'fake-docker'
        fake.write_text('#!/bin/sh\necho "daemon unavailable" >&2\nexit 1\n')
        fake.chmod(0o700)
        c = load_config(self.config, {'input': str(self.input), 'outdir': str(self.out),
                                     'resources': {'max_jobs': 1}, 'errors': {'strategy': 'ignore'}})
        env = {'python': {'profile': 'docker', 'docker': str(fake), 'python': ENGINE_PYTHON,
                          'image_id': 'sha256:test', 'version': 'sha256:test'}}
        with patch.object(environments, 'command', side_effect=lambda task, argv, config, environment: argv):
            with self.assertRaisesRegex(RuntimeError, 'контейнер'):
                run(c, plan(c), env)
        self.assertEqual(self.state()['phase'], 'failed')
        self.assertTrue(list((self.out / '.tb-lite/cleanup').glob('*.json')))
        self.assertEqual(len(self.attempts()), 1)

    def test_disabled_module_version_probe_is_not_executed(self):
        self.specs['modules'][1].update(enabled=False, version_command=['/missing/disabled/program'])
        self.write()
        self.invoke('--check')

    def test_benchmark_counts_status_not_exit_code(self):
        self.specs['modules'] = [self.specs['modules'][0]]
        self.specs['modules'][0]['skip_exit_codes'] = [7]
        self.settings['settings'].update(fail_ids=['A'], fail_action='prepare')
        self.write()
        self.invoke('--benchmark')
        path = next((self.out / 'benchmark').glob('*/tasks.tsv'))
        with path.open() as stream:
            row = next(r for r in csv.DictReader(stream, delimiter='\t') if r['task'] == 'prepare:A')
        self.assertEqual(row['errors'], '0')
        self.out = self.base / 'missing-output'
        self.specs['modules'][0]['command'] = ['{python}', '-c', 'pass']
        self.write()
        self.invoke('--benchmark', '--error-strategy', 'ignore', expected=1)
        path = next((self.out / 'benchmark').glob('*/tasks.tsv'))
        with path.open() as stream:
            self.assertTrue(all(row['errors'] == '1' for row in csv.DictReader(stream, delimiter='\t')))

    def test_docker_auto_remove_race_requires_confirmed_disappearance(self):
        from engine.worker import remove_container
        responses = [subprocess.CompletedProcess([], 1, b'', b'removal is already in progress'),
                     subprocess.CompletedProcess([], 0, b'[{"State":{}}]', b''),
                     subprocess.CompletedProcess([], 1, b'', b'No such container')]
        with patch('engine.worker.subprocess.run', side_effect=responses) as commands, \
             patch('engine.worker.time.sleep'):
            remove_container(['docker', 'rm', '-f', 'tb-lite-owned'])
        self.assertEqual(commands.call_count, 3)


if __name__ == '__main__':
    unittest.main()
