"""Synthetic engine acceptance: no sequence data, network, containers or Nextflow."""
from __future__ import annotations

import copy
import csv
import io
import json
import os
import signal
import sqlite3
import subprocess
import sys
import tempfile
import time
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

# Existing report dependencies and the system engine runtime are separate prepared envs.
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import yaml
from engine.config import ConfigError, load_config, read_yaml, size_bytes
from engine.model import Task, modules, plan
from engine.progress import completion, counts, render, snapshot
from engine.resources import Resources
from engine.storage import output_lock

ENGINE_PYTHON = '/usr/bin/python3'


class Fixture(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix='.tb-engine-test-', dir=Path.home())
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name)
        self.out = self.base / 'output'
        self.input = self.base / 'items.csv'
        self.input.write_text('id,value\nA,alpha\nB,beta\nC,gamma\n')
        self.config = self.base / 'demo.yaml'
        self.stage = self.base / 'modules.yaml'
        self.specs = read_yaml(ROOT / 'stages/demo.yaml')
        self.stage.write_text(yaml.safe_dump(self.specs))
        self.settings = {'stage_file': str(self.stage), 'settings': {'delay': 0.06},
                         'display': {'enabled': False, 'refresh_interval': 0.05}}
        self.write()

    def write(self):
        self.config.write_text(yaml.safe_dump(self.settings))
        self.stage.write_text(yaml.safe_dump(self.specs))

    def command(self, *args):
        return [str(ROOT / 'tb-lite.sh'), '--config', str(self.config), '--input', str(self.input),
                '--outdir', str(self.out), *args]

    def invoke(self, *args, expected=0, command=None):
        result = subprocess.run(command or self.command(*args), env=dict(os.environ, TB_LITE_ENGINE_PYTHON=ENGINE_PYTHON),
                                capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, expected, result.stdout + result.stderr)
        return result

    def state(self):
        return json.loads((self.out / '.tb-lite/status.json').read_text())

    def attempts(self):
        with closing(sqlite3.connect(self.out / '.tb-lite/state.sqlite')) as connection:
            connection.row_factory = sqlite3.Row
            return [dict(row) for row in connection.execute('SELECT * FROM attempts ORDER BY started')]

    def start(self, *args):
        process = subprocess.Popen(self.command(*args), stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
                                   env=dict(os.environ, TB_LITE_ENGINE_PYTHON=ENGINE_PYTHON), text=True)
        self.addCleanup(lambda: process.poll() is None and (process.kill(), process.wait()))
        return process

    def wait_running(self):
        deadline = time.monotonic() + 10
        while time.monotonic() < deadline:
            path = self.out / '.tb-lite/status.json'
            if path.exists() and self.state()['resources']['jobs']:
                return
            time.sleep(0.03)
        self.fail('scheduler did not start')


class ConfigurationTests(Fixture):
    def test_precedence_and_machine_environment_separation(self):
        self.settings.update(machine_profile='cluster', profile='local', resources={'max_cpus': 3})
        self.write()
        c = load_config(self.config, {'resources': {'max_cpus': 2}})
        self.assertEqual(c['resources']['max_cpus'], 2)
        self.assertEqual(c['storage']['min_free_disk'], 1024**3)
        self.assertEqual(c['profile'], 'local')
        self.assertEqual(c['machine_profile'], 'cluster')

    def test_strict_yaml(self):
        for text in ('resources: {max_cpus: 0}', 'resources: {max_cpus: true}', 'typo: 3',
                     'storage: {keep_temp: maybe}', 'storage: {hash_workers: 0}', 'display: {mode: wrong}',
                     'benchmark: {interval: .nan}', 'input: 3', 'resources: {max_memory: bad}',
                     'resources: {max_jobs: -1}', 'errors: {strategy: absent}',
                     'profile: local\nprofile: docker', '!!python/object/apply:os.system [false]'):
            with self.subTest(text=text):
                self.config.write_text(text)
                with self.assertRaises((ConfigError, ValueError)):
                    load_config(self.config)

    def test_print_check_plan_are_read_only_and_distinct(self):
        result = self.invoke('--print-config')
        self.assertIn('max_cpus:', result.stdout)
        self.assertNotIn('Demo prepare', result.stdout)
        self.invoke('--check')
        self.assertFalse(self.out.exists())
        with patch('engine.environments.probe', side_effect=AssertionError('dry-run must not probe')):
            from engine.cli import main
            with patch('sys.stdout', io.StringIO()):
                self.assertEqual(main(['--config', str(self.config), '--input', str(self.input), '--outdir', str(self.out), '--dry-run']), 0)
        self.assertFalse(self.out.exists())

    def test_missing_environment_diagnostic(self):
        self.settings.update(profile='conda', environments={'python': {'conda_prefix': '/nonexistent'}})
        self.write()
        result = self.invoke('--check', expected=2)
        self.assertIn('существующий', result.stderr)
        self.assertFalse(self.out.exists())

    def test_cycle_and_missing_input_contract(self):
        self.specs['modules'][0]['dependencies'] = ['transform']
        self.write()
        self.assertIn('Цикл', self.invoke('--dry-run', expected=2).stderr)
        self.specs['modules'][0]['dependencies'] = []
        self.specs['modules'][1]['inputs'] = {'bad': 'prepare.absent'}
        self.write()
        self.assertIn('не объявлен', self.invoke('--dry-run', expected=2).stderr)

    def test_duplicate_ids_and_no_shell_interpolation(self):
        self.input.write_text('id,value\nA,x\nA,y\n')
        self.invoke('--dry-run', expected=2)
        self.input.write_text('id,value\nA,"$(touch SHOULD_NOT_EXIST) `false`"\n')
        self.invoke()
        self.assertFalse((ROOT / 'SHOULD_NOT_EXIST').exists())
        self.assertIn('$(touch', (self.out / 'demo/input/A.json').read_text())


class SchedulerTests(Fixture):
    def verify_budget(self, cpus, memory, jobs=None):
        events = []
        for attempt in self.attempts():
            events += [(attempt['started'], 1, attempt), (attempt['ended'], -1, attempt)]
        used_c = used_m = active = maximum = 0
        for _, direction, a in sorted(events, key=lambda x: (x[0], x[1])):
            used_c += direction * a['cpus']
            used_m += direction * a['memory']
            active += direction
            maximum = max(maximum, active)
            self.assertLessEqual(used_c, cpus)
            self.assertLessEqual(used_m, memory)
            if jobs:
                self.assertLessEqual(active, jobs)
        self.assertEqual((used_c, used_m, active), (0, 0, 0))
        return maximum

    def test_dependency_order_and_parallel_independent_tasks(self):
        self.invoke('--max-cpus', '4', '--max-memory', '2GB')
        rows = {r['key']: r for r in self.attempts()}
        for key, row in rows.items():
            if key.startswith(('transform:', 'inspect:')):
                self.assertGreaterEqual(row['started'], rows['prepare:' + key.split(':')[1]]['ended'])
        self.assertGreaterEqual(rows['demo_reports:cohort']['started'], max(r['ended'] for k, r in rows.items() if not k.startswith('demo_reports:')))
        self.assertGreater(self.verify_budget(4, 2 * 1024**3), 1)

    def test_cpu_constraint_alone(self):
        self.invoke('--max-cpus', '2')
        self.verify_budget(2, 2 * 1024**3)

    def test_ram_constraint_alone(self):
        self.invoke('--max-cpus', '20', '--max-memory', '256MB')
        self.verify_budget(20, 256 * 1024**2)

    def test_jobs_constraint_alone(self):
        self.invoke('--max-cpus', '20', '--max-memory', '20GB', '--max-jobs', '1')
        self.assertEqual(self.verify_budget(20, 20 * 1024**3, 1), 1)

    def test_impossible_request_fails_before_queue(self):
        self.assertIn('превышает', self.invoke('--max-memory', '64MB', expected=2).stderr)
        self.assertFalse(self.out.exists())

    def test_ignore_releases_reservations_and_blocks_only_dependents(self):
        self.settings['settings'].update(fail_ids=['A'])
        self.write()
        self.invoke('--error-strategy', 'ignore', '--max-jobs', '1', expected=1)
        s = self.state()
        self.assertEqual(s['resources']['jobs'], 0)
        self.assertEqual(s['resources']['cpus'], 0)
        self.assertEqual(s['tasks']['failed'], 1)
        self.assertEqual(s['tasks']['blocked'], 1)
        self.assertTrue((self.out / 'demo/inspection/A.json').is_file())
        self.assertTrue((self.out / 'demo/transformed/B.json').is_file())
        self.assertIn('кодом 7', (self.out / 'logs/error.log').read_text())
        self.assertIn('Synthetic failure: A', (self.out / 'logs/error.log').read_text())
        self.verify_budget(4, 2 * 1024**3, 1)

    def test_retry_success_and_attempts_do_not_inflate_progress(self):
        self.settings['settings'].update(fail_ids=['A'], fail_attempts=1)
        self.write()
        self.invoke('--error-strategy', 'retry', '--max-retries', '1')
        self.assertEqual(self.state()['records']['total'], 3)
        self.assertEqual(self.state()['tasks']['total'], 10)
        self.assertEqual(len([r for r in self.attempts() if r['key'] == 'transform:A']), 2)
        self.assertEqual(self.state()['tasks']['failed'], 0)

    def test_retry_exhaustion_terminates(self):
        self.settings['settings'].update(fail_ids=['A'])
        self.write()
        self.invoke('--error-strategy', 'retry', '--max-retries', '1', expected=1)
        self.assertEqual(len([r for r in self.attempts() if r['key'] == 'transform:A']), 2)
        self.assertEqual(self.state()['resources']['jobs'], 0)

    def test_retry_ignore_continues(self):
        self.settings['settings'].update(fail_ids=['A'])
        self.write()
        self.invoke('--error-strategy', 'retry_ignore', '--max-retries', '1', expected=1)
        self.assertTrue((self.out / 'demo/transformed/C.json').exists())
        self.assertEqual(self.state()['tasks']['failed'], 1)

    def test_expected_skip_is_distinct_from_error(self):
        self.settings['settings'].update(fail_ids=['A'])
        self.specs['modules'][1]['skip_exit_codes'] = [7]
        self.write()
        self.invoke()
        self.assertEqual(self.state()['tasks']['skipped'], 1)
        self.assertEqual(self.state()['tasks']['failed'], 0)
        self.assertEqual(self.state()['tasks']['blocked'], 1)


class StateAndStorageTests(Fixture):
    def test_resume_from_only_outdir_no_telemetry_and_status(self):
        self.invoke()
        self.assertFalse((self.out / 'benchmark').exists())
        result = self.invoke(command=[str(ROOT / 'tb-lite.sh'), '--outdir', str(self.out), '--resume'])
        self.assertEqual(self.state()['tasks']['restored'], 10)
        self.assertEqual(len(self.attempts()), 10)
        self.invoke(command=[str(ROOT / 'tb-lite.sh'), '--status', '--watch', '--outdir', str(self.out), '--no-color'])

    def test_changed_input_invalidates_and_archives_owned_publications(self):
        self.invoke()
        original = (self.out / 'demo/input/A.json').read_bytes()
        self.input.write_text('id,value\nA,changed\nB,beta\nC,gamma\n')
        self.invoke('--resume')
        self.assertEqual(self.state()['tasks']['restored'], 0)
        archived = list((self.out / '.tb-lite/history').glob('*/demo/input/A.json'))
        self.assertEqual(archived[0].read_bytes(), original)

    def test_changed_settings_invalidates(self):
        self.invoke()
        self.settings['settings']['delay'] = 0.01
        self.write()
        self.invoke('--resume')
        self.assertEqual(self.state()['tasks']['restored'], 0)

    def test_changed_declared_code_invalidates(self):
        script = self.base / 'demo_task.py'
        script.write_bytes((ROOT / 'stages/demo_task.py').read_bytes())
        self.specs['modules'][0]['code'] = [str(script)]
        self.write()
        self.invoke()
        script.write_text(script.read_text() + '\n# changed code\n')
        self.invoke('--resume')
        self.assertEqual(self.state()['tasks']['restored'], 0)

    def test_corrupted_output_invalidates_consumer_only(self):
        self.invoke()
        (self.out / 'demo/transformed/A.json').write_text('corrupt')
        self.invoke('--resume')
        self.assertEqual(self.state()['tasks']['restored'], 8)
        self.assertIn('ALPHA', (self.out / 'Reports/demo/summary.tsv').read_text())

    def test_deleted_temporary_output_recomputes(self):
        self.specs['modules'][0]['publish']['record']['policy'] = 'temporary'
        self.write()
        self.invoke()
        self.assertFalse((self.out / 'demo/input').exists())
        self.invoke('--resume')
        self.assertEqual(self.state()['tasks']['restored'], 0)

    def test_keep_temp_and_tmp_environment(self):
        self.invoke('--keep-temp')
        work = list((self.out / '.tb-lite-work').glob('*/.owned'))
        self.assertEqual(len(work), 1)
        for path in (self.out / '.tb-lite-work').glob('*/**/command.json'):
            self.assertNotIn('/tmp/', path.read_text())

    def test_skip_reports_preserves_every_other_output(self):
        self.invoke('--skip-reports')
        self.assertFalse((self.out / 'Reports').exists())
        self.assertEqual(len(list((self.out / 'demo').glob('*/*.json'))), 9)
        self.assertEqual(self.state()['tasks']['skipped'], 1)

    def test_protects_existing_results_and_input(self):
        target = self.out / 'demo/input/A.json'
        target.parent.mkdir(parents=True)
        target.write_text('old result')
        initial = self.input.read_bytes()
        self.invoke(expected=2)
        self.assertEqual(target.read_text(), 'old result')
        self.assertEqual(self.input.read_bytes(), initial)

    def test_symlink_output_is_rejected(self):
        self.out.mkdir()
        (self.out / 'demo').symlink_to(self.base)
        self.invoke(expected=2)
        self.assertFalse((self.base / 'input').exists())

    def test_second_writer_is_blocked(self):
        with output_lock(self.out):
            result = self.invoke(expected=2)
        self.assertIn('занят', result.stderr)

    def test_corrupt_database_fails_without_losing_results(self):
        self.invoke()
        target = self.out / 'demo/input/A.json'
        original = target.read_bytes()
        (self.out / '.tb-lite/state.sqlite').write_bytes(b'broken database')
        result = self.invoke('--resume', expected=2)
        self.assertIn('database', result.stderr)
        self.assertEqual(target.read_bytes(), original)

    def test_sigint_saves_state_then_resumes(self):
        self.settings['settings']['delay'] = 0.4
        self.write()
        process = self.start('--max-jobs', '1')
        self.wait_running()
        process.send_signal(signal.SIGINT)
        _, error = process.communicate(timeout=10)
        self.assertEqual(process.returncode, 130, error)
        self.assertEqual(self.state()['phase'], 'interrupted')
        self.assertEqual(self.state()['resources']['jobs'], 0)
        self.invoke('--resume')

    def test_sigkill_can_resume(self):
        self.settings['settings']['delay'] = 0.2
        self.write()
        process = self.start('--max-jobs', '1')
        self.wait_running()
        process.kill()
        process.communicate(timeout=10)
        self.invoke('--resume')
        self.assertEqual(self.state()['phase'], 'success')

    def test_low_disk_pauses_without_launching(self):
        self.settings['storage'] = {'min_free_disk': '999999TB'}
        self.write()
        process = self.start()
        deadline = time.monotonic() + 5
        while time.monotonic() < deadline:
            if (self.out / '.tb-lite/status.json').exists() and self.state()['phase'] == 'paused':
                break
            time.sleep(0.03)
        self.assertEqual(self.state()['phase'], 'paused')
        self.assertEqual(self.attempts(), [])
        process.send_signal(signal.SIGTERM)
        process.communicate(timeout=10)
        self.assertEqual(process.returncode, 130)


class ProgressAndBenchmarkTests(Fixture):
    def test_1000_records_997_success_3_errors(self):
        c = counts(['success'] * 997 + ['failed'] * 3)
        self.assertEqual(completion(c), 'Завершено 1 000/1 000 (100 %) · Успешно 997 · Ошибок 3')
        c['total'] = None
        self.assertNotIn('%', completion(c))

    def test_group_counts_record_once_and_modes(self):
        c = load_config(self.config, {'input': str(self.input), 'outdir': str(self.out)})
        tasks = plan(c)
        for task in tasks.values():
            task.state = 'success'
        tasks['inspect:A'].state = 'running'
        s = snapshot(tasks, c, Resources(4, 1024**3), 'test', 'running', time.monotonic(), [], None)
        group = s['groups'][1]
        self.assertEqual(group['counts']['done'], 2)
        self.assertEqual(group['counts']['total'], 3)
        compact = render(s, 100, 'compact')
        auto = render(s, 100, 'auto')
        detailed = render(s, 100, 'detailed')
        self.assertNotIn('Demo inspect', compact)
        self.assertIn('Demo inspect', auto)
        self.assertNotIn('Demo prepare', auto)
        self.assertIn('Demo prepare', detailed)
        self.assertIn('Demo summary.tsv', detailed)
        self.assertTrue(all(len(line) <= 42 for line in render(s, 42, 'detailed').splitlines()))

    def test_no_progress_and_no_color_redirection_ssh_tmux_environment(self):
        with patch.dict(os.environ, SSH_CONNECTION='mock', TMUX='mock', TERM='xterm-256color'):
            result = self.invoke('--no-progress', '--no-color')
        self.assertEqual(result.stderr, '')
        self.assertEqual(result.stdout, '')
        self.assertTrue((self.out / 'logs/pipeline.log').stat().st_size)

    def test_benchmark_separate_runs_seven_files_and_offline_html(self):
        self.invoke('--benchmark', '--benchmark-interval', '0.05')
        first = list((self.out / 'benchmark').iterdir())
        self.assertEqual(len(first), 1)
        expected = {'summary.tsv', 'stages.tsv', 'programs.tsv', 'tasks.tsv', 'resources.tsv', 'timeline.tsv', 'benchmark.html'}
        self.assertEqual({p.name for p in first[0].iterdir()}, expected)
        page = (first[0] / 'benchmark.html').read_text()
        self.assertIn('История запусков', page)
        self.assertIn('Дисковая активность', page)
        self.assertIn('Ресурсы программ', page)
        self.assertNotIn('<script src=', page)
        with (first[0] / 'timeline.tsv').open() as stream:
            measured = list(csv.DictReader(stream, delimiter='\t'))
        self.assertTrue(all(float(row['cpu_s']) >= 0 for row in measured))
        self.assertTrue(all(row['source'] == 'local-process-tree' for row in measured))
        self.assertTrue(all(int(row['memory_peak_bytes']) > 0 for row in measured))
        self.invoke('--resume', '--benchmark')
        self.assertEqual(len(list((self.out / 'benchmark').iterdir())), 2)
        self.assertEqual(self.state()['tasks']['restored'], 10)
        second = next(path for path in (self.out / 'benchmark').iterdir() if path != first[0])
        with (second / 'programs.tsv').open() as stream:
            self.assertTrue(all(row['cpu_s'] == 'NA' for row in csv.DictReader(stream, delimiter='\t')))

    def test_telemetry_off_does_not_read_process_tree(self):
        from engine.scheduler import run
        from engine.environments import inspect
        c = load_config(self.config, {'input': str(self.input), 'outdir': str(self.out)})
        with patch('engine.benchmark._tree_usage', side_effect=AssertionError('telemetry disabled')):
            self.assertEqual(run(c, plan(c), inspect(c, modules(c))), 0)

    def test_resume_requires_benchmark_flag_again(self):
        self.invoke('--benchmark')
        before = list((self.out / 'benchmark').iterdir())
        self.invoke('--resume')
        self.assertEqual(list((self.out / 'benchmark').iterdir()), before)
        self.assertFalse(self.state()['benchmark'])


if __name__ == '__main__':
    unittest.main()
