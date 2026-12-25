"""Conda cache ownership, concurrency, retries and pinned TB-Profiler metadata."""
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time
import unittest
from contextlib import closing
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from engine.config import load_config
from engine.environments import inspect
from engine.provision import apply_package_versions, cache_root, conda_environment, conda_prefix, lock, run_command
from engine.scientific.tbdb import COMMIT, prepare, validate_database
from engine.scientific.verify_tbdb import verify


class ProvisionTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix='.tb-provision-test-', dir=Path.home())
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.source = self.root / 'environment.yaml'
        self.source.write_text('channels: [conda-forge, nodefaults]\ndependencies: [python=3.12]\n')
        self.manager = self.root / 'conda'
        self.manager.write_text('''#!%s
import json, os, sys, time
from pathlib import Path
args = sys.argv[1:]
prefix = Path(args[args.index('--prefix') + 1])
if os.environ.get('RECORD_PIN_POLICY'):
    Path(os.environ['RECORD_PIN_POLICY']).write_text(json.dumps({
        'pins': os.environ.get('CONDA_PINNED_PACKAGES'),
        'spec': Path(args[args.index('--file')+1]).read_text()}))
with open(os.environ['FAKE_CONDA_RECORD'], 'a') as f: f.write(str(prefix)+'\\n')
(prefix / 'conda-meta').mkdir(parents=True)
(prefix / 'conda-meta/history').write_text('created')
time.sleep(float(os.environ.get('FAKE_CONDA_DELAY', '0')))
if os.environ.get('FAKE_CONDA_FAIL'): sys.exit(7)
(prefix / 'conda-meta/python.json').write_text(json.dumps({'name':'python','version':'test'}))
(prefix / 'bin').mkdir()
(prefix / 'bin/python').symlink_to(sys.executable)
''' % sys.executable)
        self.manager.chmod(0o755)
        self.calls = self.root / 'calls.txt'
        env = patch.dict(os.environ, {'FAKE_CONDA_RECORD': str(self.calls)})
        env.start(); self.addCleanup(env.stop)
        self.config = load_config(overrides={'profile':'conda', 'outdir':str(self.root/'out'),
            'conda':{'cache_dir':str(self.root/'cache'),'executable':str(self.manager),'timeout':10},
            'environments':{'python':{'environment_file':str(self.source)}}})
        self.definition = self.config['environments']['python']

    def ensure(self, **kwargs):
        return conda_prefix(self.config, 'python', self.definition, **kwargs)

    def test_create_reuse_and_recipe_change_without_relocating_prefix(self):
        with self.assertRaisesRegex(ValueError, 'Нет подготовленного'):
            self.ensure()
        self.assertFalse((self.root/'cache').exists())
        prefix, info = self.ensure(create=True)
        self.assertEqual(self.ensure(), (prefix, info))
        self.assertEqual(self.ensure(create=True), (prefix, info))
        self.assertEqual(len(self.calls.read_text().splitlines()), 1)
        self.source.write_text(self.source.read_text().replace('3.12','3.11'))
        changed, _ = self.ensure(create=True)
        self.assertNotEqual(changed, prefix)
        self.assertTrue(prefix.is_dir())
        self.assertEqual(len(self.calls.read_text().splitlines()), 2)

    def test_package_policy_reaches_solver_and_checks_external_prefix(self):
        unpinned, _ = self.ensure(create=True)
        record = self.root / 'policy.json'
        self.config['tools']['versions'] = {'python': 'wrong', 'samtools': '1.23.1'}
        self.config['tools']['environment_versions'] = {'python': {'python': 'test'}}
        with patch.dict(os.environ, {'RECORD_PIN_POLICY': str(record)}):
            prefix, _ = self.ensure(create=True)
        self.assertNotEqual(prefix, unpinned)
        self.assertEqual(self.ensure()[0], prefix)
        data = json.loads(record.read_text())
        self.assertIn('python==test', data['pins'])
        self.assertIn('samtools==1.23.1', data['pins'])
        self.assertIn('python==test', data['spec'])
        self.assertNotIn('samtools', data['spec'])  # No forced installation into unrelated envs.
        self.definition['conda_prefix'] = str(prefix)
        (prefix/'conda-meta/samtools.json').write_text('{"name":"samtools","version":"1.22.1"}')
        with self.assertRaisesRegex(ValueError, 'samtools=1.22.1'):
            self.ensure()
        (prefix/'conda-meta/samtools.json').unlink()
        (prefix/'conda-meta/python.json').unlink()
        with self.assertRaisesRegex(ValueError, 'python=отсутствует'):
            self.ensure()

    def test_pins_preserve_a_matching_build_and_separate_host_constraints(self):
        for op in ('=', '=='):
            spec = {'dependencies': ['bioconda::tool' + op + '1.2=build5', 'lib>=1.2,<2']}
            self.assertEqual(apply_package_versions(spec, {'tool':'1.2', 'lib':'1.3'}), {'lib', 'tool'})
            self.assertEqual(spec['dependencies'], ['bioconda::tool==1.2=build5', 'lib==1.3'])
        with patch.dict(os.environ, {'CONDA_PINNED_PACKAGES': 'dep==1'}):
            first, _ = self.ensure(create=True)
        with patch.dict(os.environ, {'CONDA_PINNED_PACKAGES': 'dep==2'}):
            second, _ = self.ensure(create=True)
        self.assertNotEqual(first, second)

    def test_main_terminal_shows_conda_creation_and_reuse(self):
        import errno
        import fcntl
        import json
        import pty
        import select
        import struct
        import termios
        import yaml
        samples = self.root / 'demo.csv'
        samples.write_text('id,value\na,1\n')
        self.config.update(input=str(samples))
        self.config['display']['enabled'] = True
        cfg = self.root / 'run.yaml'
        cfg.write_text(yaml.safe_dump(self.config))
        for args, expected in (([], 'создано 1'), (['--resume'], 'из кэша 1')):
            master, slave = pty.openpty()
            try:
                fcntl.ioctl(slave, termios.TIOCSWINSZ, struct.pack('HHHH', 42, 155, 0, 0))
                env = dict(os.environ, TERM='xterm-256color', TB_LITE_ENGINE_PYTHON=sys.executable,
                           FAKE_CONDA_DELAY='0.25')
                with subprocess.Popen([str(ROOT/'tb-lite.sh'), '--config', str(cfg), '--outdir',
                                       self.config['outdir'], *args], env=env, stdin=slave, stdout=slave,
                                      stderr=slave, start_new_session=True) as proc:
                    os.close(slave)
                    slave = None
                    data = bytearray()
                    deadline = time.monotonic() + 30
                    try:
                        while time.monotonic() < deadline:
                            if not select.select([master], [], [], .2)[0]:
                                continue
                            try:
                                chunk = os.read(master, 65536)
                            except OSError as exc:
                                if exc.errno == errno.EIO:
                                    break
                                raise
                            if not chunk:
                                break
                            data.extend(chunk)
                    finally:
                        if proc.poll() is None and time.monotonic() >= deadline:
                            proc.kill()
                    self.assertEqual(proc.wait(timeout=5), 0, data[-2000:])
                text = data.decode(errors='replace')
                self.assertIn('Conda · готово 0', text)
                self.assertIn(expected, text)
                self.assertIn('Подготовка состояния', text)
                self.assertLess(text.index('Conda · готово 0'), text.index(expected))
                status = json.loads((self.root/'out/.tb-lite/status.json').read_text())
                self.assertEqual(status['conda']['ready'], 1)
                self.assertEqual(status['conda']['created'], int(not args))
            finally:
                os.close(master)
                if slave is not None:
                    os.close(slave)

    def test_exactly_two_failed_attempts_and_no_ready_receipt(self):
        with patch.dict(os.environ, {'FAKE_CONDA_FAIL':'1'}):
            with self.assertRaisesRegex(RuntimeError,'двух попыток'):
                self.ensure(create=True)
        self.assertEqual(len(self.calls.read_text().splitlines()),2)
        self.assertEqual(list((self.root/'cache').glob('ready/*.json')), [])
        self.assertEqual(len(list((self.root/'cache/envs').iterdir())),2)
        self.ensure(create=True)
        self.assertEqual(len(self.calls.read_text().splitlines()),3)

    def test_changed_metadata_and_foreign_receipt_are_rejected(self):
        prefix, _ = self.ensure(create=True)
        (prefix/'conda-meta/python.json').write_text('{}')
        with self.assertRaisesRegex(ValueError,'изменён'):
            self.ensure(create=True)
        record = next((self.root/'cache/ready').iterdir())
        data=json.loads(record.read_text());data['path']=str(self.root/'foreign');record.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError,'владелец'):
            self.ensure(create=True)
        self.assertEqual(len(self.calls.read_text().splitlines()),1)

    def test_explicit_prefix_and_cache_location(self):
        prefix=self.root/'external';(prefix/'conda-meta').mkdir(parents=True)
        self.definition['conda_prefix']=str(prefix)
        self.assertEqual(self.ensure(create=True),(prefix,None))
        self.assertFalse(self.calls.exists())
        self.config['conda']['cache_dir']=None
        with patch('pathlib.Path.home', return_value=self.root):
            self.assertEqual(cache_root(self.config),self.root/'.cache/tb-lite/conda')
        self.config['conda']['cache']='run'
        self.assertEqual(cache_root(self.config),self.root/'out/.tb-lite/conda')
        self.config['conda']['cache_dir']=str(self.root/'override')
        self.assertEqual(cache_root(self.config),self.root/'override')

    def test_same_recipe_is_built_once_by_concurrent_processes(self):
        code="""import json,sys
from engine.provision import conda_prefix
c=json.loads(sys.argv[1]); conda_prefix(c,'python',c['environments']['python'],create=True)
"""
        env=dict(os.environ,PYTHONPATH=str(ROOT)+os.pathsep+os.environ.get('PYTHONPATH',''),FAKE_CONDA_DELAY='.3')
        processes=[subprocess.Popen([sys.executable,'-c',code,json.dumps(self.config)],env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE) for _ in range(2)]
        for p in processes:
            stdout,stderr=p.communicate(timeout=20)
            self.assertEqual(p.returncode,0,stderr.decode())
        self.assertEqual(len(self.calls.read_text().splitlines()),1)

    def test_prepare_cli_cancel_and_read_only_modes(self):
        import yaml
        cfg=self.root/'config.yaml';cfg.write_text(yaml.safe_dump(self.config))
        env=dict(os.environ,PYTHONPATH=str(ROOT)+os.pathsep+os.environ.get('PYTHONPATH',''),FAKE_CONDA_DELAY='30')
        command=[sys.executable,'-m','engine.cli','--config',str(cfg)]
        for mode in ('--print-config','--check'):
            p=subprocess.run(command+[mode],env=env,capture_output=True,timeout=10)
            self.assertEqual(p.returncode,0 if mode=='--print-config' else 2,p.stderr.decode())
        self.assertFalse(self.calls.exists())
        p=subprocess.Popen(command+['--prepare-environments'],env=env,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        self.addCleanup(lambda: p.poll() is None and (p.kill(),p.wait()))
        deadline=time.monotonic()+10
        while not self.calls.exists() and p.poll() is None and time.monotonic()<deadline:time.sleep(.02)
        self.assertTrue(self.calls.exists())
        p.send_signal(signal.SIGTERM)
        stdout,stderr=p.communicate(timeout=10)
        self.assertEqual(p.returncode,130,stderr.decode())
        self.assertEqual(list((self.root/'cache').glob('ready/*.json')),[])
        self.assertFalse((self.root/'out/.tb-lite/state.sqlite').exists())
        # Cancellation releases the lock and does not reuse the unfinished prefix.
        self.ensure(create=True)
        self.assertEqual(len(self.calls.read_text().splitlines()),2)

    def test_prepared_cache_and_python_identity_are_inspected(self):
        spec=[{'environment':'python','enabled':True}]
        a=inspect(self.config,spec,create=True);b=inspect(self.config,spec)
        self.assertEqual(a,b)
        self.assertIn('preparation',a['python'])
        self.assertIn('python.json',a['python']['conda_packages'])

    def test_conda_does_not_inherit_host_python_packages(self):
        env=conda_environment('/prepared',{'PATH':'/bin','PYTHONPATH':'/host/packages','PYTHONHOME':'/host/python'})
        self.assertNotIn('PYTHONPATH',env)
        self.assertNotIn('PYTHONHOME',env)
        self.assertEqual(env['PATH'],'/prepared/bin:/bin')
        self.assertEqual(env['CONDA_PREFIX'],'/prepared')
        self.assertEqual(env['PYTHONNOUSERSITE'],'1')

    def test_environment_file_and_cache_paths_are_stable(self):
        cfg = self.root / 'config.yaml'
        cfg.write_text('environments:\n  python:\n    environment_file: environment.yaml\nconda:\n  cache_dir: relative-cache\n')
        c = load_config(cfg)
        self.assertEqual(c['environments']['python']['environment_file'], str(self.source))
        self.assertEqual(c['conda']['cache_dir'], str(Path.cwd() / 'relative-cache'))
        with patch('pathlib.Path.cwd', return_value=self.root):
            self.assertEqual(load_config(saved=c)['conda']['cache_dir'], c['conda']['cache_dir'])
        cfg.write_text('environments:\n  python:\n    environment_file: 42\n')
        with self.assertRaises(ValueError):
            load_config(cfg)

    def test_timeout_has_two_attempts_and_releases_lock(self):
        self.config['conda']['timeout'] = 1
        with patch.dict(os.environ, {'FAKE_CONDA_DELAY': '30'}):
            with self.assertRaisesRegex(RuntimeError, 'двух попыток'):
                self.ensure(create=True)
        self.assertEqual(len(self.calls.read_text().splitlines()), 2)
        self.assertFalse(list((self.root / 'cache').glob('ready/*.json')))
        self.ensure(create=True)

    @unittest.skipUnless(sys.platform == 'linux', 'Process-group cleanup uses Linux /proc')
    def test_timeout_kills_descendant_after_parent_exits(self):
        pidfile = self.root / 'child.pid'
        script = self.root / 'fork.py'
        script.write_text('''import os, signal, sys, time
from pathlib import Path
if os.fork() == 0:
    signal.signal(signal.SIGTERM, signal.SIG_IGN)
    Path(sys.argv[1]).write_text(str(os.getpid()))
time.sleep(30)
''')
        with lock(self.root / 'test.lock', 5) as fd:
            with self.assertRaises(TimeoutError):
                run_command([sys.executable, script, pidfile], self.root, os.environ,
                            self.root / 'fork.log', 1, fd)
        pid = int(pidfile.read_text())
        def cleanup():
            try: os.kill(pid, signal.SIGKILL)
            except ProcessLookupError: pass
        self.addCleanup(cleanup)
        deadline = time.monotonic() + 3
        while time.monotonic() < deadline:
            try: status = Path(f'/proc/{pid}/stat').read_text().split()[2]
            except FileNotFoundError: break
            if status == 'Z': break
            time.sleep(.02)
        else:
            self.fail('Conda descendant survived timeout cleanup')

    def test_failed_preparation_is_recorded_and_normal_run_can_resume(self):
        import sqlite3
        import yaml
        self.config['input'] = str(ROOT / 'examples/items.csv')
        cfg = self.root / 'config.yaml'
        cfg.write_text(yaml.safe_dump(self.config))
        command = [sys.executable, '-m', 'engine.cli', '--config', str(cfg), '--no-progress']
        env = dict(os.environ, FAKE_CONDA_FAIL='1')
        failed = subprocess.run(command, env=env, capture_output=True, timeout=30)
        self.assertEqual(failed.returncode, 2, failed.stderr.decode())
        self.assertIn('двух попыток', failed.stderr.decode())
        out = self.root / 'out'
        self.assertTrue((out / '.tb-lite/config.yaml').is_file())
        self.assertEqual(json.loads((out / '.tb-lite/status.json').read_text())['phase'], 'failed')
        with closing(sqlite3.connect(out / '.tb-lite/state.sqlite')) as db:
            self.assertEqual(db.execute('SELECT status FROM runs').fetchall(), [('failed',)])
        resumed = subprocess.run([sys.executable, '-m', 'engine.cli', '--outdir', str(out),
                                  '--resume', '--no-progress'], capture_output=True, timeout=30)
        self.assertEqual(resumed.returncode, 0, resumed.stderr.decode())
        self.assertEqual(len(self.calls.read_text().splitlines()), 3)
        self.assertTrue((out / 'Reports/demo/summary.tsv').is_file())
        with closing(sqlite3.connect(out / '.tb-lite/state.sqlite')) as db:
            self.assertEqual(db.execute('SELECT status FROM runs ORDER BY started').fetchall(), [('failed',), ('success',)])


class DatabasePinTests(unittest.TestCase):
    def test_database_and_actual_result_must_match_pinned_commit(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);database=root/'tbdb';database.mkdir()
            files={'ref':'ref.fa','json_db':'mutations.json','snpEff_config':'snpEff.config'}
            for name in (*files.values(),'ref.fa.fai'):(database/name).write_text('fixture')
            variables=database/'variables.json'
            data={'files':files,'version':{'commit':COMMIT[:8]}}
            variables.write_text(json.dumps(data))
            c=load_config();c['pipeline']['profiler_db']=str(database)
            before=prepare(c,{'profile':'local'})
            (database/'mutations.json').write_text('changed')
            self.assertNotEqual(before,prepare(c,{'profile':'local'}))
            result=root/'result.json';result.write_text(json.dumps({'pipeline':{'db_version':{'commit':COMMIT[:8]}}}))
            verify(result,COMMIT)
            result.write_text(json.dumps({'pipeline':{'db_version':{'commit':'0a909094'}}}))
            with self.assertRaises(ValueError):verify(result,COMMIT)
            data['version']['commit']='0a909094';variables.write_text(json.dumps(data))
            with self.assertRaisesRegex(ValueError,'нужна база'):validate_database(database)
            data['version']['commit']=COMMIT;variables.write_text(json.dumps(data))
            (database/'ref.fa.fai').unlink()
            with self.assertRaisesRegex(ValueError,'индекс'):validate_database(database)

    def test_docker_embedded_database_is_subject_to_runtime_verification(self):
        c=load_config()
        self.assertEqual(prepare(c,{'profile':'docker'}),{'commit':COMMIT,'embedded':True})


if __name__=='__main__':unittest.main()
