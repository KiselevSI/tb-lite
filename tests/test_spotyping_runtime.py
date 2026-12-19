"""Conda SpoTyping must fail in preflight, or run with the declared binary owners."""
import subprocess
from pathlib import Path
from unittest.mock import patch

from engine.config import read_yaml
from engine.environments import inspect
from engine.spotyping_runtime import RECIPE, primary_pins
from test_scientific import ScientificFixture
from engine.model import plan
from engine.provision import conda_environment
from engine.scientific.commands import prepare


def executable(folder, name, shell):
    p = folder / 'bin' / name
    p.write_text('#!/bin/sh\n' + shell + '\n')
    p.chmod(0o755)
    return p


class SpoTypingTests(ScientificFixture):
    def setUp(self):
        super().setUp()
        self.primary = self.root / 'script prefix'
        self.peer = self.root / 'BLAST prefix'
        for root in (self.primary, self.peer):
            (root/'bin').mkdir(parents=True)
            (root/'conda-meta').mkdir()
        executable(self.primary, 'python', 'echo 2.7.15')
        executable(self.primary, 'SpoTyping.py', 'echo "SpoTyping.py 2.1"')
        for tool in ('blastn', 'makeblastdb'):
            executable(self.peer, tool, f'echo "{tool}: 2.17.0+"')
            executable(self.primary, tool, 'exit 71')
        self.spec = dict(name='spotyping', adapter='spotyping', environment='spotyping', enabled=True)

    def test_rejects_python16_and_does_not_swallow_syntax_error(self):
        cfg = self.config(environments={'spotyping': {'profile':'conda', 'conda_prefix':str(self.primary)}})
        executable(self.primary, 'python', 'echo 1.6')
        with self.assertRaisesRegex(ValueError, 'обнаружен 1.6'):
            inspect(cfg, [self.spec])
        executable(self.primary, 'python', 'echo 2.7.15')
        executable(self.primary, 'SpoTyping.py', 'echo "SyntaxError" >&2; exit 1')
        with self.assertRaisesRegex(ValueError, 'SyntaxError'):
            inspect(cfg, [self.spec])

    def test_managed_stage_invokes_both_companion_binaries(self):
        cfg = self.config(profile='conda', tools={'environment_versions': {'spotyping': {'blast':'2.17.0'}}})
        def install(config, name, definition, **kwargs):
            if Path(definition['environment_file']) == RECIPE:
                self.assertNotIn('blast', kwargs['pins'])
                return self.primary, None
            self.assertEqual(kwargs['pins']['blast'], '2.17.0')
            self.assertEqual(Path(definition['environment_file']), RECIPE.with_name('blast.yaml'))
            return self.peer, {'recipe_sha256':'test'}
        executable(self.primary, 'SpoTyping.py', """
if [ "$1" = --version ]; then echo "SpoTyping.py 2.1"; exit; fi
while [ "$1" != -o ]; do shift; done
blastn -version > "$2" && makeblastdb -version > "$2.log"
""")
        with patch('engine.provision.conda_prefix', side_effect=install), patch('engine.spotyping_runtime.conda_prefix', side_effect=install):
            info = inspect(cfg, [self.spec])['spotyping']
        self.assertEqual(info['tool_versions']['python'], '2.7.15')
        self.assertEqual(info['tool_versions']['blastn'], '2.17.0+')
        tasks = plan(cfg)
        task = tasks['spotyping:A']
        task.work = self.root/'task'
        (task.work/'.engine').mkdir(parents=True)
        cmd = prepare(task, cfg, tasks, info)
        subprocess.run(cmd, cwd=task.work, env=conda_environment(self.primary), check=True)
        self.assertEqual((task.work/'public/spotyping/A/A').read_text(), 'blastn: 2.17.0+\n')
        self.assertEqual((task.work/'public/spotyping/A/A.log').read_text(), 'makeblastdb: 2.17.0+\n')

    def test_recipe_constrains_interpreter_and_custom_prefix_is_self_contained(self):
        self.assertIn('conda-forge::python==2.7.15', read_yaml(RECIPE)['dependencies'])
        cfg = self.config(tools={'versions':{'blast':'2.16.0'}})
        self.assertEqual(primary_pins(cfg, {'conda_prefix':str(self.primary)}), {'blast':'2.16.0'})
        cfg['tools']['versions']['python'] = '1.6'
        with self.assertRaisesRegex(ValueError, 'запрошен 1.6'):
            primary_pins(cfg, {'environment_file': str(RECIPE)})
