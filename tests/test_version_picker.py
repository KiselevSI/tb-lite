"""Conda version selection, reset, ownership, and TBDB provenance."""
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from engine.cli import configuration, parser
from engine.config import ROOT, ConfigError, load_config, read_yaml
from engine.provision import conda_pins
from engine.scientific import tbdb
from engine.scientific.verify_tbdb import verify
from engine.version_picker import CATALOG, compile_profile, menu, normalize

PRESETS = ROOT / 'examples/conda-versions'


class VersionProfiles(unittest.TestCase):
    def test_all_presets_and_shipped_defaults(self):
        catalog = read_yaml(CATALOG)
        defaults = read_yaml(PRESETS / 'default.yaml')
        self.assertEqual(defaults, {k: v['default'] for k, v in catalog.items()})
        self.assertEqual(defaults['tbdb'], tbdb.COMMIT)
        self.assertEqual(compile_profile(defaults), {})
        for tool, entry in catalog.items():
            versions = set(entry['versions']) | {entry['default']}
            self.assertEqual(versions, {p.stem for p in (PRESETS / tool).glob('*.yaml')})
            for owner in entry.get('environments', []):
                deps = read_yaml(ROOT / 'environments/conda' / owner / 'environment.yaml')['dependencies']
                declared = [dep.split('::')[-1].replace('==', '=').split('=')[:2] for dep in deps]
                self.assertIn([tool, entry['default']], declared)
            for version in versions:
                with self.subTest(tool=tool, version=version):
                    profile = read_yaml(PRESETS / tool / (version + '.yaml'))
                    self.assertEqual(profile[tool], version)
                    effective = compile_profile(profile)
                    if version == entry['default']:
                        self.assertEqual(effective, {})
                    elif tool == 'tbdb':
                        self.assertEqual(effective['tbdb'], version)
                    else:
                        for owner in entry['environments']:
                            self.assertEqual(effective['packages'][owner][tool], version)

    def test_cli_writes_combines_resets_and_keeps_bad_input_intact(self):
        with tempfile.TemporaryDirectory() as tmp:
            profile = Path(tmp) / 'my versions.yaml'
            def edit(*args):
                return subprocess.run([ROOT / 'tb-lite.sh', 'versions', '--output', profile, *args],
                                      cwd=tmp, capture_output=True, text=True)
            self.assertEqual(edit('--set', 'bcftools=1.25', 'TBProfiler=7.0.1').returncode, 0)
            self.assertEqual(edit('--set', 'SnpSift=5.1d', 'tbdb=15d1d575').returncode, 0)
            saved = profile.read_bytes()
            self.assertEqual(edit('--set', 'bwa=typo').returncode, 2)
            self.assertEqual(saved, profile.read_bytes())
            cmd = ['--workflow', 'matrix', '--profile', 'conda', '--conda-versions', str(profile)]
            config = configuration(parser().parse_args(cmd))
            self.assertEqual(conda_pins(config, 'bcftools'), {'bcftools':'1.25', 'htslib':'1.25'})
            self.assertEqual(conda_pins(config, 'ann_table')['snpsift'], '5.1d')
            self.assertEqual(conda_pins(config, 'profiler')['pathogen-profiler'], '5.5.0')
            self.assertEqual(conda_pins(config, 'ismapper'), {})
            with self.assertRaisesRegex(ConfigError, 'профиль conda'):
                configuration(parser().parse_args([*cmd, '--profile', 'docker']))
            self.assertEqual(edit('--set', 'bcftools=default').returncode, 0)
            updated = configuration(parser().parse_args(cmd))
            self.assertEqual(conda_pins(updated, 'ann_table'), {'snpsift':'5.1d'})
            self.assertEqual(edit('--reset').returncode, 0)
            self.assertEqual(read_yaml(profile), read_yaml(PRESETS / 'default.yaml'))
            restored = load_config(saved=config, overrides={'conda': {'version_profile': compile_profile(read_yaml(profile))}})
            self.assertEqual(restored['conda']['version_profile'], {})
            self.assertEqual(conda_pins(restored, 'profiler'), {})

    def test_interactive_menu_and_validation(self):
        catalog = read_yaml(CATALOG)
        selected = {}
        with patch('builtins.input', side_effect=['1', '1', 's']), patch('builtins.print'):
            self.assertTrue(menu(catalog, selected))
        self.assertEqual(selected, {'fastp': catalog['fastp']['versions'][0]})
        with patch('builtins.input', side_effect=['d', 's']), patch('builtins.print'):
            self.assertTrue(menu(catalog, selected))
        self.assertEqual(selected, {})
        for bad in ({'fastp': 1.4}, {'tbdb': 'master'}, {'BWA':'default', 'bwa':'default'}):
            with self.assertRaises(ConfigError):
                normalize(catalog, bad)

    def test_profiler_major_and_database_are_compatible(self):
        newest = compile_profile({'tb-profiler':'7.0.1'})
        self.assertTrue(newest['tbdb'].startswith('52745ee7'))
        with self.assertRaisesRegex(ConfigError, 'несовместим'):
            compile_profile({'tb-profiler':'7.0.1', 'tbdb':tbdb.COMMIT})
        self.assertNotIn('tbdb', compile_profile({'tb-profiler':'6.6.5'}))

    def test_older_profiler_uses_private_flat_database(self):
        config = load_config(overrides={'workflow':'wgs', 'profile':'conda',
                                        'conda':{'version_profile':compile_profile({'tb-profiler':'6.6.5'})}})
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            env = {'profile':'conda', 'executables':{'tb-profiler':{'path':'tb-profiler'}}}

            def fake_cache(cfg, kind, recipe, build, validate, **kwargs):
                with patch.object(tbdb, 'run_command') as run, patch.object(tbdb.subprocess, 'check_output', return_value=tbdb.COMMIT):
                    build(root, root / 'log', 1)
                args = run.call_args.args[0]
                self.assertIn('--load', args)
                self.assertNotIn('--create_index', args)
                self.assertEqual(args[args.index('--db_dir') + 1], str(root / 'flat'))
                db = root / 'flat'
                (db / 'snpeff').mkdir(parents=True)
                files = {'ref':'tbdb.fasta','json_db':'tbdb.dr.json'}
                for name in (*files.values(),'tbdb.fasta.fai','snpeff/snpEff.config'):
                    (db / name).touch()
                (db / 'tbdb.variables.json').write_text(json.dumps({'files':files, 'version':{'commit':tbdb.COMMIT[:8]}}))
                return {'path':str(root), 'validation':validate(root)}

            with patch.object(tbdb, 'cached_build', fake_cache):
                info = tbdb.prepare(config, env, create=True)
            self.assertTrue(info['flat'])
            self.assertEqual(info['path'], str(root / 'flat'))

    def test_selected_database_build_cache_and_actual_result(self):
        sha = next(x for x in read_yaml(CATALOG)['tbdb']['versions'] if x.startswith('618cf0ff'))
        config = load_config(overrides={'workflow':'wgs', 'profile':'conda',
                                        'conda':{'version_profile':compile_profile({'tbdb':sha})}})
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            prefix = root / 'source/tbdb'
            prefix.mkdir(parents=True)
            files = {'ref':'ref', 'json_db':'index.json', 'snpEff_config':'snpEff.config'}
            for file in (*files.values(), 'ref.fai'):
                (prefix / file).touch()
            (prefix / 'variables.json').write_text(json.dumps({'files':files, 'version':{'commit':sha[:8]}}))
            env = {'profile':'conda', 'executables':{'tb-profiler':{'path':'tb-profiler'}}}
            def fake_cache(cfg, kind, recipe, build, validate, **kwargs):
                self.assertEqual((kind, recipe['commit']), ('databases', sha))
                dest = root / 'build'
                dest.mkdir()
                with patch.object(tbdb, 'run_command') as run, patch.object(tbdb.subprocess, 'check_output', return_value=sha):
                    build(dest, root / 'log', 1)
                self.assertEqual(run.call_args_list[1].args[0][-1], sha)
                self.assertEqual(run.call_args.args[0][-1], sha[:8])
                return {'path':str(root), 'validation':validate(root)}
            with patch.object(tbdb, 'cached_build', fake_cache):
                self.assertEqual(tbdb.prepare(config, env, create=True)['commit'], sha)
            config['pipeline']['profiler_db'] = str(prefix)
            self.assertEqual(tbdb.prepare(config, env)['commit'], sha)
            result = root / 'result.json'
            result.write_text(json.dumps({'pipeline': {'db_version':{'commit':sha[:8]}}}))
            verify(result, sha)
            with self.assertRaises(ValueError):
                verify(result, tbdb.COMMIT)
