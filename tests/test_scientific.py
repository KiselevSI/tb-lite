"""Scientific migration contracts using tiny generated inputs and existing report fixtures."""
import copy
import gzip
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import yaml
from engine.config import load_config
from engine.model import plan
from engine.scientific import control
from engine.scientific.graph import skip_reason
from engine.storage import publication_manifest, publish, valid_artifacts
from engine.state import State


class ScientificFixture(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix='.tb-migrate-', dir=Path.home())
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.assets = self.root / 'assets'
        self.assets.mkdir()
        self.fq = self.root / 'reads.fastq.gz'
        with gzip.open(self.fq, 'wt') as stream:
            stream.write('@synthetic\nACGT\n+\nIIII\n')
        self.csv = self.root / 'samples.csv'
        self.csv.write_text(f'sample,fastq_1,fastq_2\nA,{self.fq},{self.fq}\nB,{self.fq},\n')
        p = {}  # Default run is unpartitioned; explicit batch mode is tested separately.
        for key in ('reference', 'rd_db', 'is6110', 'spoldb4', 'chr_name', 'levels', 'gbk', 'h37rv_feature_table', 'multiqc_config'):
            path = self.assets / key
            path.write_text('synthetic resource\n')
            p[key] = str(path)
        cache = self.assets / 'snpeff'
        cache.mkdir()
        (cache / 'snpEff.config').write_text('synthetic')
        p['snpeff_data_dir'] = str(cache)
        from engine.scientific.tbdb import COMMIT
        database = self.root / 'tbdb'
        database.mkdir()
        files = {'ref': 'reference.fa', 'json_db': 'mutations.json', 'snpEff_config': 'snpEff.config'}
        for name in (*files.values(), 'reference.fa.fai'):
            (database / name).write_text('synthetic database fixture\n')
        (database / 'variables.json').write_text(json.dumps({'version': {'commit': COMMIT[:8]}, 'files': files}))
        p['profiler_db'] = str(database)
        self.options = dict(workflow='wgs', input=str(self.csv), outdir=str(self.root / 'out'), pipeline=p,
                            resources={'max_cpus': 12, 'max_memory': '24GB', 'max_jobs': 3},
                            display={'enabled': False, 'refresh_interval': .05})

    def config(self, **updates):
        return load_config(overrides={**self.options, **updates})

    def run_control(self, payload):
        cwd = Path.cwd()
        os.chdir(self.root)
        try:
            control.run(payload)
        finally:
            os.chdir(cwd)
        return json.loads((self.root / 'products/decision.json').read_text())


class ScientificGraphTests(ScientificFixture):
    def test_sra_shared_setup_does_not_count_as_a_third_sample(self):
        import time
        from engine.progress import snapshot
        from engine.resources import Resources
        self.csv.write_text('SRR1\nSRR2\nSRR1\n')
        config = self.config(pipeline=dict(self.options['pipeline'], input_mode='sra'))
        tasks = plan(config)
        tasks['sra_settings:cohort'].state = 'running'
        result = snapshot(tasks, config, Resources(**config['resources']), 'test',
                          'running', time.monotonic(), [], None)
        group = next(group for group in result['groups'] if group['label'] == 'SRA')
        programs = {p['name']: p['counts'] for p in group['programs']}
        self.assertEqual((result['records']['total'], group['counts']['total']), (2, 2))
        self.assertEqual(group['state'], 'running')
        self.assertEqual(programs['sra_settings']['running'], 1)
        self.assertEqual(programs['sra_prefetch']['total'], 2)

    def test_tools_config_freebayes_argv_and_resume(self):
        from engine.cli import configuration, parser
        from engine.scientific.commands import Script, variant_script
        import shlex
        base = self.root / 'base.yaml'
        base.write_text(yaml.safe_dump(self.options))
        extra = self.root / 'tools.yaml'
        extra.write_text('options:\n  freebayes:\n    --min-base-quality: 26\n'
                         '    --max-complex-gap: null\n    --min-alternate-count: 3\n')
        config = configuration(parser().parse_args(['--config', str(base), '--tools-config', str(extra)]))
        tasks = plan(config)
        t = tasks['freebayes:A']
        b = Script(t, config, tasks)
        b.bam = lambda: 'a path/sample.bam'
        b.reference = lambda: 'ref.fa'
        variant_script(b)
        cmd = shlex.split(next(line for line in b.lines if line.startswith('freebayes ')))
        self.assertEqual(cmd, ['freebayes', '-f', 'ref.fa', '--ploidy', '1',
            '--min-mapping-quality', '20', '--min-base-quality', '26', '--min-coverage', '10',
            '--min-alternate-fraction', '0.8', '--min-alternate-count', '3', 'a path/sample.bam',
            '>', 'A.freebayes.vcf'])
        restored = plan(load_config(saved=config))
        self.assertEqual(restored[t.key].module['tool_args'], t.module['tool_args'])
        plain = plan(self.config())
        self.assertEqual(plain['mapping:A'].module, tasks['mapping:A'].module)
        self.assertIn('--max-complex-gap', plain[t.key].module['tool_args'])
        for bad in ({'--bam': 'other.bam'}, {'--min-base-quality': '20; true'}, {'--ploidy': False}):
            with self.assertRaises(ValueError):
                self.config(tools={'options': {'freebayes': bad}})

    def test_conda_prefix_owns_bwa_and_resume_reselects_builtin_recipe(self):
        from engine.environments import inspect
        mixed = self.config(profile='conda', environments={'samtools': {'profile': 'local'}})
        self.assertTrue(mixed['environments']['bwa']['environment_file'].endswith('/combined.yaml'))
        pure = load_config(saved=mixed, overrides={'environments': {'samtools': {'profile': 'conda'}}})
        definition = pure['environments']['bwa']
        self.assertTrue(definition['environment_file'].endswith('/bwa/environment.yaml'))
        definition['conda_prefix'] = str(self.root / 'missing-bwa')
        (Path(definition['conda_prefix']) / 'conda-meta').mkdir(parents=True)
        host = self.root / 'bwa'
        host.write_text('#!/bin/sh\nexit 0\n')
        host.chmod(0o755)
        with patch.dict(os.environ, PATH=str(self.root) + ':' + os.environ['PATH']):
            with self.assertRaisesRegex(ValueError, 'не найдена: bwa'):
                inspect(pure, [plan(pure)['reference_index:cohort'].module])

    def test_docker_prepares_profiler_bam_with_canonical_samtools(self):
        tasks = plan(self.config(profile='docker'))
        prep = tasks['profiler_bam:A']
        self.assertEqual(prep.module['environment'], 'samtools')
        self.assertIn(prep.key, tasks['profiler:A'].needs)
        self.assertIn('dedup:A', prep.needs)
        self.assertEqual(prep.module['condition'], ('gate:A', 'passed'))

    def test_batching_is_opt_in_and_saved_configuration_is_preserved(self):
        plain = self.config()
        self.assertEqual(plain['pipeline']['batch_size'], 0)
        self.assertFalse(any(t.module.get('batch') for t in plan(plain).values()))
        batched = self.config(pipeline=dict(self.options['pipeline'], batch_size=1))
        self.assertEqual({t.module.get('batch') for t in plan(batched).values()} - {None}, {1, 2})
        restored = load_config(saved=batched)
        self.assertEqual(restored['pipeline']['batch_size'], 1)
        self.assertEqual(plan(restored)['fastp:B'].module['batch'], 2)
        disabled = load_config(saved=batched, overrides={'pipeline': {'batch_size': 0}})
        self.assertFalse(any(t.module.get('batch') for t in plan(disabled).values()))
        from engine.scientific.batches import prepare
        out = self.root / 'saved-batch-plan'
        prepare(batched, plan(batched), out, False)
        with self.assertRaisesRegex(ValueError, 'batch-size изменён'):
            prepare(disabled, plan(disabled), out, True)
        sample_config = load_config(ROOT / 'examples/wgs.yaml')
        self.assertEqual(sample_config['pipeline']['batch_size'], 0)
        self.assertEqual(load_config(ROOT / 'examples/batches.yaml')['pipeline']['batch_size'], 500)

    def test_all_scientific_stages_fail_after_two_attempts(self):
        import sqlite3
        from contextlib import closing
        from engine.scheduler import run
        # A saved/custom generic error policy cannot make the application ignore
        # failures or accidentally multiply its retry count.
        for key in ('reference_fai:cohort', 'fastp:A', 'report_final:cohort'):
            with self.subTest(key=key):
                c = self.config(outdir=str(self.root / key.replace(':', '-')),
                                errors={'strategy': 'ignore', 'max_retries': 99})
                tasks = plan(c)
                self.assertEqual({(t.module['error_strategy'], t.module['max_retries']) for t in tasks.values()},
                                 {('retry_terminate', 1)})
                task = tasks[key]
                task.needs = ()
                task.module['wait_for'] = []
                environment = {task.module['environment']: dict(profile='local', python=sys.executable, version='synthetic')}
                # Only inject a failing subprocess; no scientific input/tool is run.
                with patch('engine.scientific.commands.prepare', return_value=[sys.executable, '-c', 'raise SystemExit(19)']), \
                     patch('engine.scientific.graph.skip_reason', return_value=''):
                    self.assertEqual(run(c, {key: task}, environment), 1)
                self.assertEqual((task.state, task.attempt), ('failed', 2))
                out = Path(c['outdir'])
                with closing(sqlite3.connect(out / '.tb-lite/state.sqlite')) as db:
                    self.assertEqual(db.execute('SELECT attempt, exit_code FROM attempts ORDER BY attempt').fetchall(), [(1, 19), (2, 19)])
                self.assertIn('Попытка 2/2', (out / 'logs/error.log').read_text())
                self.assertEqual(json.loads((out / '.tb-lite/status.json').read_text())['phase'], 'failed')

    def test_mosdepth_publication_with_prepared_programs(self):
        # Opt-in real-tool regression: a generated 100-base reference and one
        # aligned read, never a user's BAM/reference or a pipeline invocation.
        mosdepth, samtools = os.environ.get('TB_LITE_TEST_MOSDEPTH'), os.environ.get('TB_LITE_TEST_SAMTOOLS')
        if not mosdepth or not samtools:
            self.skipTest('set TB_LITE_TEST_MOSDEPTH and TB_LITE_TEST_SAMTOOLS for the prepared-program smoke')
        from engine.scientific.commands import prepare
        c = self.config()
        reference = Path(c['pipeline']['reference'])
        reference.write_text('>synthetic\n' + 'ACGT' * 25 + '\n')
        sam = self.root / 'one-read.sam'
        sam.write_text('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:synthetic\tLN:100\n'
                       'one\t0\tsynthetic\t1\t60\t20M\t*\t0\t0\t' + 'ACGT' * 5 + '\t' + 'I' * 20 + '\n')
        alignments = self.root / 'alignments'
        alignments.mkdir()
        bam = alignments / 'A.dedup.bam'
        for argv in ([samtools, 'view', '-b', '-o', str(bam), str(sam)],
                     [samtools, 'index', str(bam)], [samtools, 'faidx', str(reference)]):
            result = subprocess.run(argv, capture_output=True, text=True, timeout=30)
            self.assertEqual(result.returncode, 0, result.stderr)
        tasks = plan(c)
        for key, path in (('dedup:A', alignments), ('reference_fai:cohort', self.assets)):
            tasks[key].state = 'success'
            tasks[key].artifacts = {'data': {'path': str(path)}}
        task = tasks['mosdepth:A']
        task.work = self.root / 'mosdepth-task'
        (task.work / '.engine').mkdir(parents=True)
        argv = prepare(task, c, tasks, dict(python=sys.executable))
        environment = dict(os.environ, PATH=str(Path(mosdepth).parent) + ':' + os.environ['PATH'])
        result = subprocess.run(argv, cwd=task.work, env=environment, capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)
        output = task.work / 'public/stats/mosdepth/A'
        self.assertEqual({path.name for path in output.iterdir()}, {
            'A.mosdepth.global.dist.txt', 'A.mosdepth.summary.txt', 'A.per-base.bed.gz', 'A.per-base.bed.gz.csi'})

    def test_single_end_optional_skip_does_not_mark_sample_rejected(self):
        import time
        from engine.progress import snapshot
        from engine.resources import Resources
        c = self.config()
        tasks = plan(c)
        for task in tasks.values():
            task.state = 'success'
        tasks['ismapper:B'].state = 'skipped'
        tasks['ismapper:B'].reason = 'ISMapper применяется только к paired-end'
        data = snapshot(tasks, c, Resources(**c['resources']), 'synthetic', 'success', time.monotonic(), [], None)
        self.assertEqual(data['records']['success'], 2)
        self.assertEqual(data['records']['skipped'], 0)
        ismapper = next(program for group in data['groups'] for program in group['programs'] if program['name'] == 'ismapper')
        self.assertEqual(ismapper['counts']['skipped'], 1)

    def test_scientific_branches_and_exact_gates(self):
        tasks = plan(self.config())
        self.assertIn('shards:cohort', tasks)
        self.assertNotIn('matrix_merge:cohort', tasks)
        self.assertIn('report_final:cohort', tasks)
        self.assertEqual(tasks['freebayes:A'].module['condition'], ('gate:A', 'passed'))
        self.assertNotIn('gate:A', tasks['fastqc:A'].needs)
        self.assertIn('snp_finalize:cohort', tasks)
        self.assertTrue(tasks['ismapper:B'].module['paired_only'])
        self.assertEqual(tasks['view:A'].cpus, 6)
        self.assertEqual(tasks['shards:cohort'].memory, 8 * 1024**3)

    def test_fastq_validation_and_legacy_boundary_overlap(self):
        payload = dict(op='validate_raw', sample='A', reads=[str(self.fq)])
        self.assertTrue(self.run_control(payload)['valid'])
        self.fq.write_bytes(b'broken')
        result = self.run_control(payload)
        self.assertFalse(result['valid'])
        self.assertEqual(result['diagnostic'][2], 'reads.fastq.gz:invalid_gzip')
        wgs, flag = self.root / 'metrics', self.root / 'flag'
        wgs.write_text('# metadata\nterritory\tmean\tx\tmedian\n1\t31.5\t0\t30\n')
        flag.write_text('90 + 0 mapped (90.00% : N/A)\n')
        result = self.run_control(dict(op='gate', sample='A', wgs=str(wgs), flagstat=str(flag), pipeline=self.config()['pipeline']))
        self.assertTrue(result['passed'])
        self.assertEqual(result['diagnostic'], ['A', '90.0', '31.5', '30.0'])

    def test_kraken_two_databases_and_skip_switches(self):
        p = dict(self.options['pipeline'], kraken2_db=str(self.assets), kraken2_db_2=str(self.assets),
                 kraken2_db_label='DB one', kraken2_db_label_2='DB two', skip_snp_db=True, skip_snp_matrix=True)
        tasks = plan(self.config(pipeline=p, reports={'skip': True}))
        self.assertIn('kraken_db2:B', tasks)
        self.assertIn('combine_db1:cohort', tasks)
        self.assertNotIn('gate:A', tasks['kraken_db1:A'].needs)
        self.assertNotIn('shards:cohort', tasks)
        self.assertNotIn('report_final:cohort', tasks)

    def test_invalid_ids_and_r2_only(self):
        self.csv.write_text(f'sample,fastq_1,fastq_2\nA,,{self.fq}\n')
        tasks = plan(self.config())
        self.assertEqual(tasks['validate_raw:A'].item['reads'], [str(self.fq)])
        self.csv.write_text(f'sample,fastq_1\n../bad,{self.fq}\n')
        with self.assertRaisesRegex(ValueError, 'ID'):
            plan(self.config())

    def test_directory_publication_tracks_nonreport_files_and_cache(self):
        from engine.model import Task
        out = self.root / 'out'
        out.mkdir()
        state = State(out / 'test.sqlite')
        self.addCleanup(state.close)
        task = Task('is:A', dict(outputs={'public': 'public'}, publish={'public': {'path': '', 'policy': 'keep'}}), {'id': 'A'}, ())
        task.work = self.root / 'work'
        task.work.mkdir()
        tree = task.work / 'public/is6110/paired/A/results'
        tree.mkdir(parents=True)
        (tree / 'align.bam').write_bytes(b'synthetic alignment')
        (tree / 'calls_table.txt').write_text('synthetic calls\n')
        task.artifacts = publish(task, out, 'run', state)
        task.state = 'success'
        self.assertTrue(valid_artifacts(task.artifacts))
        self.assertIn('is6110/paired/A/results/align.bam', publication_manifest({task.key: task}, out))
        (out / 'is6110/paired/A/results/align.bam').unlink()
        self.assertFalse(valid_artifacts(task.artifacts))

    def test_existing_input_aliases_and_conflicts(self):
        from engine.cli import configuration, parser
        config = self.root / 'config.yaml'
        config.write_text(yaml.safe_dump(self.options))
        for alias, workflow, mode in (('--samples', 'wgs', 'fastq'), ('--sra_ids', 'wgs', 'sra'),
                                      ('--vcf_list', 'annotation', 'fastq'), ('--vcf_input', 'matrix', 'fastq')):
            value = configuration(parser().parse_args(['--config', str(config), alias, str(self.csv)]))
            self.assertEqual(value['workflow'], workflow)
            self.assertEqual(value['pipeline']['input_mode'], mode)
        with self.assertRaisesRegex(ValueError, 'Конфликт'):
            configuration(parser().parse_args(['--input', '/different.csv', '--samples', str(self.csv)]))

    def test_source_reader_locks_producer_without_touching_data(self):
        from engine.storage import output_lock, source_lock
        source = self.root / 'source'
        c = dict(outdir=str(self.root / 'out'), pipeline=dict(input_dir=str(source)))
        with output_lock(source):
            with self.assertRaisesRegex(RuntimeError, 'Источник занят'):
                with source_lock(c):
                    pass
        with source_lock(c):
            with self.assertRaisesRegex(RuntimeError, 'занят другим'):
                with output_lock(source):
                    pass

    def test_partial_shards_cannot_publish_success(self):
        from engine.scientific.verify_shards import verify
        files = []
        for sample in ('A', 'B'):
            path = self.root / (sample + '.vcf')
            path.write_text('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + sample + '\n')
            files.append(str(path))
        listing, samples = self.root / 'vcfs.txt', self.root / 'samples.txt'
        listing.write_text('\n'.join(files) + '\n')
        samples.write_text('A\n')
        with self.assertRaisesRegex(ValueError, 'Incomplete SNP shard cohort'):
            verify(listing, samples)
        samples.write_text('A\nB\n')
        verify(listing, samples)

    def test_input_hash_heartbeat_and_local_executable_identity(self):
        from engine.scientific.inputs import input_signature
        from engine.environments import inspect
        tasks = plan(self.config())
        events = []
        input_signature(self.config(), tasks, lambda path, count: events.append((str(path), count)))
        self.assertTrue(any(path == str(self.fq) for path, _ in events))
        fakebin = self.root / 'bin'
        fakebin.mkdir()
        executable = fakebin / 'fastp'
        executable.write_text('#!/bin/sh\necho fastp 0.test\n')
        executable.chmod(0o755)
        with patch.dict(os.environ, PATH=str(fakebin) + ':' + os.environ['PATH']):
            first = inspect(self.config(), [tasks['fastp:A'].module])
            executable.write_text('#!/bin/sh\n# changed executable, same version\necho fastp 0.test\n')
            second = inspect(self.config(), [tasks['fastp:A'].module])
        self.assertNotEqual(first['fastp']['executables'], second['fastp']['executables'])

    def test_java_jar_changes_invalidate_environment(self):
        from engine.environments import inspect
        tasks = plan(self.config())
        fakebin = self.root / 'java-tools'
        fakebin.mkdir()
        executable = fakebin / 'picard'
        executable.write_text('#!/bin/sh\necho Version:0.test\n')
        executable.chmod(0o755)
        jar = fakebin / 'picard.jar'
        jar.write_bytes(b'old synthetic jar')
        with patch.dict(os.environ, PATH=str(fakebin) + ':' + os.environ['PATH']):
            first = inspect(self.config(), [tasks['dedup:A'].module])
            jar.write_bytes(b'new synthetic jar with same launcher/version')
            second = inspect(self.config(), [tasks['dedup:A'].module])
        self.assertNotEqual(first['picard']['java_artifacts'], second['picard']['java_artifacts'])

    def test_lowercase_snpsift_launcher_is_supported(self):
        from engine.environments import inspect
        tasks = plan(self.config(pipeline=dict(self.options['pipeline'], snp_matrix=True)))
        fakebin = self.root / 'lowercase-tools'
        fakebin.mkdir()
        for name in ('bcftools', 'snpSift'):
            executable = fakebin / name
            executable.write_text('#!/bin/sh\necho ' + name + ' 0.test\n')
            executable.chmod(0o755)
        with patch.dict(os.environ, PATH=str(fakebin) + ':' + os.environ['PATH']):
            environment = inspect(self.config(), [tasks['matrix_table:cohort'].module])
        self.assertEqual(environment['ann_table']['executables']['SnpSift']['path'], str(fakebin / 'snpSift'))
        self.assertIn('0.test', environment['ann_table']['tool_versions']['SnpSift'])

    def test_docker_mounts_collapse_source_descendants_but_keep_external_target(self):
        from engine.environments import command
        task = plan(self.config())['fastp:A']
        source = self.root / 'source'
        source.mkdir()
        outside = self.root / 'outside'
        outside.mkdir()
        task.external_inputs = [str(source / f'sample{i}/metrics.tsv') for i in range(2000)] + [str(outside / 'linked.tsv')]
        task.module['external'] = []
        task.item['reads'] = []
        task.work, task.container_name = self.root / 'work', 'synthetic'
        c = self.config(pipeline=dict(self.options['pipeline'], input_dir=str(source)))
        c['input'] = None
        argv = command(task, ['true'], c, dict(profile='docker', docker='docker', image_id='sha256:synthetic'))
        binds = [argv[i + 1] for i, value in enumerate(argv) if value == '-v']
        self.assertEqual(len(binds), 4)  # repository, outdir, source, external symlink target
        self.assertIn(f'{outside}:{outside}:ro', binds)
        self.assertNotIn('_JAVA_OPTIONS=-Xlog:perf+memops=off', argv)

    def test_failed_generation_extra_publications_are_retired(self):
        from engine.model import Task
        from engine.storage import atomic_json, reconcile_publications
        out = self.root / 'published'
        out.mkdir()
        state = State(out / 'test.sqlite')
        self.addCleanup(state.close)
        state.start_run('first', {'workflow': 'wgs'})
        current = {}
        for sample in ('A', 'B'):
            task = Task('fastp:' + sample, dict(outputs={'public': 'public'}, publish={'public': {'path': '', 'policy': 'keep'}}), {'id': sample}, ())
            task.work = self.root / sample
            path = task.work / 'public/fastp' / sample / (sample + '.json')
            path.parent.mkdir(parents=True)
            path.write_text('{}')
            task.artifacts = publish(task, out, 'run' + sample, state)
            task.state = 'success'
            if sample == 'A':
                current = publication_manifest({task.key: task}, out)
                atomic_json(out / '.tb-lite/last-success-publications.json', dict(workflow='wgs', files=current))
            # B deliberately has ownership but no completed manifest (crashed run).
        result = reconcile_publications(current, out, 'final', state, 'wgs')
        self.assertEqual(set(result), set(current))
        self.assertFalse((out / 'fastp/B/B.json').exists())
        self.assertTrue((out / '.tb-lite/history/final/retired/fastp/B/B.json').exists())
        self.assertIsNone(state.owner('fastp/B/B.json'))

    def test_sigterm_during_input_hash_records_interrupted(self):
        import signal
        from engine.scheduler import run
        c = self.config(benchmark={'enabled': True})
        tasks = plan(c)
        def terminate(*args, **kwargs):
            os.kill(os.getpid(), signal.SIGTERM)
        with patch('engine.scientific.inputs.input_signature', side_effect=terminate):
            with self.assertRaises(KeyboardInterrupt):
                run(c, tasks, {}, rehash_fastq=True)
        out = Path(c['outdir'])
        self.assertEqual(json.loads((out / '.tb-lite/run.json').read_text())['phase'], 'interrupted')
        self.assertEqual(json.loads((out / '.tb-lite/status.json').read_text())['phase'], 'interrupted')
        self.assertTrue(next((out / 'benchmark').glob('*/benchmark.html')).is_file())


class RealReportAdapters(unittest.TestCase):
    def test_existing_functions_under_common_scheduler_and_resume(self):
        import test_batch_reports as fixtures
        if not fixtures.HAS_EXCEL:
            self.skipTest('prepared report Python dependencies unavailable')
        fixture = fixtures.SyntheticReports('runTest')
        fixture.setUp()
        self.addCleanup(fixture.doCleanups)
        out = fixture.root / 'engine'
        config = fixture.root / 'engine.yaml'
        config.write_text(yaml.safe_dump(dict(workflow='reports', profile='local',
            pipeline=dict(input_dir=str(fixture.source), skip_multiqc=True, snp_sort_mem='1M',
                          gbk=str(fixture.root / 'assets/h37rv.gbk'), spoldb4=str(fixture.root / 'assets/spoldb4/spoldb4_reference.tsv')),
            resources=dict(max_cpus=8, max_memory='16GB', max_jobs=3), display=dict(enabled=False))))
        argv = [sys.executable, '-m', 'engine.cli', '--config', str(config), '--outdir', str(out)]
        environment = dict(os.environ, PATH=str(Path(sys.executable).parent) + ':' + os.environ['PATH'])
        first = subprocess.run(argv, cwd=ROOT, env=environment, capture_output=True, text=True, timeout=60)
        self.assertEqual(first.returncode, 0, first.stderr)
        legacy = fixture.collect('--with-kraken', '--no-progress')
        self.assertEqual(legacy.returncode, 0, legacy.stderr)
        from engine.compatibility import compare
        result = compare(fixture.out, out / 'Reports')
        self.assertEqual(result['missing'], [])
        self.assertEqual(result['extra'], [])
        self.assertEqual(result['changed'], ['tb-platform/snp/import_snp.sql'])
        old_sql = (fixture.out / 'tb-platform/snp/import_snp.sql').read_text()
        new_sql = (out / 'Reports/tb-platform/snp/import_snp.sql').read_text()
        self.assertEqual(old_sql.replace(str(fixture.out), str(out / 'Reports')), new_sql)
        resumed = subprocess.run(argv + ['--resume'], cwd=ROOT, env=environment, capture_output=True, text=True, timeout=60)
        self.assertEqual(resumed.returncode, 0, resumed.stderr)
        recovery = json.loads((out / '.tb-lite/recovery.json').read_text())
        self.assertEqual(recovery['restored'], recovery['total'])


class ScientificExecutableGraph(ScientificFixture):
    def external_tools(self, options):
        fakebin = self.root / 'fake tools'
        fakebin.mkdir()
        script = fakebin / 'fake.py'
        shutil.copyfile(ROOT / 'tests/scientific_fake_tools.py', script)
        script.chmod(0o755)
        for name in ('fastp', 'repair.sh', 'bbversion.sh', 'fastqc', 'bwa', 'samtools', 'picard',
                     'tb_mix.py', 'freebayes', 'bgzip', 'bcftools', 'snpEff', 'tblg', 'SpoTyping.py',
                     'mosdepth', 'tb-profiler', 'ismap', 'kraken2', 'bracken', 'combine_bracken_outputs.py', 'multiqc', 'SnpSift',
                     'prefetch', 'fasterq-dump', 'vdb-config', 'vdb-validate', 'pigz'):
            (fakebin / name).symlink_to(script)
        (self.assets / 'rd_db').write_text('NC_000962.3\t10\t20\tRD_test\n')
        (self.assets / 'spoldb4').write_text('octal\tsit\n0123\tX\n')
        (self.assets / 'gbk').write_text('LOCUS       MOCK                       1 bp    DNA     linear   UNK 01-JAN-2000\n'
                                     'DEFINITION  Dummy.\nACCESSION   MOCK\nORIGIN\n        1 n\n//\n')
        (self.assets / 'h37rv_feature_table').write_text('# feature\tlocus_tag\tname\tstrand\nCDS\tRv0001\tgene\t+\n')
        configuration = self.root / 'scientific.yaml'
        configuration.write_text(yaml.safe_dump(options))
        # Substitute external programs in the test process only. Production PATH
        # correctly prefers repository scripts such as tb_mix.py and rd_scan.py.
        driver = """
import os, sys
from engine.scientific.commands import Script
original = Script.__init__
def fixture_path(self, *args):
    original(self, *args)
    import shlex
    self.lines.insert(3, 'export PATH=' + shlex.quote(os.environ['FAKE_TOOLS']) + ':"$PATH"')
Script.__init__ = fixture_path
import engine.scientific.commands as commands
prepare = commands.prepare
def fail_report(task, *args):
    if os.environ.get('FAKE_EXPECT_PRUNED') and task.item['id'] == 'B':
        producer = args[1]['fastp:A']
        assert producer.artifacts['data'].get('pruned'), 'batch A was not checkpointed'
        assert not __import__('pathlib').Path(producer.artifacts['data']['path']).exists(), 'batch A data still present'
    if os.environ.get('FAKE_FAIL_REPORT') and task.module.get('report_key') == 'final':
        return [sys.executable, '-c', 'raise SystemExit(29)']
    return prepare(task, *args)
commands.prepare = fail_report
from engine.cli import main
sys.exit(main())
"""
        argv = [sys.executable, '-c', driver, '--config', str(configuration)]
        environment = dict(os.environ, FAKE_TOOLS=str(fakebin), PATH=str(fakebin) + ':' + str(Path(sys.executable).parent) + ':' + os.environ['PATH'])
        return argv, environment

    def test_conda_alignment_pipe_and_separate_profiler_preparation(self):
        import shlex
        import sqlite3
        from contextlib import closing
        self.csv.write_text(f'sample,fastq_1\nA,{self.fq}\n')
        options = copy.deepcopy(self.options)
        options['reports'] = {'skip': True}
        options['pipeline'].update(skip_multiqc=True, skip_snp_db=True)
        prefixes = {name: self.root / ('prefix ' + name) for name in ('bwa', 'samtools', 'profiler')}
        options['environments'] = {name: {'profile': 'conda', 'conda_prefix': str(path)}
                                   for name, path in prefixes.items()}
        argv, env = self.external_tools(options)
        fake = Path(env['FAKE_TOOLS'])
        for name, exe in [('bwa', 'bwa'), ('samtools', 'samtools'), ('profiler', 'tb-profiler')]:
            prefix = prefixes[name]
            (prefix/'conda-meta').mkdir(parents=True)
            (prefix/'bin').mkdir()
            (prefix/'bin'/exe).symlink_to(fake/exe)
            (prefix/'bin/python').symlink_to(sys.executable)
        (prefixes['profiler']/'bin/samtools').symlink_to(fake/'samtools')
        # Capture sort execution even though the fixture prepends a conflicting tool to PATH.
        sorter = prefixes['samtools']/'bin/samtools'
        sorter.unlink()
        observed = self.root/'sort-prefix'
        sorter.write_text('#!/bin/bash\nif [[ "$1" == sort ]]; then echo "$CONDA_PREFIX" > '
                          + shlex.quote(str(observed)) + '; fi\nexec ' + shlex.quote(str(fake/'samtools')) + ' "$@"\n')
        sorter.chmod(0o755)
        out = Path(options['outdir'])
        command = subprocess.run(argv, cwd=ROOT, env=env, text=True, capture_output=True, timeout=120)
        self.assertEqual(command.returncode, 0, command.stderr)
        self.assertEqual(observed.read_text().strip(), str(prefixes['samtools']))
        with closing(sqlite3.connect(out/'.tb-lite/state.sqlite')) as db:
            meta = db.execute("SELECT status, artifacts FROM tasks WHERE key='profiler_bam:A'").fetchone()
            self.assertEqual(meta[0], 'success')
            products = Path(json.loads(meta[1])['data']['path'])
            self.assertEqual({p.name for p in products.iterdir()}, {'A.dedup.chromosome.bam', 'A.dedup.chromosome.bam.bai'})
        self.assertTrue((out/'tb-profiler/drug-resist/A/results/A.results.json').is_file())
        resumed = subprocess.run(argv + ['--resume','--outdir',str(out)], cwd=ROOT, env=env,
                                 text=True, capture_output=True, timeout=120)
        self.assertEqual(resumed.returncode, 0, resumed.stderr)
        run_id = json.loads((out/'.tb-lite/run.json').read_text())['id']
        with closing(sqlite3.connect(out/'.tb-lite/state.sqlite')) as db:
            self.assertEqual(db.execute('SELECT COUNT(*) FROM attempts WHERE run=?', (run_id,)).fetchone()[0], 0)

    def vcf_input(self, cases):
        paths = []
        rows = ['sample,vcf']
        for sid, count, samples in cases:
            path = self.root / (sid + ('.vcf.gz' if sid == 'B' else '.vcf'))
            header = ('##fileformat=VCFv4.2\n##contig=<ID=NC_000962.3,length=10000>\n'
                      '##INFO=<ID=ANN,Number=.,Type=String,Description="Annotation">\n'
                      '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                      '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + '\t'.join(samples) + '\n')
            records = ''.join('NC_000962.3\t%d\t.\tA\tT\t100\tPASS\tANN=T|missense_variant|MODERATE|gene|Rv0001\tGT\t%s\n' %
                              (i + 1, '\t'.join('1' for _ in samples)) for i in range(count))
            if path.name.endswith('.gz'):
                with gzip.open(path, 'wt') as stream: stream.write(header + records)
            else:
                path.write_text(header + records)
            paths.append(path)
            rows.append(f'{sid},{path}')
        self.csv.write_text('\n'.join(rows) + '\n')
        return paths

    def standalone_vcf_command(self, workflow):
        options = dict(self.options, workflow=workflow)
        driver, env = self.external_tools(options)
        sentinel = self.root / 'nextflow-called'
        fake = Path(env['FAKE_TOOLS']) / 'nextflow'
        fake.write_text('#!/bin/sh\ntouch "$NEXTFLOW_SENTINEL"\nexit 97\n')
        fake.chmod(0o755)
        env['NEXTFLOW_SENTINEL'] = str(sentinel)
        # Exercise the actual public Bash entry; these modes need no WGS tool overrides.
        return [str(ROOT / 'tb-lite.sh'), '--config', driver[-1]], env, sentinel

    def test_standalone_annotation_public_entry_renames_samples_and_resumes(self):
        import hashlib
        paths = self.vcf_input([('A', 1, ['original_A']), ('B', 1, ['original_B'])])
        originals = [hashlib.sha256(p.read_bytes()).hexdigest() for p in paths]
        argv, env, sentinel = self.standalone_vcf_command('annotation')
        result = subprocess.run(argv, cwd=ROOT, env=env, capture_output=True, text=True, timeout=60)
        self.assertEqual(result.returncode, 0, result.stderr)
        out = self.root / 'out'
        for sid in ('A', 'B'):
            output = out / f'annotate_vcf/{sid}/{sid}.annotated.ann.vcf'
            header = next(line for line in output.read_text().splitlines() if line.startswith('#CHROM'))
            self.assertEqual(header.split('\t')[9:], [sid])
        self.assertFalse((out / 'fastp').exists())
        self.assertFalse((out / 'Reports/snp_matrix').exists())
        self.assertEqual([hashlib.sha256(p.read_bytes()).hexdigest() for p in paths], originals)
        resumed = subprocess.run(argv + ['--resume', '--outdir', str(out)], cwd=ROOT, env=env, capture_output=True, text=True, timeout=60)
        self.assertEqual(resumed.returncode, 0, resumed.stderr)
        recovery = json.loads((out / '.tb-lite/recovery.json').read_text())
        self.assertEqual(recovery['restored'], recovery['total'])
        self.assertFalse(sentinel.exists())

    def test_standalone_matrix_filters_5000_keeps_4999_and_resumes(self):
        self.vcf_input([('A', 4999, ['old_A']), ('B', 1, ['old_B']), ('C', 5000, ['old_C'])])
        argv, env, sentinel = self.standalone_vcf_command('matrix')
        result = subprocess.run(argv, cwd=ROOT, env=env, capture_output=True, text=True, timeout=60)
        self.assertEqual(result.returncode, 0, result.stderr)
        out = self.root / 'out'
        header = (out / 'Reports/snp_matrix/FINAL_ANNOTATION_TABLE.tsv').read_text().splitlines()[0].split('\t')
        self.assertEqual(header[-2:], ['A', 'B'])
        self.assertNotIn('C', header)
        self.assertFalse((out / 'fastp').exists())
        resumed = subprocess.run(argv + ['--resume', '--outdir', str(out)], cwd=ROOT, env=env, capture_output=True, text=True, timeout=60)
        self.assertEqual(resumed.returncode, 0, resumed.stderr)
        recovery = json.loads((out / '.tb-lite/recovery.json').read_text())
        self.assertEqual(recovery['restored'], recovery['total'])
        self.assertFalse(sentinel.exists())

    def test_standalone_matrix_skips_when_only_one_sample_passes(self):
        import sqlite3
        from contextlib import closing
        self.vcf_input([('A', 1, ['old_A']), ('B', 5000, ['old_B'])])
        argv, env, sentinel = self.standalone_vcf_command('matrix')
        result = subprocess.run(argv, cwd=ROOT, env=env, capture_output=True, text=True, timeout=60)
        self.assertEqual(result.returncode, 0, result.stderr)
        out = self.root / 'out'
        with closing(sqlite3.connect(out / '.tb-lite/state.sqlite')) as db:
            state = db.execute("SELECT status, reason FROM tasks WHERE key='matrix_merge:cohort'").fetchone()
        self.assertEqual(state[0], 'skipped')
        self.assertIn('>=2', state[1])
        self.assertFalse((out / 'Reports/snp_matrix/FINAL_ANNOTATION_TABLE.tsv').exists())
        self.assertFalse(sentinel.exists())

    def test_standalone_vcf_modes_reject_multisample_with_two_attempts(self):
        import sqlite3
        from contextlib import closing
        self.vcf_input([('A', 1, ['first', 'second'])])
        argv, env, sentinel = self.standalone_vcf_command('annotation')
        for workflow in ('annotation', 'matrix'):
            with self.subTest(workflow=workflow):
                out = self.root / workflow
                result = subprocess.run(argv + ['--workflow', workflow, '--outdir', str(out)],
                    cwd=ROOT, env=env, capture_output=True, text=True, timeout=60)
                self.assertEqual(result.returncode, 1, result.stderr)
                with closing(sqlite3.connect(out / '.tb-lite/state.sqlite')) as db:
                    count = db.execute("SELECT COUNT(*) FROM attempts WHERE key='prepare_vcf:A' AND status='failed'").fetchone()[0]
                self.assertEqual(count, 2)
                self.assertFalse((out / 'annotate_vcf').exists())
                self.assertFalse((out / 'Reports/snp_matrix').exists())
        self.assertFalse(sentinel.exists())

    def test_three_batches_failure_resume_integrity_and_final_report(self):
        import test_batch_reports as fixtures
        if not fixtures.HAS_EXCEL:
            self.skipTest('prepared report Python dependencies unavailable')
        import sqlite3
        from contextlib import closing
        self.csv.write_text('sample,fastq_1,fastq_2\n' + ''.join(
            f'{sid},{self.fq},{self.fq if sid == "A" else ""}\n' for sid in 'ABC'))
        options = copy.deepcopy(self.options)
        options['pipeline'].update(batch_size=1, snp_sort_mem='1M', kraken2_db=str(self.assets), kraken2_db_label='first',
                                   snp_matrix=True)
        argv, environment = self.external_tools(options)
        environment['FAKE_EXPECT_PRUNED'] = '1'
        out = Path(options['outdir'])
        first = subprocess.run(argv, cwd=ROOT, env=dict(environment, FAKE_FAIL_SAMPLE='B'), capture_output=True, text=True, timeout=120)
        self.assertEqual(first.returncode, 1, first.stderr)
        self.assertTrue((out / 'vcf/A/A.vcf.gz').is_file())
        self.assertFalse((out / 'fastp/C/C.fastp.json').exists())
        self.assertFalse((out / 'Reports/general/FINAL_TABLE.xlsx').exists())
        with closing(sqlite3.connect(out / '.tb-lite/state.sqlite')) as db:
            first_batch_end = db.execute("SELECT MAX(ended) FROM attempts WHERE key LIKE '%:A' OR key IN ('shards:batch_1','diagnostics:batch_1')").fetchone()[0]
            second_batch_start = db.execute("SELECT MIN(started) FROM attempts WHERE key LIKE '%:B'").fetchone()[0]
            receipt = json.loads(db.execute('SELECT payload FROM batch_checkpoints WHERE number=1').fetchone()[0])
        for entry in receipt['cleanup']:
            self.assertFalse(Path(entry['path']).exists(), entry['path'])
        self.assertGreaterEqual(second_batch_start, first_batch_end)
        resumed = subprocess.run(argv + ['--resume', '--outdir', str(out), '--resume-from', '2'],
                                 cwd=ROOT, env=environment, capture_output=True, text=True, timeout=120)
        self.assertEqual(resumed.returncode, 0, resumed.stderr)
        checks = [line.split('fastq_checksums verified ')[1] for line in (out / 'logs/pipeline.log').read_text().splitlines()
                  if 'fastq_checksums verified ' in line]
        # The interrupted run need not finish its end-of-run summary.
        self.assertEqual(checks[-1], 'FASTQ: по атрибутам 1, из кэша 0, прочитано для SHA-256 0')
        manifest = json.loads((out / '.tb-lite/publications.json').read_text())['files']
        for sample in 'ABC':
            self.assertIn(f'vcf/{sample}/{sample}.vcf.gz', manifest)
        for batch in range(1, 4):
            self.assertIn(f'snp_db/shards/samples.batch_{batch}.txt', manifest)
            self.assertIn(f'batch_reports/filter/bad_reads_low_coverage.batch_{batch}.txt', manifest)
        self.assertEqual(set((out / 'Reports/tb-platform/snp/samples.txt').read_text().splitlines()), set('ABC'))
        combined = (out / 'kraken2/combined/first.all_samples.txt').read_text()
        self.assertTrue(all(f'{sample}.bracken.add_Unclassified.tsv_frac' in combined for sample in 'ABC'))
        self.assertTrue((out / 'multiqc').exists())
        self.assertTrue((out / 'Reports/snp_matrix/FINAL_ANNOTATION_TABLE.tsv').is_file())
        self.assertFalse(any(path.endswith(('.bam', '.bai', '.sra')) for path in manifest))
        self.assertTrue((out / 'is6110/A/A__REF_table.txt').is_file())
        self.assertFalse((out / 'is6110/paired').exists())
        self.assertFalse(list((out / 'rd').rglob('*.sqlite')))
        self.assertTrue(all(len(line.split('\t')) == 2 for line in (out / 'versions.txt').read_text().splitlines()))
        run = json.loads((out / '.tb-lite/run.json').read_text())['id']
        with closing(sqlite3.connect(out / '.tb-lite/state.sqlite')) as db:
            scientific_end = db.execute("SELECT MAX(ended) FROM attempts WHERE run=? AND key NOT LIKE 'report_%' AND key NOT LIKE 'multiqc:%'", (run,)).fetchone()[0]
            report_start = db.execute("SELECT MIN(started) FROM attempts WHERE run=? AND (key LIKE 'report_%' OR key LIKE 'multiqc:%')", (run,)).fetchone()[0]
        self.assertGreaterEqual(report_start, scientific_end)
        status = json.loads((out / '.tb-lite/status.json').read_text())
        self.assertEqual(status['batches'], dict(total=3, done=3, active=None))
        # A final-report failure must not invalidate completed scientific batches.
        (out / 'Reports/general/FINAL_TABLE.xlsx').write_bytes(b'damaged')
        failed_report = subprocess.run(argv + ['--resume', '--outdir', str(out), '--resume-from', '3'],
            cwd=ROOT, env=dict(environment, FAKE_FAIL_REPORT='1'), capture_output=True, text=True, timeout=120)
        self.assertEqual(failed_report.returncode, 1, failed_report.stderr)
        recovered = subprocess.run(argv + ['--resume', '--outdir', str(out), '--resume-from', '3'],
            cwd=ROOT, env=environment, capture_output=True, text=True, timeout=120)
        self.assertEqual(recovered.returncode, 0, recovered.stderr)
        run = json.loads((out / '.tb-lite/run.json').read_text())['id']
        with closing(sqlite3.connect(out / '.tb-lite/state.sqlite')) as db:
            self.assertEqual(db.execute('SELECT key FROM attempts WHERE run=?', (run,)).fetchall(), [('report_final:cohort',)])
        (out / 'vcf/A/A.vcf.gz').write_bytes(b'damaged')
        rejected = subprocess.run(argv + ['--resume', '--outdir', str(out), '--resume-from', '2'],
            cwd=ROOT, env=environment, capture_output=True, text=True, timeout=120)
        self.assertEqual(rejected.returncode, 2, rejected.stderr)
        self.assertIn('Батч 1 не подтверждён', rejected.stderr)
        changed = subprocess.run(argv + ['--resume', '--outdir', str(out), '--batch-size', '2'],
            cwd=ROOT, env=environment, capture_output=True, text=True, timeout=120)
        self.assertEqual(changed.returncode, 2, changed.stderr)
        self.assertIn('batch-size изменён', changed.stderr)
        disabled = subprocess.run(argv + ['--resume', '--outdir', str(out), '--batch-size', '0'],
            cwd=ROOT, env=environment, capture_output=True, text=True, timeout=120)
        self.assertEqual(disabled.returncode, 2, disabled.stderr)
        self.assertIn('batch-size изменён', disabled.stderr)
        self.assertEqual(yaml.safe_load((out / '.tb-lite/config.yaml').read_text())['pipeline']['batch_size'], 1)

    def test_full_wgs_commands_publications_filtering_and_resume(self):
        import test_batch_reports as fixtures
        if not fixtures.HAS_EXCEL:
            self.skipTest('prepared report Python dependencies unavailable')
        bad = self.root / 'bad.fastq.gz'
        bad.write_bytes(b'bad gzip')
        self.csv.write_text('sample,fastq_1,fastq_2\n' + ''.join(
            f'{sid},{bad if sid == "E" else self.fq},{self.fq if sid == "A" else ""}\n' for sid in 'ABCDE'))
        options = copy.deepcopy(self.options)
        options['pipeline'].update(kraken2_db=str(self.assets), kraken2_db_label='first',
                                   kraken2_db_2=str(self.assets), kraken2_db_label_2='second', snp_sort_mem='1M',
                                   snp_matrix=True, publish_intermediates=['bam'])
        configuration = self.root / 'scientific.yaml'
        configuration.write_text(yaml.safe_dump(options))
        argv, environment = self.external_tools(options)
        result = subprocess.run(argv, cwd=ROOT, env=environment, capture_output=True, text=True, timeout=120)
        out = Path(options['outdir'])
        errors = (out / 'logs/error.log').read_text() if (out / 'logs/error.log').exists() else ''
        self.assertEqual(result.returncode, 0, result.stderr + errors)
        status = json.loads((out / '.tb-lite/status.json').read_text())
        self.assertEqual(status['records']['success'], 3)
        self.assertEqual(status['records']['skipped'], 2)
        version_lines = (out / 'versions.txt').read_text().splitlines()
        self.assertEqual([line for line in version_lines if line.startswith('snpeff\t')], ['snpeff\t0.test'])
        self.assertTrue(any(line.startswith('environment:snpeff\t') for line in version_lines))
        manifest = json.loads((out / '.tb-lite/publications.json').read_text())['files']
        # Non-report outputs are mandatory; these checks catch a report-subset migration.
        required = ('is6110/A/retained.bam', 'is6110/A/retained.log', 'bam/A/A.dedup.bam',
                    'spotyping/A/A', 'spotyping/A/A.extra.txt', 'annotate_vcf/A/snpEff_summary.html',
                    'tb-profiler/drug-resist/A/vcf/A.targets.vcf.gz',
                    'stats/mosdepth/A/A.per-base.bed.gz.csi', 'multiqc/multiqc_data/nested/summary.txt',
                    'stats/mosdepth/A/A.mosdepth.global.dist.txt', 'stats/mosdepth/A/A.mosdepth.summary.txt',
                    'Reports/snp_matrix/ANNOTATION_TABLE.tsv', 'Reports/snp_matrix/FINAL_ANNOTATION_TABLE.tsv',
                    'kraken2/combined/second.all_samples.txt', 'Reports/general/FINAL_TABLE.xlsx')
        for path in required:
            self.assertIn(path, manifest)
            self.assertTrue((out / path).is_file(), path)
        self.assertTrue((out / 'fastp/D/D.fastp.json').is_file())
        self.assertTrue((out / 'fastqc/D/D_fastqc.zip').is_file())
        self.assertTrue((out / 'tb-mix/D.mix.tsv').is_file())
        self.assertFalse((out / 'vcf/D').exists())
        self.assertFalse((out / 'fastp/E').exists())
        self.assertFalse((out / 'is6110/B').exists())
        self.assertIn('C\t90.0', (out / 'Reports/general/bad_reads_low_coverage.txt').read_text())
        self.assertIn('E\traw_invalid_fastq', (out / 'Reports/general/bad_reads_invalid_fastq.txt').read_text())
        import openpyxl
        book = openpyxl.load_workbook(out / 'Reports/general/FINAL_TABLE.xlsx')
        self.assertEqual({row[0] for row in list(book.active.values)[2:]}, {'A', 'B', 'C', 'D'})
        book.close()
        with (out / 'Reports/tb-platform/general.tsv').open() as stream:
            import csv
            self.assertEqual({r['ID'] for r in csv.DictReader(stream, delimiter='\t')}, {'A', 'B', 'C'})
        resumed = subprocess.run(argv + ['--resume', '--outdir', str(out)], cwd=ROOT, env=environment, capture_output=True, text=True, timeout=120)
        self.assertEqual(resumed.returncode, 0, resumed.stderr)
        recovery = json.loads((out / '.tb-lite/recovery.json').read_text())
        self.assertGreater(recovery['restored'], 100)
        self.assertEqual(recovery['invalid'], 0)
        # A failed switch from an ordinary run to batches must preserve its config.
        changed = subprocess.run(argv + ['--resume', '--outdir', str(out), '--batch-size', '1'],
            cwd=ROOT, env=environment, capture_output=True, text=True, timeout=120)
        self.assertEqual(changed.returncode, 2, changed.stderr)
        self.assertIn('Отсутствует сохранённый batch plan', changed.stderr)
        self.assertEqual(yaml.safe_load((out / '.tb-lite/config.yaml').read_text())['pipeline']['batch_size'], 0)
        # A new generation with only rejected samples must not expose old passed
        # samples or an obsolete final table to the standalone report reader.
        self.csv.write_text(f'sample,fastq_1\nD,{self.fq}\nE,{bad}\n')
        retired = subprocess.run(argv + ['--resume', '--outdir', str(out)], cwd=ROOT, env=environment,
                                 capture_output=True, text=True, timeout=120)
        self.assertEqual(retired.returncode, 0, retired.stderr)
        self.assertFalse((out / 'Reports/general/FINAL_TABLE.xlsx').exists())
        self.assertFalse((out / 'vcf/A/A.vcf.gz').exists())
        self.assertTrue(list((out / '.tb-lite/history').glob('*/retired/Reports/general/FINAL_TABLE.xlsx')))
        from engine.scientific.sources import inventory
        self.assertEqual(inventory(out)['samples'], [])
        manifest = json.loads((out / '.tb-lite/publications.json').read_text())['files']
        self.assertFalse(any(path.startswith('vcf/') for path in manifest))
        self.assertTrue((out / 'fastp/D/D.fastp.json').is_file())
        # This is an external-tool contract test; it is not biological parity evidence.


    def test_sra_and_bam_publications_survive_completed_batch_cleanup(self):
        import sqlite3
        from contextlib import closing
        accessions = self.root / 'sra.txt'
        accessions.write_text('SRR1\nSRR2\n')
        options = copy.deepcopy(self.options)
        options['input'] = str(accessions)
        options['pipeline'].update(input_mode='sra', batch_size=1, snp_sort_mem='1M',
                                   publish_intermediates=['sra', 'bam'], skip_multiqc=True)
        argv, environment = self.external_tools(options)
        out = Path(options['outdir'])
        result = subprocess.run(argv, cwd=ROOT, env=environment, capture_output=True, text=True, timeout=120)
        self.assertEqual(result.returncode, 0, result.stderr)
        for sample in ['SRR1', 'SRR2']:
            self.assertTrue((out / f'sra/{sample}/{sample}.sra').is_file())
            self.assertTrue((out / f'bam/{sample}/{sample}.dedup.bam').is_file())
            self.assertTrue(list((out / f'bam/{sample}').glob('*.bai')))
        self.assertTrue((out / 'is6110/SRR2/retained.bam').is_file())
        self.assertTrue((out / 'Reports/tb-platform/snp/import_snp.sql').is_file())
        self.assertFalse((out / 'Reports/snp_matrix').exists())
        with closing(sqlite3.connect(out / '.tb-lite/state.sqlite')) as db:
            receipts = db.execute('SELECT payload FROM batch_checkpoints').fetchall()
        self.assertEqual(len(receipts), 2)
        for row in receipts:
            for entry in json.loads(row[0])['cleanup']:
                self.assertFalse(Path(entry['path']).exists())
        resumed = subprocess.run(argv + ['--resume', '--outdir', str(out)], cwd=ROOT, env=environment,
                                 capture_output=True, text=True, timeout=120)
        self.assertEqual(resumed.returncode, 0, resumed.stderr)
        recovery = json.loads((out / '.tb-lite/recovery.json').read_text())
        self.assertGreater(recovery['result_files_reused'], 0)
        self.assertEqual(recovery['result_files_read'], 0)
        run = json.loads((out / '.tb-lite/run.json').read_text())['id']
        with closing(sqlite3.connect(out / '.tb-lite/state.sqlite')) as db:
            self.assertEqual(db.execute('SELECT count(*) FROM attempts WHERE run=?', (run,)).fetchone()[0], 0)

    def test_fully_filtered_batches_checkpoint_and_keep_diagnostics(self):
        bad = self.root / 'bad.fastq.gz'
        bad.write_bytes(b'bad gzip')
        self.csv.write_text(f'sample,fastq_1\nD,{self.fq}\nE,{bad}\n')
        options = copy.deepcopy(self.options)
        options['pipeline'].update(batch_size=1, snp_sort_mem='1M', skip_multiqc=True)
        argv, environment = self.external_tools(options)
        out = Path(options['outdir'])
        first = subprocess.run(argv, cwd=ROOT, env=environment, capture_output=True, text=True, timeout=120)
        self.assertEqual(first.returncode, 0, first.stderr)
        self.assertIn('D\t', (out / 'Reports/general/bad_reads_low_coverage.txt').read_text())
        self.assertIn('E\t', (out / 'Reports/general/bad_reads_invalid_fastq.txt').read_text())
        self.assertFalse((out / 'Reports/general/FINAL_TABLE.xlsx').exists())
        resumed = subprocess.run(argv + ['--resume', '--outdir', str(out)], cwd=ROOT, env=environment,
                                 capture_output=True, text=True, timeout=120)
        self.assertEqual(resumed.returncode, 0, resumed.stderr)


class ScientificSRA(ScientificFixture):
    def test_prefetch_calls_twice_at_most_with_no_nested_retries(self):
        from engine.environments import inspect
        from engine.scheduler import run
        fakebin = self.root / 'sra-fakes'
        fakebin.mkdir()
        script = fakebin / 'fake.py'
        shutil.copyfile(ROOT / 'tests/scientific_fake_tools.py', script)
        script.chmod(0o755)
        for name in ('prefetch', 'fasterq-dump', 'vdb-config', 'vdb-validate'):
            (fakebin / name).symlink_to(script)
        accessions = self.root / 'accessions.txt'
        accessions.write_text('SRR7\n')
        for recover in (False, True):
            with self.subTest(recover=recover):
                calls = self.root / f'prefetch-{recover}.txt'
                c = self.config(input=str(accessions), outdir=str(self.root / f'retry-{recover}'),
                                pipeline=dict(self.options['pipeline'], input_mode='sra', publish_intermediates=['sra'] if recover else []))
                tasks = {key: task for key, task in plan(c).items()
                         if task.module['adapter'] in ('sra_settings', 'sra_prefetch')}
                environment = dict(PATH=str(fakebin) + ':' + str(Path(sys.executable).parent) + ':' + os.environ['PATH'],
                                   FAKE_PREFETCH_LOG=str(calls), FAKE_PREFETCH_FAIL_FIRST='1' if recover else '0')
                with patch.dict(os.environ, environment):
                    self.assertEqual(run(c, tasks, inspect(c, [t.module for t in tasks.values()])), 0 if recover else 1)
                self.assertEqual(calls.read_text().splitlines(), ['SRR7', 'SRR7'])
                self.assertEqual(tasks['sra_prefetch:SRR7'].attempt, 2)
                self.assertEqual(tasks['sra_prefetch:SRR7'].state, 'success' if recover else 'failed')
                if recover:
                    self.assertTrue((Path(c['outdir']) / 'sra/SRR7/SRR7.sra').is_file())

    def test_custom_batch_policy_preserves_retry_ignore_and_verified_resume_from(self):
        from engine.environments import inspect
        from engine.scheduler import run
        fakebin = self.root / 'sra-fakes'
        fakebin.mkdir()
        script = fakebin / 'fake.py'
        shutil.copyfile(ROOT / 'tests/scientific_fake_tools.py', script)
        script.chmod(0o755)
        for name in ('prefetch', 'fasterq-dump', 'vdb-config', 'vdb-validate', 'pigz', 'sleep'):
            (fakebin / name).symlink_to(script)
        accessions = self.root / 'accessions.txt'
        accessions.write_text('SRR7\nSRR1\n')
        c = self.config(input=str(accessions), pipeline=dict(self.options['pipeline'], input_mode='sra', batch_size=1))
        def input_tasks():
            tasks = {key: task for key, task in plan(c).items()
                     if task.module['adapter'].startswith('sra_') or task.module['adapter'] in ('validate_raw', 'diagnostics')}
            for task in tasks.values():
                # Test the generic scheduler's custom ignore-policy contract;
                # the production scientific graph now always stops on failure.
                if task.module['adapter'] == 'sra_prefetch':
                    task.module['error_strategy'] = 'retry_ignore'
                if task.module['adapter'] == 'diagnostics':
                    task.needs = tuple(key for key in task.needs if key in tasks)
            return tasks
        environment = dict(PATH=str(fakebin) + ':' + str(Path(sys.executable).parent) + ':' + os.environ['PATH'])
        with patch.dict(os.environ, environment):
            tasks = input_tasks()
            environments = inspect(c, [t.module for t in tasks.values()])
            self.assertEqual(run(c, tasks, environments), 1)
            self.assertEqual(tasks['validate_raw:SRR1'].state, 'success')
            self.assertEqual(tasks['sra_prefetch:SRR7'].attempt, 2)
            c['pipeline']['resume_from'] = 2
            restored = input_tasks()
            self.assertEqual(run(c, restored, environments, resume=True), 1)
        self.assertEqual(restored['sra_prefetch:SRR7'].state, 'failed')
        self.assertEqual(restored['sra_prefetch:SRR7'].attempt, 0)
        self.assertEqual(restored['validate_raw:SRR1'].state, 'restored')
        self.assertEqual(restored['validate_raw:SRR7'].state, 'blocked')

    def test_sra_layouts_expected_skips_technical_failure_and_retry_exhaustion(self):
        from engine.environments import inspect
        from engine.scheduler import run
        fakebin = self.root / 'sra-fakes'
        fakebin.mkdir()
        script = fakebin / 'fake.py'
        shutil.copyfile(ROOT / 'tests/scientific_fake_tools.py', script)
        script.chmod(0o755)
        for name in ('prefetch', 'fasterq-dump', 'vdb-config', 'vdb-validate', 'pigz', 'sleep'):
            (fakebin / name).symlink_to(script)
        accessions = self.root / 'accessions.txt'
        accessions.write_text(''.join(f'SRR{i}\n' for i in range(1, 9)))
        c = self.config(input=str(accessions), pipeline=dict(self.options['pipeline'], input_mode='sra'),
                        errors={'strategy': 'ignore'})
        tasks = {key: task for key, task in plan(c).items()
                 if task.module['adapter'].startswith('sra_') or task.module['adapter'] in ('validate_raw', 'diagnostics')}
        # Keep independent layout cases observable in this artificial cohort.
        # Production's two-attempt terminate policy is tested separately above.
        for task in tasks.values():
            task.module['error_strategy'] = 'retry_ignore'
        # Diagnostics normally also consume later QC decisions; limit this test
        # graph to the original input subworkflow without mocking its adapters.
        tasks['diagnostics:cohort'].needs = tuple(key for key in tasks['diagnostics:cohort'].needs if key in tasks)
        environment = dict(PATH=str(fakebin) + ':' + str(Path(sys.executable).parent) + ':' + os.environ['PATH'])
        with patch.dict(os.environ, environment):
            self.assertEqual(run(c, tasks, inspect(c, [t.module for t in tasks.values()])), 1)
        for sid in ('SRR1', 'SRR2'):
            self.assertEqual(tasks[f'validate_raw:{sid}'].state, 'success')
        for sid, reason in (('SRR3', 'read_quality_length_mismatch'), ('SRR4', 'unsupported_layout'),
                            ('SRR5', 'unsupported_layout'), ('SRR8', 'sra_file_not_found')):
            self.assertEqual(tasks[f'sra_dump:{sid}'].state, 'skipped')
            path = Path(tasks[f'sra_layout:{sid}'].artifacts['data']['path']) / 'decision.json'
            self.assertEqual(json.loads(path.read_text())['diagnostic'][1], reason)
        self.assertEqual(tasks['sra_layout:SRR6'].state, 'failed')
        self.assertEqual(tasks['sra_prefetch:SRR7'].attempt, 2)
        self.assertEqual(tasks['sra_prefetch:SRR7'].state, 'failed')
        diagnostic = Path(c['outdir']) / 'Reports/general/unsupported_sra_layout.txt'
        self.assertIn('SRR5\tunsupported_layout\t0', diagnostic.read_text())
