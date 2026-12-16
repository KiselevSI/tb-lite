"""Synthetic batch receipts, cleanup interruption and durable publication paths."""
import copy
import json
import shutil
from pathlib import Path
from unittest.mock import patch

from test_scientific import ScientificFixture
from engine.cli import configuration, parser
from engine.model import plan
from engine.resume import fingerprint, restore
from engine.scientific.batch_cache import BatchCache
from engine.scientific.collect_files import collect
from engine.scientific.sources import from_tasks
from engine.state import State
from engine.storage import publish, digest, valid_artifacts
from engine.executor import task_slug


class CompletedBatch(ScientificFixture):
    def setUp(self):
        super().setUp()
        self.c = self.config(pipeline=dict(self.options['pipeline'], batch_size=1))
        self.task = plan(self.c)['fastp:A']
        self.task.needs = ()
        self.task.module['condition'] = None
        self.tasks = {self.task.key: self.task}
        self.out = Path(self.c['outdir'])
        self.out.mkdir()
        self.state = State(self.out / 'state.sqlite')
        self.addCleanup(self.state.close)
        self.state.start_run('synthetic', self.c)
        self.env = {'fastp': {'profile': 'local', 'version': 'synthetic'}}
        self.code = {'synthetic': 'code'}
        self.inputs = {str(self.fq): digest(self.fq)}
        run = self.out / '.tb-lite-work/synthetic'
        run.mkdir(parents=True)
        (run / '.owned').touch()
        self.task.work = run / task_slug(self.task.key) / '1'
        for directory in ['products', 'public/fastp/A', 'metadata']:
            (self.task.work / directory).mkdir(parents=True)
        (self.task.work / 'products/private.bam').write_bytes(b'synthetic alignment')
        (self.task.work / 'products/second.txt').write_text('synthetic intermediate')
        (self.task.work / 'public/fastp/A/A.fastp.json').write_text('{}')
        (self.task.work / 'metadata/versions.tsv').write_text('fastp\tsynthetic\n')
        self.task.fingerprint = fingerprint(self.task, self.c, self.tasks, self.env['fastp'], self.code, self.inputs)
        self.task.attempt, self.task.started, self.task.queued = 1, 1, 0
        self.task.state = 'running'
        self.state.attempt_start('synthetic', self.task)
        self.task.artifacts = publish(self.task, self.out, 'synthetic', self.state)
        self.task.state = 'success'
        self.state.attempt_end('synthetic', self.task)
        self.state.save(self.task)
        self.cache = self.manager()

    def manager(self, tasks=None, **changes):
        tasks = tasks or self.tasks
        options = dict(config=self.c, tasks=tasks, groups={1: list(tasks.values())}, state=self.state,
                       out=self.out, environments=self.env, code=self.code, input_hash=self.inputs)
        return BatchCache(**dict(options, **changes))

    def fresh(self):
        task = copy.copy(self.task)
        task.state, task.fingerprint, task.artifacts = 'pending', '', {}
        return {task.key: task}

    def test_completed_batch_prunes_and_restores_without_private_files(self):
        before = self.task.fingerprint
        self.assertEqual(self.cache.complete(), [1])
        self.assertFalse(Path(self.task.artifacts['data']['path']).exists())
        self.assertFalse(self.task.work.parent.exists())
        self.assertTrue((self.out / 'fastp/A/A.fastp.json').is_file())
        self.assertEqual(self.task.artifacts['public']['kind'], 'publications')
        self.assertTrue(self.cache.valid(self.task))
        self.assertFalse(valid_artifacts(self.task.artifacts))
        fresh = self.fresh()
        self.assertFalse(restore(fresh[self.task.key], self.state.previous(self.task.key)))
        manager = self.manager(fresh)
        manager.restore(1)
        self.assertEqual(fresh[self.task.key].state, 'restored')
        self.assertEqual(fresh[self.task.key].fingerprint, before)
        self.assertTrue(manager.valid(fresh[self.task.key]))
        self.assertEqual(manager.complete(), [])

    def test_resume_finishes_interrupted_directory_deletion(self):
        original = shutil.rmtree
        def interrupted(path, *args, **kwargs):
            if Path(path).name == 'data.deleting':
                (Path(path) / 'private.bam').unlink()
                raise OSError('synthetic interruption during rmtree')
            return original(path, *args, **kwargs)
        with patch('engine.scientific.batch_cache.shutil.rmtree', side_effect=interrupted):
            with self.assertRaisesRegex(OSError, 'synthetic interruption'):
                self.cache.complete()
        self.assertIsNotNone(self.state.batch_checkpoint(1))
        fresh = self.fresh()
        manager = self.manager(fresh)
        manager.restore(1)
        self.assertEqual(fresh[self.task.key].state, 'restored')
        self.assertFalse(list((self.out / '.tb-lite/cache').rglob('data.deleting')))
        self.assertFalse(self.task.work.parent.exists())

    def test_missing_publication_invalidates_entire_receipt(self):
        self.cache.complete()
        (self.out / 'fastp/A/A.fastp.json').unlink()
        fresh = self.fresh()
        manager = self.manager(fresh)
        manager.restore(1)
        self.assertEqual(manager.invalid, {self.task.key})
        self.assertEqual(self.state.previous(self.task.key)['status'], 'pending')
        self.assertEqual(self.state.previous(self.task.key)['artifacts'], {})
        self.assertIsNone(self.state.batch_checkpoint(1))

    def test_input_environment_code_and_publication_choices_invalidate_receipt(self):
        self.cache.complete()
        receipt = self.state.batch_checkpoint(1)
        changed = copy.deepcopy(self.c)
        changed['pipeline']['publish_intermediates'] = ['bam']
        for override in [dict(input_hash={str(self.fq): 'changed'}), dict(code={'synthetic': 'changed'}),
                         dict(environments={'fastp': {'version': 'changed'}}), dict(config=changed)]:
            with self.subTest(override=override):
                self.state.save_batch_checkpoint(1, receipt)
                manager = self.manager(self.fresh(), **override)
                manager.restore(1)
                self.assertEqual(manager.invalid, {self.task.key})

    def test_keep_temp_and_unowned_cleanup_paths(self):
        self.c['storage']['keep_temp'] = True
        self.assertEqual(self.cache.complete(), [])
        self.assertTrue(Path(self.task.artifacts['data']['path']).exists())
        self.c['storage']['keep_temp'] = False
        self.cache.complete()
        receipt = self.state.batch_checkpoint(1)
        path = self.out / 'fastp/A/A.fastp.json'
        bad = copy.deepcopy(receipt)
        bad['cleanup'][0]['path'] = str(path)
        with self.assertRaisesRegex(RuntimeError, 'чужого кэша'):
            self.cache.clean(bad)
        self.assertEqual(path.read_text(), '{}')
        data = Path(receipt['cleanup'][0]['path'])
        data.symlink_to(self.assets, target_is_directory=True)
        with self.assertRaisesRegex(ValueError, 'Ссылки'):
            self.cache.clean(receipt)
        self.assertTrue(self.assets.is_dir())

    def test_report_sources_use_manifest_without_scanning(self):
        consumer = copy.copy(self.task)
        consumer.needs = (self.task.key,)
        with patch.object(Path, 'glob', side_effect=AssertionError('unexpected glob')), \
             patch.object(Path, 'rglob', side_effect=AssertionError('unexpected rglob')):
            sources = from_tasks(consumer, self.tasks)
        self.assertEqual(sources['fastp'], [str(self.out / 'fastp/A/A.fastp.json')])
        self.assertNotIn('.tb-lite/cache', sources['fastp'][0])


class PublicationOptions(ScientificFixture):
    def test_cli_and_wgs_defaults(self):
        c = self.config(pipeline=dict(self.options['pipeline'], batch_size=None))
        self.assertEqual(c['pipeline']['batch_size'], 100)
        self.assertEqual(c['pipeline']['publish_intermediates'], [])
        self.assertNotIn('matrix_merge:cohort', plan(c))
        args = parser().parse_args(['--workflow', 'wgs', '--input', str(self.csv), '--batch-size', '1',
                                    '--snp-matrix', '--publish-intermediates', 'SRA', 'BAM'])
        config = configuration(args)
        self.assertEqual(config['pipeline']['publish_intermediates'], ['bam', 'sra'])
        self.assertTrue(config['pipeline']['snp_matrix'])
        for values in (['sra'], ['bam'], ['sra', 'bam']):
            self.assertEqual(set(configuration(parser().parse_args(['--publish-intermediates', *values,
                              '--workflow', 'wgs']))['pipeline']['publish_intermediates']), set(values))

    def test_flatten_ismapper_and_gate_bam_without_losing_other_files(self):
        root = self.root / 'tool/SAMPLE/IS6110'
        root.mkdir(parents=True)
        for name in ['calls_table.txt', 'reads.fastq', 'alignment.bam', 'alignment.bam.bai']:
            (root / name).write_text('synthetic')
        dest = self.root / 'public/is6110/SAMPLE'
        collect(root.parents[1], dest, exclude_bam=True)
        self.assertEqual({p.name for p in dest.iterdir()}, {'calls_table.txt', 'reads.fastq'})
        collect(root.parents[1], self.root / 'with-bam')
        self.assertEqual({p.name for p in (self.root / 'with-bam').iterdir()}, {'alignment.bam', 'alignment.bam.bai'})
        for parent in ['first', 'second']:
            (self.root / 'duplicate' / parent).mkdir(parents=True)
            (self.root / 'duplicate' / parent / 'same.txt').write_text(parent)
        with self.assertRaisesRegex(ValueError, 'Conflicting'):
            collect(self.root / 'duplicate', self.root / 'collision')
        self.assertFalse((self.root / 'collision').exists())
