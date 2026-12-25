"""Synthetic batch receipts, cleanup interruption and durable publication paths."""
import copy
import json
import os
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
        self.cache = self.manager()
        self.task.artifacts = publish(self.task, self.out, 'synthetic', self.state, checks=self.cache.checks(1))
        self.task.state = 'success'
        self.state.attempt_end('synthetic', self.task)
        self.state.save(self.task)

    def manager(self, tasks=None, **changes):
        tasks = tasks or self.tasks
        options = dict(config=self.c, tasks=tasks, groups={1: list(tasks.values())}, state=self.state,
                       out=self.out, environments=self.env, code=self.code, input_hash=self.inputs)
        return BatchCache(**dict(options, **changes))

    def fresh(self):
        task = copy.copy(self.task)
        task.state, task.fingerprint, task.artifacts = 'pending', '', {}
        return {task.key: task}

    def test_unchanged_files_are_not_read_again_and_report_all_phases(self):
        phases = []
        self.cache.progress.notify = lambda activity, changed: phases.append(activity.copy())
        with patch('engine.storage.digest', side_effect=AssertionError('unexpected payload read')):
            self.assertEqual(self.cache.complete(), [1])
        self.assertEqual(list(dict.fromkeys(op['phase'] for op in phases)),
                         ['verify', 'signature', 'checkpoint', 'check_cleanup', 'clean'])
        self.assertTrue(all(op['number'] == 1 and op['bytes_read'] == 0 for op in phases))
        self.assertFalse(self.cache.observed)

    def test_metadata_change_only_rehashes_changed_member_once(self):
        private = Path(self.task.artifacts['data']['path']) / 'private.bam'
        info = private.stat()
        os.utime(private, ns=(info.st_atime_ns, info.st_mtime_ns - 1_000_000_000))
        with patch('engine.storage.digest', wraps=digest) as reads:
            self.assertEqual(self.cache.complete(), [1])
        self.assertEqual([call.args[0] for call in reads.call_args_list], [private])

    def test_same_size_publication_change_preserves_batch(self):
        public = self.out / 'fastp/A/A.fastp.json'
        info = public.stat()
        public.write_bytes(b'[]')
        os.utime(public, ns=(info.st_atime_ns, info.st_mtime_ns))
        with self.assertRaisesRegex(RuntimeError, 'кэш сохранён'):
            self.cache.complete()
        self.assertIsNone(self.state.batch_checkpoint(1))
        self.assertTrue(Path(self.task.artifacts['data']['path']).is_dir())

    def test_strict_checkpoint_reads_each_member_once(self):
        self.c['storage']['batch_verify'] = 'full'
        with patch('engine.storage.digest', wraps=digest) as reads:
            self.assertEqual(self.cache.complete(), [1])
        paths = [call.args[0].name for call in reads.call_args_list]
        self.assertCountEqual(paths, ['private.bam', 'second.txt', 'versions.tsv', 'A.fastp.json'])

    def test_new_private_file_after_checkpoint_prevents_cleanup(self):
        private = Path(self.task.artifacts['data']['path'])
        save = self.state.save_batch_checkpoint
        def add_file(number, receipt):
            save(number, receipt)
            (private / 'unexpected').write_text('preserve')
        with patch.object(self.state, 'save_batch_checkpoint', side_effect=add_file):
            with self.assertRaisesRegex(RuntimeError, 'Кэш изменён'):
                self.cache.complete()
        self.assertEqual((private / 'unexpected').read_text(), 'preserve')
        self.assertTrue(self.task.work.parent.exists())

    def _restored_members(self, *, strict=False):
        from engine.result_cache import ResultCache
        from engine.storage import FileChecks
        # Open the same on-disk database as a fresh process, with empty memory caches.
        from contextlib import closing
        with closing(State(self.out / 'state.sqlite')) as reopened:
            cache = ResultCache(reopened, self.out, rehash=strict)
            previous = reopened.previous(self.task.key)
            valid = restore(copy.copy(self.task), previous, checks=FileChecks(), result_cache=cache)
            return valid, cache.reused, cache.reads

    def test_resume_learns_legacy_files_then_reads_only_changed_members(self):
        self.assertEqual(self._restored_members(), (True, 0, 4))
        with patch('engine.storage.digest', side_effect=AssertionError('unexpected byte read')):
            self.assertEqual(self._restored_members(), (True, 4, 0))
        private = Path(self.task.artifacts['data']['path']) / 'private.bam'
        info = private.stat()
        os.utime(private, ns=(info.st_atime_ns, info.st_mtime_ns - 1_000_000_000))
        self.assertEqual(self._restored_members(), (True, 3, 1))
        self.assertEqual(self._restored_members(strict=True), (True, 0, 4))
        info = private.stat()
        private.write_bytes(b'X' * info.st_size)
        os.utime(private, ns=(info.st_atime_ns, info.st_mtime_ns))
        self.assertFalse(self._restored_members()[0])

    def test_saved_stamps_do_not_hide_missing_extra_or_symlinked_outputs(self):
        self.assertTrue(self._restored_members()[0])
        public = self.out / 'fastp/A/A.fastp.json'
        public.rename(public.with_suffix('.orig'))
        self.assertFalse(self._restored_members()[0])
        public.symlink_to(public.with_suffix('.orig'))
        self.assertFalse(self._restored_members()[0])
        public.unlink()
        public.with_suffix('.orig').rename(public)
        (Path(self.task.artifacts['data']['path']) / 'extra').touch()
        self.assertFalse(self._restored_members()[0])

    def test_publication_stamps_survive_checkpoint_and_drop_pruned_data(self):
        self.cache.results.remember(self.task.key, self.task.artifacts, self.cache.checks(1))
        self.state.save(self.task)
        self.assertEqual(self._restored_members(), (True, 4, 0))
        self.cache.complete()
        self.assertNotIn('data', self.state.result_stamps(self.task.key))
        warm = self.manager(self.fresh())
        with patch('engine.storage.digest', side_effect=AssertionError('unexpected byte read')):
            warm.restore(1)
        self.assertEqual(warm.confirmed, {1})
        self.assertEqual((warm.results.reused, warm.results.reads), (2, 0))
        full = self.manager(self.fresh(), rehash_results=True)
        full.restore(1)
        self.assertEqual((full.results.reused, full.results.reads), (0, 2))

    def test_bad_stamp_records_cannot_override_content_manifest(self):
        self.assertTrue(self._restored_members()[0])
        self.state.db.execute("UPDATE result_stamps SET files='broken' WHERE alias='public'")
        private = self.state.result_stamps(self.task.key)['data']
        next(iter(private.values()))[-1] = 'f' * 64
        self.state.note_result_stamps(self.task.key, 'data', private)
        self.state.save(self.task)
        self.assertEqual(self._restored_members(), (True, 2, 2))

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

    def test_legacy_task_fingerprints_and_unknown_revision(self):
        # The producer on codex/batch-reports at 6b331a5d used raw file digests.
        from engine.checkpoint_compat import compatible_digest
        from engine.resume import code_signature, script_digest
        self.assertEqual(code_signature()['scheduler.py'],
                         '66f964ec2048a053223ac1091aefd38bac36cfe1ad02739e5f617b1ad1ee7cb1')
        self.assertEqual(script_digest('engine/scientific/batch_cache.py'),
                         '2593c149501aaaaaee5d790626920dff215dfa63ee160b8dbf907eb5db3b8f95')
        self.assertEqual(compatible_digest('engine/scheduler.py', 'other-content'), 'other-content')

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
            self.cache.clean(bad, 1)
        self.assertEqual(path.read_text(), '{}')
        data = Path(receipt['cleanup'][0]['path'])
        data.symlink_to(self.assets, target_is_directory=True)
        with self.assertRaisesRegex(ValueError, 'Ссылки'):
            self.cache.clean(receipt, 1)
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
        self.assertEqual(c['pipeline']['batch_size'], 0)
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
