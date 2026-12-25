"""Integration boundaries for incremental WGS and metadata-only inputs/results."""
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from test_scientific import ScientificFixture
from engine.input_identity import WindowInputs
from engine.storage import FileChecks, publish, valid_artifacts
from engine.scientific.graph import build
from engine.state import State
from engine.wgs_plan import WgsPlan


class WgsWindows(ScientificFixture):
    def cohort(self):
        self.csv.write_text('sample,fastq_1\n' + ''.join(f'S{i},{self.fq}\n' for i in range(70)))

    def test_windows_hold_future_batches_and_preserve_cohort_dependencies(self):
        self.cohort()
        for size in (0, 40):
            config = self.config(pipeline=dict(self.options['pipeline'], batch_size=size, snp_matrix=True))
            plan = WgsPlan(config)
            eager = build(config)
            seen = set()
            phases = []
            with closing(State(self.root/f'state-{size}.sqlite')) as state:
                for window, number, sealed in plan.windows(state, False):
                    phases.append((number, sealed))
                    if len(phases) == 1:
                        self.assertIn('validate_raw:S0', plan)
                        self.assertNotIn('validate_raw:S32', plan)
                    for t in window:
                        self.assertEqual(t.module, eager[t.key].module, t.key)
                        self.assertEqual(t.needs, eager[t.key].needs, t.key)
                        self.assertTrue(set(t.needs).issubset(seen), t.key)
                        seen.add(t.key)
                        t.state = 'success'
            self.assertEqual(seen, set(eager))
            self.assertEqual(len(seen), plan.total)
            self.assertEqual(plan.summary()['tasks']['done'], plan.total)
            self.assertEqual(sum(sealed for _, sealed in phases), 2 if size else 0)

    def test_fastq_open_and_future_record_resolution_are_deferred(self):
        absent = str(self.root / 'absent.fq.gz')
        self.csv.write_text('sample,fastq_1\n' + ''.join(
            f'S{i},{self.fq if i < 32 else absent}\n' for i in range(33)))
        config = self.config()
        original = Path.resolve
        def forbid_future(path, *args, **kwargs):
            if str(path) == absent:
                self.fail('future FASTQ was resolved before first window')
            return original(path, *args, **kwargs)
        with closing(State(self.root/'input.sqlite')) as state, patch.object(Path, 'resolve', forbid_future):
            plan = WgsPlan(config)
            windows = plan.windows(state, False)
            window, _, _ = next(windows)
            inputs = WindowInputs(state, False, False, False, lambda *_: None)
            inputs.prepare(config, window)
            self.assertFalse(inputs.window_stamps)
            sample = plan['validate_raw:S0']
            with patch.object(Path, 'open', side_effect=AssertionError('unexpected payload read')):
                inputs.for_task(sample)
                self.assertTrue(inputs[str(self.fq)].startswith('stat-v1:'))
                inputs.check_stable()

    def test_private_files_use_stat_and_public_file_is_hashed_once_during_copy(self):
        config = self.config()
        t = build(config)['fastp:A']
        t.work = self.root/'attempt'
        out = self.root/'new-out'
        out.mkdir()
        for folder in t.module['outputs'].values():
            (t.work/folder).mkdir(parents=True)
        (t.work/'products'/'A.fq.gz').write_bytes(b'private')
        (t.work/'public'/'A.json').write_bytes(b'published')
        with closing(State(self.root/'db.sqlite')) as state:
            state.start_run('test', config)
            checks = FileChecks()
            with patch('engine.storage.digest', side_effect=AssertionError('unexpected hash pass')):
                artifacts = publish(t, out, 'test', state, checks=checks, metadata_private=True)
            private = artifacts['data']
            self.assertTrue(private['files']['A.fq.gz'].startswith('stat-v1:'))
            self.assertEqual(len(artifacts['public']['files']['A.json']), 64)
            self.assertTrue(valid_artifacts(artifacts, checks=checks))
            path = Path(private['path'])/'A.fq.gz'
            path.write_bytes(b'changed')
            self.assertFalse(valid_artifacts(artifacts, checks=checks))
