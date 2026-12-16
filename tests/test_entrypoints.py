"""Keep the old executor behind an explicit legacy entry, without running it."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]


class LegacyEntrypoints(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.legacy = self.root / 'legacy/nextflow'
        self.legacy.mkdir(parents=True)
        (self.legacy / 'main.nf').touch()
        shutil.copyfile(ROOT / 'nextflow-legacy.sh', self.root / 'nextflow-legacy.sh')
        capture = self.root / 'nextflow'
        capture.write_text(f'#!{sys.executable}\nimport json, os, sys\nfrom pathlib import Path\n'
                           "Path(os.environ['RECORDED_ARGS']).write_text(json.dumps(sys.argv[1:]))\n")
        capture.chmod(0o755)
        self.record = self.root / 'argv.json'
        self.environment = dict(os.environ, RECORDED_ARGS=str(self.record), CAPTURE_ARGS=str(capture),
                                PATH=str(self.root) + os.pathsep + os.environ['PATH'])

    def invoke(self, *args):
        result = subprocess.run(['bash', str(self.root / 'nextflow-legacy.sh'), *args],
                                env=self.environment, capture_output=True, text=True, timeout=10)
        self.assertEqual(result.returncode, 0, result.stderr)
        return json.loads(self.record.read_text())

    def test_batch_launcher_is_only_in_legacy(self):
        self.assertFalse((ROOT / 'run_batches.sh').exists())
        self.assertTrue((ROOT / 'legacy/nextflow/run_batches.sh').is_file())
        (self.legacy / 'run_batches.sh').write_text('#!/bin/bash\nexec "$CAPTURE_ARGS" "$@"\n')
        args = self.invoke('batches', '--pipeline', str(self.root), '--input', 'path with spaces.csv',
                           '--batch-size', '2', '--resume-from', '3')
        self.assertEqual(args, ['--pipeline', str(self.legacy), '--input', 'path with spaces.csv',
                                '--batch-size', '2', '--resume-from', '3'])

    def test_explicit_scientific_legacy_entries_are_preserved(self):
        for mode, name in (('main', 'main.nf'), ('reports', 'batch_reports.nf'), ('matrix', 'snp_matrix.nf')):
            with self.subTest(mode=mode):
                self.assertEqual(self.invoke(mode, '--outdir', 'separate results'),
                                 ['run', str(self.legacy / name), '--outdir', 'separate results'])


if __name__ == '__main__':
    unittest.main()
