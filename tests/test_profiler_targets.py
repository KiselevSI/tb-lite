"""Publication contract for TB-Profiler's native and temporary target VCFs."""
import gzip
import os
import subprocess
import tempfile
import unittest
from pathlib import Path

WRAPPER = Path(__file__).resolve().parents[1] / 'engine/scientific/profile_with_targets.sh'

# Different compressed bytes let the test detect a whole-genome substitution,
# a recompression, or an accidental overwrite of an older native output.
HEADER = b'##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'


class ProfilerTargets(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        for label in ('whole', 'native', 'partial'):
            (self.root / label).write_bytes(gzip.compress(HEADER, mtime=len(label)))
        profiler = self.root / 'tb-profiler'
        profiler.write_text("""#!/usr/bin/env bash
set -eu
[[ "$1" == profile && "$2" == --prefix && "$4" == --temp && "$6" == --no_clean ]]
sample=$3
scratch=$5
mkdir -p vcf
cp whole "vcf/$sample.vcf.gz"
case "$TEST_MODE" in
    native) cp native "vcf/$sample.targets.vcf.gz"; cp partial "$scratch/id.targets_for_profile.vcf.gz" ;;
    temporary) cp partial "$scratch/id.targets_for_profile.vcf.gz" ;;
    ambiguous) touch "$scratch/1.targets_for_profile.vcf.gz" "$scratch/2.targets_for_profile.vcf.gz" ;;
    corrupt) echo bad > "$scratch/1.targets_for_profile.vcf.gz" ;;
    invalid) echo bad | gzip > "$scratch/1.targets_for_profile.vcf.gz" ;;
    failed) cp partial "$scratch/id.targets_for_profile.vcf.gz"; exit 19 ;;
esac
""")
        profiler.chmod(0o755)
        self.target = self.root / 'vcf/sample.targets.vcf.gz'

    def invoke(self, mode):
        env = dict(os.environ, PATH=str(self.root) + os.pathsep + os.environ['PATH'], TEST_MODE=mode)
        result = subprocess.run(['bash', WRAPPER, 'sample'], cwd=self.root, env=env, capture_output=True)
        self.assertFalse(list(self.root.glob('.tb-profiler.*')))
        return result

    def test_native_target_precedes_temporary_target(self):
        result = self.invoke('native')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.target.read_bytes(), (self.root / 'native').read_bytes())

    def test_header_only_target_is_preserved_byte_for_byte(self):
        result = self.invoke('temporary')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.target.read_bytes(), (self.root / 'partial').read_bytes())
        self.assertNotEqual(self.target.read_bytes(), (self.root / 'whole').read_bytes())

    def test_missing_ambiguous_or_damaged_target_fails(self):
        for mode in ('missing', 'ambiguous', 'corrupt', 'invalid'):
            with self.subTest(mode=mode):
                self.assertNotEqual(self.invoke(mode).returncode, 0)
                self.assertFalse(self.target.exists())

    def test_failed_profiler_exit_is_preserved(self):
        self.assertEqual(self.invoke('failed').returncode, 19)
        self.assertFalse(self.target.exists())
