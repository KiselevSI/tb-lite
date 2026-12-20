import csv
import os
import subprocess
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

from engine.scientific.commands import fastqc_report_name

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'bin'))
from multiqc_overview import LIMIT, overview


class MultiQCOverviewTests(unittest.TestCase):
    def test_partial_sources_units_and_escaped_sample_id(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            name = 'S&1'
            wgs = root / (name + '.CollectWgsMetrics.coverage_metrics')
            wgs.write_text('## metrics\nGENOME_TERRITORY\tMEDIAN_COVERAGE\tPCT_1X\tPCT_10X\tPCT_30X\n'
                           '100\t42\t1\t0.9\t0.75\n\n## HISTOGRAM\ncoverage\n999\n')
            flag = root / 'missing-wgs.flagstat'
            flag.write_text('0 + 0 mapped (0.00% : N/A)\n')
            html = overview({'wgs':[str(wgs)], 'flagstat':[str(flag)]})
            self.assertIn('42×', html)
            self.assertIn('75,00%', html)
            self.assertIn('S&amp;1', html)
            self.assertIn('0,00%', html)
            self.assertIn('—', html)
            self.assertIn('10–29× · 15,00%', html)
            self.assertEqual(html.count('<th scope="row">'), 2)
            self.assertEqual(overview({'wgs':[], 'flagstat':[]}), '')

    def test_limits_only_the_preview(self):
        with tempfile.TemporaryDirectory() as tmp:
            flags = []
            for n in range(LIMIT + 3):
                path = Path(tmp) / f'sample{n}.flagstat'
                path.write_text(f'1 + 0 mapped ({n}.00% : N/A)\n')
                flags.append(str(path))
            html = overview({'wgs':[], 'flagstat':flags})
            self.assertEqual(html.count('<th scope="row">'), LIMIT)
            self.assertIn(f'из {len(flags)}', html)
            self.assertNotIn(f'scope="row">sample{LIMIT}<', html)
            self.assertNotIn('href="#picard-wgsmetrics-cov"', html)

    def test_mate_and_sample_suffix_are_distinct(self):
        self.assertEqual(fastqc_report_name(Path('S/S_1_fastqc.zip')), 'S [R1]_fastqc.zip')
        self.assertEqual(fastqc_report_name(Path('S_1/S_1_fastqc.zip')), 'S_1 [SE]_fastqc.zip')
        self.assertEqual(fastqc_report_name(Path('S/S_2_fastqc.zip')), 'S [R2]_fastqc.zip')
        self.assertEqual(fastqc_report_name(Path('S/lane_fastqc.zip')), 'lane_fastqc.zip')

    @unittest.skipUnless(os.environ.get('TB_LITE_TEST_MULTIQC'), 'requires prepared MultiQC')
    def test_multiqc_keeps_parsed_mates_even_when_internal_filenames_collide(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for i, (sample, stem) in enumerate([('S', 'S_1'), ('S', 'S_2'), ('S_1', 'S_1'),
                                                  ('S.sorted', 'S.sorted_1'), ('S.sorted', 'S.sorted_2')]):
                subdir = root / 'inputs' / str(i)
                subdir.mkdir(parents=True)
                name = fastqc_report_name(Path(sample) / (stem + '_fastqc.zip'))
                with zipfile.ZipFile(subdir / name, 'w') as archive:
                    archive.writestr(stem + '_fastqc/', '')
                    archive.writestr(stem + '_fastqc/fastqc_data.txt',
                        f'##FastQC\t0.12.1\n>>Basic Statistics\tpass\n#Measure\tValue\nFilename\t{stem}.gz\n'
                        'File type\tConventional base calls\nEncoding\tSanger / Illumina 1.9\n'
                        'Total Sequences\t10\nSequences flagged as poor quality\t0\nSequence length\t100\n%GC\t50\n>>END_MODULE\n')
            proc = subprocess.run([os.environ['TB_LITE_TEST_MULTIQC'], '--config', ROOT / 'assets/multiqc/multiqc_config.yaml',
                                   '--module', 'fastqc', 'inputs'],cwd=root, text=True, capture_output=True, timeout=60,
                                  env={k: v for k, v in os.environ.items() if k not in ('PYTHONPATH', 'PYTHONHOME')})
            self.assertEqual(proc.returncode, 0, proc.stderr)
            datafile = root / 'multiqc_data/multiqc_fastqc.txt'
            self.assertTrue(datafile.is_file(), proc.stderr + str(list(root.iterdir())))
            with datafile.open() as stream:
                rows = list(csv.DictReader(stream, delimiter='\t'))
            self.assertCountEqual([row['Sample'] for row in rows], ['S [R1]', 'S [R2]', 'S_1 [SE]',
                                                                       'S.sorted [R1]', 'S.sorted [R2]'])
