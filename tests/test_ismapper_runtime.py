"""Conda ISMapper must see a usable SAMtools before a sample is scheduled."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from engine.config import ROOT, read_yaml
from engine.environments import check_ismapper_samtools


class ISMapperRuntimeTests(unittest.TestCase):
    def test_default_recipe_pins_known_compatible_packages(self):
        required = {'bioconda::ismapper==2.0.2', 'bioconda::samtools==1.23', 'bioconda::htslib==1.23',
                    'conda-forge::python==3.9.23', 'bioconda::bwa==0.7.19', 'bioconda::blast==2.17.0',
                    'bioconda::bedtools==2.31.1', 'conda-forge::biopython==1.85',
                    'conda-forge::curl==8.21.0', 'conda-forge::zstd==1.5.7'}
        deps = read_yaml(ROOT / 'environments/conda/ismapper/environment.yaml')['dependencies']
        self.assertTrue(required.issubset(deps))

    def test_actual_stderr_banner_and_loader_failure(self):
        with TemporaryDirectory() as d:
            prefix = Path(d)
            binary = prefix / 'bin/samtools'
            binary.parent.mkdir()
            info = {'conda_prefix': d, 'executables': {}, 'tool_versions': {}}
            env = {'PATH': str(binary.parent)}
            binary.write_text('#!/bin/sh\necho "Version: 1.23 (using htslib 1.23)" >&2\nexit 1\n')
            binary.chmod(0o755)
            check_ismapper_samtools(info, env)
            self.assertEqual(info['tool_versions']['samtools'], '1.23')
            self.assertEqual(info['executables']['samtools']['path'], str(binary))
            binary.write_text('#!/bin/sh\necho "missing libcrypto.so.1.0.0" >&2\nexit 127\n')
            with self.assertRaisesRegex(ValueError, 'код 127.*libcrypto'):
                check_ismapper_samtools(info, env)
            with self.assertRaisesRegex(ValueError, 'conda_prefix и SAMTOOLS'):
                check_ismapper_samtools(info, dict(env, SAMTOOLS='/unavailable/samtools'))
