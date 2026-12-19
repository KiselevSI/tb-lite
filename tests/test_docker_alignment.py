"""Contract between the engine catalogue, Conda solutions and Docker builds."""
import json
import unittest

from engine.config import ROOT, read_yaml
from engine.docker_images import identity, image_name, lock_file, package_versions, validate_image
from engine.scientific.catalog import ENVIRONMENTS


class DockerAlignment(unittest.TestCase):
    def test_scientific_packages_follow_reviewed_conda_solutions(self):
        snap = json.loads((ROOT / 'docs/engine/map/conda-snapshot.json').read_text())
        environments = set(ENVIRONMENTS) - {'host'}
        locks = {p.stem for p in lock_file('bwa').parent.glob('*.lock') if '-' not in p.stem}
        self.assertEqual(environments, locks)
        for name in sorted(environments):
            with self.subTest(env=name):
                self.assertEqual(ENVIRONMENTS[name]['image'], image_name(name))
                versions = package_versions(name)
                for pkg, wanted in snap['envs'][name]['policy'].items():
                    if name == 'spotyping' and pkg == 'python':
                        self.assertTrue(versions[pkg].startswith('2.7.'))
                    else:
                        self.assertEqual(versions[pkg], wanted, pkg)
        for pkg in ('samtools', 'htslib'):
            self.assertEqual(package_versions('bwa')[pkg], package_versions('samtools')[pkg])
            for name in environments:
                if pkg in package_versions(name):
                    self.assertEqual(package_versions(name)[pkg], '1.23', name)
        self.assertEqual(package_versions('tblg')['tblg'], '0.1.5')

    def test_preflight_validates_tags_and_requested_versions(self):
        cfg = read_yaml(ROOT / 'examples/tools.yaml')
        name = 'ismapper'
        labels = {'org.tb-lite.conda-lock-sha256': identity(name)}
        self.assertEqual(validate_image(name, image_name(name), labels, cfg), identity(name))
        with self.assertRaisesRegex(ValueError, 'не соответствует'):
            validate_image(name, image_name(name), {}, cfg)
        with self.assertRaisesRegex(ValueError, 'python=3.9.23'):
            validate_image(name, image_name(name), labels,
                           dict(versions={'python':'3.12'}, environment_versions={}))
        # The isolated Python 2 prefix also carries OpenSSL. A global exact
        # pin must not be accepted unless every installed copy matches.
        with self.assertRaisesRegex(ValueError, 'openssl=1.1.1w'):
            validate_image('spotyping', image_name('spotyping'),
                           {'org.tb-lite.conda-lock-sha256': identity('spotyping')},
                           dict(versions={'openssl':'3.6.5'}, environment_versions={}))
        custom = dict(versions={}, environment_versions={})
        self.assertIsNone(validate_image(name, 'local/custom:1', {}, custom))
        with self.assertRaisesRegex(ValueError, 'не соответствует'):
            validate_image(name, 'local/custom:1', {}, cfg)
