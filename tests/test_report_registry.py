"""No pipeline launches. Only publication events and disposable metadata."""
import hashlib
import io
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
import batch_reports as reports
import benchmark_summary
import report_registry as registry
import batch_report_tasks as jobs


class RegistryTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix="published files ", dir=Path.home())
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.source = self.root / "output"
        self.source.mkdir()
        self.run = registry.begin(self.source)

    def inputs(self, key):
        config = SimpleNamespace(input_dir=self.source, registry=registry.snapshot(self.source),
                                 scan_threads=2, signatures=[], report_threads=1)
        with patch.object(os, "scandir", side_effect=AssertionError("unexpected listing")), \
                patch("sys.stdout", io.StringIO()):
            paths = jobs.prepare(config, key)
        return paths, config.signatures

    def put(self, name):
        path = self.source / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("demo")
        return path

    def events(self, n, *names):
        payload = "".join(name + "\n" for name in names).encode()
        digest = hashlib.sha256(payload).hexdigest().encode()
        (self.run / f"{n}.events").write_bytes(payload + b"#sha256\t" + digest + b"\n")

    def test_multi_part_real_paths_only_deduplicated_and_revalidated(self):
        first = "fastp/abc X/not-predicted.fastp.json"
        second = "fastp/other/ZZ.fastp.json"
        self.events(1, first, "other/nope", "fastp/.hidden/X.fastp.json")
        self.events(2, second, first, "fastp/ignored.json", "fastp/x/y/a.fastp.json")
        a, b = self.put(first), self.put(second)
        self.put("fastp/old/leaked.fastp.json")
        registry.finish(self.run, 2)
        paths, tags = self.inputs("fastp")
        self.assertEqual(paths, [b, a])
        self.assertEqual(len(tags), 2)
        a.write_text("new metadata")
        self.assertNotEqual(tags, self.inputs("fastp")[1])
        self.assertEqual(self.inputs("is6110")[0], ([], True))
        b.unlink()
        with self.assertRaises(FileNotFoundError):
            self.inputs("fastp")

    def test_benchmark_uses_same_inventory(self):
        names = ["fastp/S/S.fastp.json", "stats/picard/wgs/S/S.CollectWgsMetrics.coverage_metrics"]
        for sample in ("S", "OLD"):
            self.put(f"fastp/{sample}/{sample}.fastp.json").write_text(
                '{"summary":{"before_filtering":{"total_reads":2,"total_bases":4}}}')
            self.put(f"stats/picard/wgs/{sample}/{sample}.CollectWgsMetrics.coverage_metrics").write_text(
                "GENOME_TERRITORY\tMEAN_COVERAGE\n1\t2.5\n")
        registry.seal(self.run, names)
        snapshot = registry.snapshot(self.source)
        with patch.object(Path, "glob", side_effect=AssertionError("unexpected glob")):
            self.assertEqual(benchmark_summary.load_fastp(self.source, snapshot), {"S": {"reads": 2, "bases": 4}})
            self.assertEqual(benchmark_summary.load_coverage(self.source, snapshot), {"S": 2.5})

    def test_incomplete_or_corrupt_never_uses_subset(self):
        self.events(1, "fastp/A/A.fastp.json")
        registry.finish(self.run, 2)
        self.assertIsNone(registry.snapshot(self.source))
        self.run = registry.begin(self.source)
        with self.assertRaisesRegex(ValueError, "не завершён"):
            registry.snapshot(self.source)
        (self.run / "1.events").write_bytes(b"partial\n")
        with self.assertRaisesRegex(ValueError, "журнал"):
            registry.finish(self.run, 1)
        with self.assertRaisesRegex(ValueError, "не завершён"):
            registry.snapshot(self.source)

    def test_truncation_and_new_generation(self):
        registry.seal(self.run, ["fastp/B/Q.fastp.json"])
        (self.run / "fastp.list").write_text("")
        with self.assertRaisesRegex(ValueError, "целостность"):
            self.inputs("fastp")
        other = registry.begin(self.source)
        with self.assertRaisesRegex(ValueError, "не завершён"):
            registry.snapshot(self.source)
        with self.assertRaisesRegex(ValueError, "Неактивный"):
            registry.seal(self.run, [])
        registry.seal(other, [])
        self.assertEqual(registry.snapshot(self.source)["run"], other.name)

    def test_reject_unsafe_paths_and_links(self):
        for name in ("/abs", "../../x", "x//file", "./a", "foo\nbar", "a\tb"):
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, "Недопустимый"):
                registry.seal(registry.begin(self.source), [name])
        link = self.source / "fastp"
        (self.root / "A").mkdir()
        (self.root / "A/A.fastp.json").write_text("outside")
        link.symlink_to(self.root)
        registry.seal(registry.begin(self.source), ["fastp/A/A.fastp.json"])
        with self.assertRaisesRegex(ValueError, "ссылок"):
            self.inputs("fastp")

    def test_same_basename_in_distinct_directories_still_fails(self):
        files = ["fastp/A/X.fastp.json", "fastp/B/X.fastp.json"]
        for name in files:
            self.put(name)
        registry.seal(self.run, files)
        with self.assertRaisesRegex(ValueError, "Повтор имени"):
            self.inputs("fastp")

    def test_preview_reads_only_metadata_and_status_reports_failure(self):
        out = self.root / "check only"
        source = self.source
        registry.seal(self.run, ["fastp/foo/filename.fastp.json"])
        cmd = ["bash", ROOT / "tb-lite.sh"]
        result = subprocess.run([*cmd, "--dry-run", "--input-dir", source, "--outdir", out],
                                capture_output=True, text=True, timeout=10)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Реестр публикации", result.stdout)
        self.assertIn("FINAL_TABLE.xlsx", result.stdout)
        self.assertFalse(out.exists())
        out.mkdir()
        display = reports.Display(io.StringIO())
        with self.assertRaises(KeyboardInterrupt), display.monitor(out):
            display.show(reports.plan(False))
            self.assertIn("сборка", (out / reports.STATUS_FILE).read_text())
            raise KeyboardInterrupt
        result = subprocess.run([*cmd, "--status", "--outdir", out],
                                capture_output=True, text=True, timeout=10)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("остановлено", result.stdout)
        self.assertIn("general.tsv", result.stdout)

    def test_optional_nextflow_publication_adapter(self):
        # Exercise only the installed JAR's in-memory event API. No Nextflow CLI,
        # workflow, plugins, container, databases, or external dependencies.
        jar = Path.home() / ".nextflow/framework/25.10.4/nextflow-25.10.4-one.jar"
        if not jar.is_file() or not shutil.which("java"):
            self.skipTest("local Nextflow 25.10.4 JAR and Java required")
        nested = self.put("is6110/subdir/A__REF_table.txt")
        self.put("is6110/subdir/unused")
        self.put("is6110/subdir/stale__REF_table.txt")
        self.put("work/source/A__REF_table.txt")
        self.put("work/source/unused")
        flat = self.put("fastp/S/name.fastp.json")
        script = """
            import nextflow.trace.event.FilePublishEvent
            import java.nio.file.Path
            def session = new nextflow.Session()
            session.observersV1 = []
            nextflow.Global.session = session
            def root = Path.of(args[0])
            ReportPublications.install(root, [warn: {println(it)}])
            assert session.observersV1.size() == 1
            def flat = root.resolve('fastp/S/name.fastp.json')
            [root.resolve('is6110/subdir'), flat, flat, root.parent.resolve('excluded')].each {target ->
                session.notifyFilePublish(new FilePublishEvent(root.resolve('work/source'), target))
            }
            session.notifyFlowComplete()
        """
        part = self.run / "1.events"
        result = subprocess.run(["java", f"-Djava.io.tmpdir={self.root}", "-cp", f"{jar}:{ROOT / 'legacy/nextflow/lib'}",
                                 "groovy.ui.GroovyMain", "-e", script, str(self.source)],
                                cwd=self.root, env=dict(os.environ, TBLITE_REPORT_EVENTS=str(part)),
                                capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(sorted(registry._events(part)),
                         ["fastp/S/name.fastp.json", "is6110/subdir/A__REF_table.txt", "is6110/subdir/unused"])
        registry.finish(self.run, 1)
        self.assertEqual(self.inputs("is6110")[0], ([nested], True))
        self.assertEqual(self.inputs("fastp")[0], [flat])
