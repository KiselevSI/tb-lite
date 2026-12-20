"""Small synthetic report fixtures only. No Nextflow runs or published cohort inputs."""
import csv
import gzip
import importlib.util
import io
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
sys.path.insert(0, str(ROOT / "bin"))
import batch_report_tasks as jobs
import batch_reports as reports
import report_paths
import report_registry
import report_resume
from concat_tables import concatenate
from report_io import ordered_map

HAS_EXCEL = all(importlib.util.find_spec(m) for m in ("pandas", "openpyxl", "xlsxwriter", "Bio"))


def put(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


class SchedulerTest(unittest.TestCase):
    def test_graph(self):
        for kraken in (True, False):
            tasks = reports.plan(kraken)
            self.assertEqual(set(jobs.TASKS), set(report_resume.ARTIFACTS))
            self.assertEqual(set(tasks), set(jobs.TASKS) - (set() if kraken else {"kraken"}))
            self.assertEqual("kraken" in tasks["final"].needs, kraken)
            self.assertEqual(set(tasks["filter"].needs), {"tblg", "tbmix"})
            self.assertIn("samples", tasks["general"].needs)
            self.assertIn("samples", tasks["tbmix"].needs)
            self.assertIn("fastp", tasks["final"].needs)
            self.assertNotIn("fastp", tasks["general"].needs)
            self.assertNotIn("fastp", tasks["tbmix"].needs)
            self.assertFalse(tasks["fastp"].needs)

    def test_progress(self):
        tasks = reports.plan(False)
        t = tasks["general"]
        t.state, t.percent = "идёт", 41
        tasks["samples"].state = "готово"
        with patch.dict(os.environ, TERM="xterm"):
            stream = io.StringIO()
            stream.isatty = lambda: True
            display = reports.Display(stream)
            display.show(tasks)
            display.show(tasks)
            for label in ("41%", "очередь", "идёт", "✓", "FINAL_TABLE.xlsx", "░", "\033[2K"):
                self.assertIn(label, stream.getvalue())
        stream = io.StringIO()
        display = reports.Display(stream)
        display.show(tasks)
        display.show(tasks)
        self.assertNotIn("\033", stream.getvalue())
        self.assertIn("[прошло ", stream.getvalue())
        self.assertEqual(len(stream.getvalue().splitlines()), len(tasks))

    def test_elapsed_spans_days_and_keeps_running_after_last_refresh(self):
        stream = io.StringIO()
        stream.isatty = lambda: True
        tasks = reports.plan(False)
        task = tasks["general"]
        task.started, task.elapsed, task.state, task.percent = 123, 3723, "готово", 100
        with patch.dict(os.environ, TERM="xterm", COLUMNS="80"), \
                patch.object(reports.time, "monotonic", return_value=100) as clock:
            display = reports.Display(stream)
            display.show(tasks)
            clock.return_value += 7 * 86400 + 125.9
            display.show(tasks)
            clock.return_value += 4
            self.assertEqual(display.elapsed(), "168:02:09")
        text = stream.getvalue()
        self.assertIn("прошло 00:00:00", text)
        self.assertIn("прошло 168:02:05", text)
        self.assertIn("в очереди 11", text)
        self.assertEqual(text.count("01:02:03"), 2)

    def test_counting_before_total_is_known(self):
        task = reports.Task("Список для Excel", state="идёт", percent=-1, detail="fastp 2,048")
        stream = io.StringIO()
        display = reports.Display(stream)
        for task.elapsed in (1, 2, 60):
            display.show({"fastp": task})
        self.assertEqual(stream.getvalue().count("fastp 2,048"), 2)
        self.assertNotIn("-1%", stream.getvalue())

    def test_parallel_reading(self):
        self.assertEqual(list(ordered_map(str, iter(range(50)), 3)), list(map(str, range(50))))
        with tempfile.TemporaryDirectory() as d:
            paths = [Path(d) / str(i) for i in range(4)]
            for path, text in zip(paths, ("", "a\tb\r\n1\t2\r\n", "a\tb\n", "a\tb\n3\t4\n")):
                put(path, text)
            for threads in (1, 3):
                dest = Path(d) / "out.tsv"
                concatenate(paths, dest, keep_header=True, threads=threads)
                self.assertEqual(dest.read_bytes(), b"a\tb\n1\t2\n3\t4\n")

    def test_is6110(self):
        from build_is6110_tables import write_tables
        with tempfile.TemporaryDirectory() as d:
            root = Path(d).resolve()
            inputs = [root / "r" / ("A__REF_table" + ext) for ext in (".txt", "")]
            for path in inputs:
                put(path, "header\n")
            write_tables(inputs, root / "legacy")
            write_tables(inputs, root / "direct", direct=True, threads=2)
            for file in (root / "legacy").glob("*.tsv"):
                self.assertEqual(file.read_bytes(), (root / "direct" / file.name).read_bytes())
            with patch.object(jobs, "status"):
                config = type("Config", (), dict(input_dir=root, platform=root / "empty",
                                                  report_threads=1, scan_threads=None, signatures=[]))
                config.paths = jobs.prepare(config, "is6110")
                jobs.is6110(config)
            self.assertIn("runs_selected\t0", (root / "empty/is6110/import_stats.tsv").read_text())

    def test_invalid_budget(self):
        for option in ("--report-jobs", "--general-threads", "--snp-threads", "--profiler-jobs",
                       "--report-threads", "--snp-sort-mem", "--scan-threads", "--report-layout"):
            with self.subTest(option=option), patch("sys.stderr", io.StringIO()), self.assertRaises(SystemExit):
                reports.parse_args(["--input-dir", "data", "--outdir", "tmp", option, "0"])

    def test_both_paths_required_except_for_check(self):
        self.assertTrue(reports.parse_args(["--check"]).check)
        with tempfile.TemporaryDirectory() as d:
            dest = Path(d) / "new reports"
            for args in (["--outdir", dest], ["--input-dir", d],
                         ["--input-dir", Path(d) / "missing", "--outdir", dest]):
                with self.subTest(args=args):
                    result = subprocess.run(["bash", ROOT / "run_batch_reports.sh", *args],
                                            text=True, capture_output=True)
                    self.assertEqual(result.returncode, 2)
                    self.assertIn("--input-dir", result.stderr)
                    self.assertFalse(dest.exists())

    def test_explicit_system_tmp_is_rejected(self):
        result = subprocess.run(["bash", ROOT / "run_batch_reports.sh", "--check",
                                 "--report-tmpdir", "/tmp/."], text=True, capture_output=True)
        self.assertEqual(result.returncode, 2)
        self.assertIn("--report-tmpdir", result.stderr)

    def test_docker_reports_use_engine_image_from_any_directory(self):
        from engine.docker_images import image_name

        with tempfile.TemporaryDirectory() as d:
            docker = Path(d) / "docker"
            docker.write_text('#!/bin/sh\nprintf "%s\\n" "$@"\n')
            docker.chmod(0o755)
            env = dict(os.environ, PATH=d + os.pathsep + os.environ["PATH"])
            result = subprocess.run(["bash", ROOT / "run_batch_reports.sh", "--profile", "docker", "--check"],
                                    cwd=d, env=env, text=True, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            args = result.stdout.splitlines()
            self.assertEqual(args[-4:], [image_name("reports"), "python3", str(ROOT / "bin/batch_reports.py"), "--check"])
            self.assertIn("--pull=never", args)

    def test_conda_registry_and_stale_cache(self):
        with tempfile.TemporaryDirectory(dir=Path.home()) as d:
            home = Path(d)
            stale = home / "miniconda3/envs/tb-lite-reports"
            selected = home / "other disk/env-current"
            put(stale / "bin/python", "#!/bin/sh\nexit 1\n")
            (stale / "bin/python").chmod(0o755)
            put(home / ".conda/environments.txt", f"{selected}\n")
            for package in ("pandas", "openpyxl", "xlsxwriter", "biopython"):
                put(selected / f"conda-meta/{package}-1.json", "{}")
            put(selected / "bin/python", '#!/bin/sh\necho "registry python"\n')
            (selected / "bin/python").chmod(0o755)
            env = dict(os.environ, HOME=d, TB_LITE_REPORT_CONDA="")
            cmd = ["bash", ROOT / "run_batch_reports.sh", "--profile", "conda", "--check"]
            result = subprocess.run(cmd, env=env, text=True, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stdout.strip(), "registry python")
            env["TB_LITE_REPORT_CONDA"] = str(home / "missing")
            result = subprocess.run(cmd, env=env, text=True, capture_output=True)
            self.assertEqual(result.returncode, 2)
            self.assertIn("TB_LITE_REPORT_CONDA", result.stderr)


class PathDiscoveryTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(dir=Path.home())
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name) / "data set"
        self.index = Path(temp.name) / "index"

    def discover(self, suffix=".txt", **kwargs):
        with patch("sys.stdout", io.StringIO()):
            paths = report_paths.discover(self.root, suffix, 3, index_dir=self.index, **kwargs)
        return jobs.required(paths, self.root)

    def test_reports_use_directory_inputs_only(self):
        self.assertEqual(reports.parse_args(["--check"]).report_layout, "auto")
        sheet = self.root / "old.csv"
        put(sheet, "sample,fastq_1,fastq_2\nA,read1,read2\n")
        for args in (["--samplesheet", str(sheet)], [f"--samplesheet={sheet}"]):
            with self.subTest(args=args):
                result = subprocess.run(["bash", ROOT / "run_batch_reports.sh", "--check", *args],
                                        text=True, capture_output=True)
                self.assertEqual(result.returncode, 2)
                self.assertIn("--samplesheet", result.stderr)

    def test_progress_distinguishes_files_from_directories(self):
        put(self.root / "A/A.txt", "")
        put(self.root / "B/other.log", "")
        put(self.root / "C/ignored.log", "")
        put(self.root / ".hidden/.hidden.txt", "")
        with patch.object(report_paths, "status") as notify:
            self.assertEqual(self.discover(nested=True), [self.root / "A/A.txt"])
        self.assertTrue(any(percent == -1 and "файлов 1 · папок 3 ·" in detail
                            for (percent, detail), _ in notify.call_args_list))
        self.assertEqual(notify.call_args_list[-1].args, (20, "data set · файлов 1"))
        self.discover(nested=True, standard=True)
        with patch.object(report_paths, "status") as notify:
            self.assertEqual(self.discover(nested=True, standard=True), [self.root / "A/A.txt"])
        self.assertTrue(any("файлов 1 · папок 3/3" in detail
                            for (_, detail), _ in notify.call_args_list))

    def test_standard_avoids_sample_scans_and_reuses_root(self):
        for i in range(129):
            put(self.root / f"A.{i}/A.{i}.txt", "")
        put(self.root / ".hidden/.hidden.txt", "")
        put(self.root / "other", "")
        expected = self.discover(nested=True)
        self.assertEqual(len(expected), 129)
        with patch.object(report_paths, "_scan_sample", side_effect=AssertionError("unexpected scan")), \
                patch.object(report_paths, "status") as notify:
            self.assertEqual(self.discover(nested=True, standard=True), expected)
            self.assertEqual(notify.call_args_list[0].args[0], -1)
            self.assertIn("129", notify.call_args_list[-1].args[1])
        with patch.object(os, "scandir", side_effect=AssertionError("unexpected listing")):
            self.assertEqual(self.discover(nested=True, standard=True), expected)

    def test_index_rechecks_nested_paths_and_handles_missing_subdir(self):
        first = self.root / "A/results/A.txt"
        put(first, "")
        (self.root / "B").mkdir()
        self.assertEqual(self.discover(nested=True, standard=True, subdir="results"), [first])
        renamed = first.with_name("old.name.txt")
        first.rename(renamed)
        second = self.root / "B/results/B.txt"
        put(second, "")
        self.assertEqual(self.discover(nested=True, standard=True, subdir="results"), [second, renamed])
        put(self.root / "B/results/old.name.txt", "")
        with self.assertRaisesRegex(ValueError, "Повтор имени"):
            self.discover(nested=True, subdir="results")
        second.unlink()
        with self.assertRaisesRegex(ValueError, "Повтор имени"):
            self.discover(nested=True, standard=True, subdir="results")

    def test_fallback_reads_both_suffixes_once(self):
        put(self.root / "A/A.tsv", "")
        put(self.root / "A/other.log", "")
        put(self.root / "B/B.tsv", "")
        put(self.root / "B/B.log", "")
        suffixes = (".tsv", ".log")
        expected = self.discover(suffixes, nested=True)
        with patch.object(report_paths, "_scan_sample", wraps=report_paths._scan_sample) as scan:
            self.assertEqual(self.discover(suffixes, nested=True, standard=True), expected)
            scan.assert_called_once()

    def test_changed_root_and_damaged_cache_are_rescanned(self):
        first, second = self.root / "A.txt", self.root / "B.txt"
        put(first, "")
        self.assertEqual(self.discover(standard=True), [first])
        put(second, "")
        changed = self.root.stat().st_mtime_ns + 1_000_000_000
        os.utime(self.root, ns=(changed, changed))
        self.assertEqual(self.discover(standard=True), [first, second])
        index = next(self.index.glob("*.idx"))
        index.write_bytes(index.read_bytes().replace(b"B.txt", b"Z.txt"))
        self.assertEqual(self.discover(standard=True), [first, second])
        with patch.object(os, "scandir", side_effect=AssertionError("unexpected listing")):
            self.assertEqual(self.discover(standard=True), [first, second])

    def test_flat_symlink_does_not_cache_target_state(self):
        path = self.root / "alias.txt"
        target = self.root.parent / "target"
        put(self.root / "other.txt", "")
        path.symlink_to(target)
        self.assertEqual(len(self.discover(standard=True)), 1)
        put(target, "")
        self.assertEqual(len(self.discover(standard=True)), 2)


@unittest.skipUnless(HAS_EXCEL, "requires the report Python environment")
class SyntheticReports(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix=".tb lite ", dir=Path.home())
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.source = self.root / "batch data"
        self.out = self.root / "separate reports"
        self.platform = self.out / "tb-platform"
        self.general = self.out / "general"
        # Run the report writers with private dummy reference files.
        (self.root / "bin").mkdir()
        for name in ("batch_reports.py", "batch_report_tasks.py", "report_io.py", "report_paths.py", "report_resume.py",
                     "report_registry.py", "report_observer.py", "report_dashboard.html", "profiler_parser.py",
                     "filter_tbmix.py", "filter_table_by_samples.py", "concat_tables.py", "build_spoligo_table.py",
                     "build_metrics_table.py", "build_is6110_tables.py", "build_final_table.py",
                     "kraken_top_hits.py", "merge_snp_shards.sh", "write_import_snp_sql.py"):
            shutil.copyfile(ROOT / "bin" / name, self.root / "bin" / name)
        shutil.copyfile(ROOT / "run_batch_reports.sh", self.root / "run_batch_reports.sh")
        shutil.copyfile(ROOT / "tb-lite.sh", self.root / "tb-lite.sh")
        put(self.root / "assets/h37rv.gbk",
            "LOCUS       MOCK                       1 bp    DNA     linear   UNK 01-JAN-2000\n"
            "DEFINITION  Dummy.\nACCESSION   MOCK\nORIGIN\n        1 n\n//\n")
        put(self.root / "assets/spoldb4/spoldb4_reference.tsv", "octal\tsit\n0123\tX\n")
        put(self.source / "Reports/general/FINAL_TABLE.xlsx", "old excel")
        put(self.source / "Reports/tb-platform/general.tsv", "old tsv")
        self.shards = self.source / "snp_db/shards"
        self.shards.mkdir(parents=True)
        for tag in ("sites", "alleles", "vcfrows"):
            with gzip.open(self.shards / f"{tag}.batch_1.tsv.gz", "wt") as fh:
                fh.write("")
        put(self.shards / "samples.batch_1.txt", "A\n")
        put(self.shards / "counts.batch_1.tsv", "sites\t0\nalleles\t0\nvcfrows\t0\n")
        for sample in ("B", "A"):
            put(self.source / f"fastp/{sample}/{sample}.fastp.json", "{}")
            put(self.source / f"stats/picard/wgs/{sample}/{sample}.CollectWgsMetrics.coverage_metrics",
                "GENOME_TERRITORY\tMEAN_COVERAGE\n1\t1.234\n")
            put(self.source / f"stats/samtools/flagstat/{sample}/{sample}.flagstat", "mapped (50.0%)\n")
            put(self.source / f"tb-mix/{sample}.mix.tsv",
                f"Sample\tLvl1\tLvl2\tLvl3\tLvl4\tLvl5\n{sample}\t-\t-\t-\t-\t-\n")
        put(self.source / "stats/bcftools/A.bcftools_stats.txt", "SN\t0\tnumber of records:\t0\n")
        put(self.source / "tb-profiler/drug-resist/A/results/A.results.json", '{"drtype":"test"}')
        put(self.source / "lineage/A.lg.tsv", "Sample\tlevel_1\nA\t-\n")
        put(self.source / "spotyping/A/A.tsv", "A\t0000\t0123\n")
        put(self.source / "spotyping/A/A.log", "Spacer1 0 2\n")
        put(self.source / "rd/A/A.rd.tsv", "Sample\tvalue\nA\t0\nA\t1\n")
        put(self.source / "kraken2/combined/mock.all_samples.txt",
            "name\tA.bracken.add_Unclassified.tsv_frac\ndummy\t1\n")
        put(self.source / "is6110/test/A/A__REF_table.txt", "header\n")

    def collect(self, *args, cli=False):
        entry = [self.root / "tb-lite.sh", "--reports-only"] if cli else [self.root / "run_batch_reports.sh"]
        env = dict(os.environ, PATH=str(Path(sys.executable).parent) + ":" + os.environ["PATH"],
                   TMPDIR="/tmp", TEMP="/tmp", TMP="/tmp")
        return subprocess.run(
            ["bash", *entry, "--input-dir", self.source, "--outdir", self.out,
             "--snp-sort-mem", "1M", *args],
            env=env, text=True, capture_output=True, timeout=60,
        )

    def restored(self):
        with (self.out / "logs/timings.tsv").open() as handle:
            return {row["task"] for row in csv.DictReader(handle, delimiter="\t")
                    if row["status"] == "восстановлено"}

    def test_resume_after_failure_and_input_changes(self):
        counts = self.shards / "counts.batch_1.tsv"
        original = counts.read_text()
        counts.unlink()
        put(self.platform / "general.tsv", "previous")
        failed = self.collect("--report-jobs", "1", "--benchmark", "--benchmark-interval", "1", cli=True)
        self.assertNotEqual(failed.returncode, 0)
        self.assertIn("snp.log", failed.stderr)
        self.assertIn("snp.log", (self.out / "logs/error.log").read_text())
        with (self.out / "logs/errors.tsv").open() as stream:
            errors = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(len(errors), 1)
        self.assertEqual(errors[0]["task"], "snp")
        attempt = self.out / "benchmark" / errors[0]["run"]
        self.assertIn("ошибка", (attempt / "summary.tsv").read_text())
        self.assertIn("Сборка отчётов", (attempt / "benchmark.html").read_text())
        self.assertIn("--resume", failed.stderr)
        self.assertEqual((self.platform / "general.tsv").read_text(), "previous")
        self.assertFalse((self.out / ".batch-reports-resume/snp.json").exists())
        put(counts, original)
        flags = ("--resume", "--report-jobs", "5")
        resumed = self.collect(*flags)
        self.assertEqual(resumed.returncode, 0, resumed.stderr)
        self.assertEqual(self.restored(), {"samples", "general", "fastp", "profiler"})
        self.assertRegex(resumed.stderr, r"Список для сайта .*образцов 1 восстановлено")
        self.assertRegex(resumed.stderr, r"Список для Excel .*образцов 2 восстановлено")
        self.assertIn("MEAN_COVERAGE", (self.platform / "general.tsv").read_text())
        self.assertEqual((self.platform / "general.tsv").read_text().count("\n"), 2)
        import openpyxl
        book = openpyxl.load_workbook(self.general / "FINAL_TABLE.xlsx")
        self.assertEqual([row[0] for row in list(book.active.values)[2:]], ["A", "B"])
        book.close()
        repeated = self.collect(*flags, "--benchmark", "--no-progress")
        self.assertEqual(repeated.returncode, 0, repeated.stderr)
        self.assertNotIn("идёт", repeated.stderr)
        self.assertEqual(self.restored(), set(reports.plan(False)))
        successful = [p for p in (self.out / "benchmark").iterdir() if p != attempt]
        self.assertEqual(len(successful), 1)
        with (successful[0] / "summary.tsv").open() as stream:
            summary = next(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(summary["restored"], "12")
        self.assertEqual(summary["status"], "завершено")
        self.assertTrue((attempt / "benchmark.html").is_file())
        # A same-size edit deep inside a sample folder must invalidate its consumers.
        put(self.source / "stats/samtools/flagstat/A/A.flagstat", "mapped (60.0%)\n")
        put(self.platform / "rd.tsv", "corrupted")
        changed = self.collect(*flags)
        self.assertEqual(changed.returncode, 0, changed.stderr)
        self.assertEqual(set(reports.plan(False)) - self.restored(), {"general", "final", "rd"})
        self.assertIn("60,00", (self.platform / "general.tsv").read_text())
        self.assertIn("Sample\tvalue", (self.platform / "rd.tsv").read_text())

    def test_resume_checks_dependencies_and_handles_broken_markers(self):
        flags = ("--report-jobs", "5", "--resume")
        first = self.collect(*flags)
        self.assertEqual(first.returncode, 0, first.stderr)
        self.assertEqual(self.restored(), set())
        cache = self.out / ".batch-reports-resume"
        put(cache / "tblg.json", "{broken")
        (cache / "fastp.0.data").unlink()
        second = self.collect(*flags, "--with-kraken")
        self.assertEqual(second.returncode, 0, second.stderr)
        self.assertEqual(set(reports.plan(True)) - self.restored(),
                         {"fastp", "tblg", "filter", "kraken", "final"})
        self.assertIn("восстановлено", second.stderr)
        third = self.collect(*flags)
        self.assertEqual(third.returncode, 0, third.stderr)
        self.assertEqual(set(reports.plan(False)) - self.restored(), {"final"})

    def test_publish(self):
        import openpyxl
        def source_snapshot():
            return {p.relative_to(self.source): p.read_bytes() for p in self.source.rglob("*") if p.is_file()}

        original_files = source_snapshot()
        self.assertFalse(self.out.exists())
        result = self.collect("--report-jobs", "3", "--general-threads", "2", "--with-kraken")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn(f"{self.out}/.tb-lite-work-", result.stdout)
        self.assertRegex(result.stdout, r"На сборку отчётов ушло \d{2,}:\d{2}:\d{2}\.$")
        self.assertFalse(list(self.out.glob(".tb-lite-work-*")))
        self.assertIn("100%", result.stderr)
        self.assertRegex(result.stderr, r"Список для сайта .*готово .*образцов 1")
        self.assertRegex(result.stderr, r"Список для Excel .*готово .*образцов 2")
        self.assertIn("Поиск bcftools · файлов 1 ·", (self.out / "logs/samples.log").read_text())
        self.assertIn("Поиск fastp · файлов 2 ·", (self.out / "logs/fastp.log").read_text())
        self.assertNotIn("\033", result.stderr)
        self.assertEqual(source_snapshot(), original_files)
        self.assertFalse((self.out / "benchmark").exists())
        self.assertFalse((self.out / "Reports").exists())
        self.assertTrue((self.out / "logs/timings.tsv").is_file())
        for name in ("general.tsv", "tbmix.total.tsv", "filter.tbmix.tsv", "tblg.total.tsv"):
            with (self.platform / name).open() as fh:
                self.assertEqual([r[0] for r in list(csv.reader(fh, delimiter="\t"))[1:]], ["A"])
        self.assertIn("1,23", (self.platform / "general.tsv").read_text())
        self.assertIn("A\t0000\t0123\t\t\tX", (self.platform / "spotyping.full.tsv").read_text())
        self.assertEqual((self.platform / "rd.tsv").read_text(), "Sample\tvalue\nA\t0\nA\t1\n")
        self.assertIn("runs_selected\t1", (self.platform / "is6110/import_stats.tsv").read_text())
        self.assertIn(str(self.platform / "snp"), (self.platform / "snp/import_snp.sql").read_text())
        wb = openpyxl.load_workbook(self.general / "FINAL_TABLE.xlsx")
        rows = list(wb.active.values)
        self.assertEqual([r[0] for r in rows[2:]], ["A", "B"])
        self.assertIn("0123", rows[2])
        self.assertIn("dummy (1.00)", rows[2])
        wb.close()
        for path, flags in ((self.platform / "drug_resist.xlsx", ["--flat-header"]),
                            (self.platform / "drug_resist_and_uncertain.xlsx",
                             ["--flat-header", "--include-other-uncertain"]),
                            (self.general / "drug_resist.xlsx", ["--include-other-uncertain"])):
            original = self.root / "reference.xlsx"
            subprocess.run([sys.executable, self.root / "bin/profiler_parser.py",
                            "-i", self.source / "tb-profiler/drug-resist", "-g", self.root / "assets/h37rv.gbk",
                            "-j", "1", "--no-progress", *flags, "-o", original], check=True, capture_output=True)
            actual = openpyxl.load_workbook(path).active
            expected = openpyxl.load_workbook(original).active
            self.assertEqual(list(actual.values), list(expected.values))
            self.assertEqual(actual.merged_cells, expected.merged_cells)
            self.assertEqual(actual.freeze_panes, expected.freeze_panes)
            self.assertEqual(actual.auto_filter.ref, expected.auto_filter.ref)
            actual.parent.close()
            expected.parent.close()

    def test_platform_dr_type_alias_preserves_general_report(self):
        import openpyxl
        from profiler_parser import write_batch_workbooks

        labels = ["Susceptible", "Sensitive", "Other"]
        paths = []
        for i, label in enumerate(labels):
            path = self.root / f"S{i}.results.json"
            put(path, json.dumps({"drtype": label}))
            paths.append(path)
        general = self.out / "general"
        for directory in (self.platform, general):
            directory.mkdir(parents=True, exist_ok=True)
        write_batch_workbooks(paths, self.root / "assets/h37rv.gbk", 1, self.platform, general)
        for directory, name, first, expected in (
            (self.platform, "drug_resist.xlsx", 2, ["Sensitive", "Sensitive", "Other"]),
            (self.platform, "drug_resist_and_uncertain.xlsx", 2, ["Sensitive", "Sensitive", "Other"]),
            (general, "drug_resist.xlsx", 3, labels),
        ):
            book = openpyxl.load_workbook(directory / name, read_only=True)
            try:
                self.assertEqual([row[2] for row in book.active.iter_rows(min_row=first, values_only=True)], expected)
            finally:
                book.close()

    def snapshot(self):
        import openpyxl
        data = {}
        for path in self.out.rglob("*"):
            if not path.is_file() or not (self.general in path.parents or self.platform in path.parents):
                continue
            if path.suffix == ".xlsx":
                workbook = openpyxl.load_workbook(path)
                content = list(workbook.active.values)
                workbook.close()
            elif path.suffix == ".gz":
                content = gzip.decompress(path.read_bytes())
            else:
                content = path.read_bytes()
            data[path.relative_to(self.out)] = content
        return data

    def test_registry_matches_scan_without_unpublished_files(self):
        flags = ("--with-kraken", "--report-jobs", "5")
        published = [str(p.relative_to(self.source)) for p in self.source.rglob("*") if p.is_file()]
        first = self.collect(*flags)
        self.assertEqual(first.returncode, 0, first.stderr)
        reference = self.snapshot()
        self.assertEqual(len(reference), 28)
        run = report_registry.begin(self.source)
        pending = self.collect(*flags)
        self.assertNotEqual(pending.returncode, 0)
        self.assertIn("не завершён", pending.stderr)
        self.assertEqual(self.snapshot(), reference)
        report_registry.seal(run, published)
        # None of these old files were published during the current run.
        put(self.source / "fastp/Z/Z.fastp.json", "{}")
        put(self.source / "is6110/older/Z__REF_table.txt", "header\n")
        put(self.shards / "samples.stale.txt", "Z\n")
        put(self.source / "stats/bcftools/Z.bcftools_stats.txt", "old")
        second = self.collect(*flags, "--resume", cli=True)
        self.assertEqual(second.returncode, 0, second.stderr)
        self.assertIn("без поиска по каталогам", second.stdout)
        self.assertIn("отчёты опубликованы", (self.out / reports.STATUS_FILE).read_text())
        self.assertEqual(self.restored(), set())
        self.assertEqual(self.snapshot(), reference)
        for key in ("fastp", "general", "is6110", "snp", "profiler"):
            self.assertIn("обходов папок 0", (self.out / f"logs/{key}.log").read_text())
        repeated = self.collect(*flags, "--resume", "--report-layout", "registry")
        self.assertEqual(repeated.returncode, 0, repeated.stderr)
        self.assertEqual(self.restored(), set(reports.plan(True)))
        (run / "fastp.list").write_text("")
        invalid = self.collect(*flags, "--resume")
        self.assertNotEqual(invalid.returncode, 0)
        self.assertIn("целостность", invalid.stderr)
        self.assertEqual(self.snapshot(), reference)

    def test_serial_and_parallel_agree(self):
        serial = self.collect("--report-tmpdir", self.root,
                              "--report-jobs", "1", "--report-threads", "1", "--general-threads", "1",
                              "--profiler-jobs", "1", "--snp-threads", "1")
        self.assertEqual(serial.returncode, 0, serial.stderr)
        self.assertIn(f"{self.root}/.tb-lite-work-", serial.stdout)
        self.assertFalse(list(self.root.glob(".tb-lite-work-*")))
        reference = self.snapshot()
        self.assertEqual(len(reference), 28)
        parallel = self.collect("--report-jobs", "4", "--report-threads", "2",
                                "--report-layout", "standard", "--scan-threads", "3")
        self.assertEqual(parallel.returncode, 0, parallel.stderr)
        self.assertEqual(self.snapshot(), reference)
        self.assertIn("обходов подпапок 0", (self.out / "logs/fastp.log").read_text())
        self.assertIn("обходов подпапок 0", (self.out / "logs/general.log").read_text())
        cached = self.collect("--report-jobs", "4", "--report-layout", "standard")
        self.assertEqual(cached.returncode, 0, cached.stderr)
        self.assertEqual(self.snapshot(), reference)
        self.assertIn("индекс использован", (self.out / "logs/fastp.log").read_text())
        with (self.out / "logs/timings.tsv").open() as fh:
            times = list(csv.DictReader(fh, delimiter="\t"))
        self.assertEqual({row["task"] for row in times}, set(reports.plan(False)))
        self.assertTrue(all(row["status"] == "готово" for row in times))
        # Changing from indexed directory names to a full scan invalidates old checkpoints.
        scanned = self.collect("--resume", "--report-jobs", "5")
        self.assertEqual(scanned.returncode, 0, scanned.stderr)
        self.assertEqual(self.restored(), set())
        self.assertEqual(self.snapshot(), reference)

    def test_batch_destination(self):
        self.out = self.source / "Reports"
        logs = self.source / "batch_reports/logs"
        put(self.out / "general/keep.txt", "keep")
        result = self.collect("--log-dir", logs)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue((logs / "timings.tsv").is_file())
        self.assertFalse((self.out / "logs").exists())
        self.assertFalse((self.out / "Reports").exists())
        self.assertEqual((self.out / "general/keep.txt").read_text(), "keep")
        self.assertIn("MEAN_COVERAGE", (self.out / "tb-platform/general.tsv").read_text())

    def test_incomplete_shards_preserve_old_reports(self):
        put(self.platform / "general.tsv", "previous")
        (self.shards / "counts.batch_1.tsv").unlink()
        result = self.collect("--report-jobs", "3")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("snp.log", result.stderr)
        self.assertNotIn("На сборку отчётов ушло", result.stdout)
        self.assertEqual((self.platform / "general.tsv").read_text(), "previous")
        self.assertFalse((self.platform / "snp").exists())
        self.assertFalse(list(self.out.glob(".reports-*")))
        self.assertFalse(list(self.out.glob(".tb-lite-work-*")))
