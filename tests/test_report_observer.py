"""Offline checks for the report display, log and benchmark. No pipeline launches."""
import csv
import io
import json
import os
import sys
import tempfile
import unittest
from contextlib import redirect_stdout, redirect_stderr
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
import batch_reports as reports
import report_observer as audit


def rows(path):
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class ReportObserverTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(dir=Path.home())
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.logs = self.root / "my logs"
        self.logs.mkdir()
        self.display = reports.Display(io.StringIO(), enabled=False)

    def test_disabled_has_no_sampler_or_benchmark_files(self):
        with patch.object(audit, "_usage", side_effect=AssertionError), \
                patch.object(audit, "_tree_usage", side_effect=AssertionError):
            observer = audit.ReportObserver(self.root, self.logs)
            with observer.track(self.display):
                observer.sample({})
        self.assertFalse((self.root / "benchmark").exists())
        self.assertFalse(list(self.logs.iterdir()))

    def test_per_run_telemetry_and_resume(self):
        clock = [50.0]
        with patch.object(audit.time, "monotonic", side_effect=lambda: clock[0]), \
                patch.object(audit, "_usage", return_value=(2, 0, 0)), \
                patch.object(audit, "_tree_usage", return_value=(1024, 0.1)) as tree, \
                redirect_stdout(io.StringIO()):
            for resumed in (False, True):
                clock[0] = 50
                observer = audit.ReportObserver(self.root, self.logs, benchmark=True, interval=4, resume=resumed)
                task = reports.Task("Demo", state="идёт", started=51)
                self.display.tasks = {"demo": task}
                with observer.track(self.display):
                    for now in (51, 52, 53, 54, 55):
                        clock[0] = now
                        observer.sample(self.display.tasks)
                    task.state, task.finished = "готово", 57
                    task.exit_code, task.restored = 0, resumed
                    clock[0] = 58
                directory = self.root / "benchmark" / observer.run
                summary = rows(directory / "summary.tsv")[0]
                self.assertEqual(summary["restored"], str(int(resumed)))
                self.assertEqual(summary["peak_rss_bytes"], "1024")
                self.assertEqual(summary["wall_s"], "8")
                self.assertEqual(summary["peak_active"], "1")
                timeline = rows(directory / "tasks.tsv")[0]
                self.assertEqual(float(timeline["duration_s"]), 6)
                self.assertEqual(timeline["status"], "восстановлено" if resumed else "готово")
                samples = rows(directory / "resources.tsv")
                self.assertEqual([float(r["seconds"]) for r in samples], [1, 5, 8])
                self.assertTrue((directory / "benchmark.html").is_file())
            self.assertEqual(tree.call_count, 6)
            self.assertEqual(len(list((self.root / "benchmark").iterdir())), 2)

    def test_no_proc_and_short_interval_peaks(self):
        root = self.root / "meter"
        root.mkdir()
        meter = audit.Benchmark(root, 1, False)
        with patch.object(audit, "_tree_usage", side_effect=PermissionError):
            meter.finish({}, "прервано")
        self.assertEqual(rows(root / "resources.tsv")[0]["rss_bytes"], "NA")
        self.assertEqual(rows(root / "summary.tsv")[0]["peak_cores"], "NA")
        for i in range(5000):
            meter._chart_point([i, 1, i if i == 1021 else 0, None], i == 4999)
        self.assertLessEqual(len(meter.points), 1024)
        self.assertEqual(max(p[2] for p in meter.points), 1021)
        self.assertEqual(meter.points[-1][0], 4999)

    def test_tree_scoped_to_root_and_its_children(self):
        def process(pid, children, pages):
            base = self.root / str(pid)
            task = base / "task" / str(pid)
            task.mkdir(parents=True)
            (task / "children").write_text(children)
            fields = ["0"] * 22
            fields[11:15] = ["1", "3", "7", "9"]
            fields[21] = str(pages)
            (base / "stat").write_text(f"{pid} (a process ) name) " + " ".join(fields))
        process(1, "2 3 2 4", 1)
        process(2, "3", 2)
        process(3, "", 3)
        process(70, "", 1000)
        rss, cpu = audit._tree_usage(1, self.root)
        self.assertEqual(rss, 6 * os.sysconf("SC_PAGE_SIZE"))
        self.assertAlmostEqual(cpu, 40 / os.sysconf("SC_CLK_TCK"))

    def test_failure_logs_are_append_only_and_survive_interrupts(self):
        task = reports.Task("Demo", state="ошибка", exit_code=17, elapsed=4)
        self.display.tasks = {"demo": task}
        for n in (1, 2):
            observer = audit.ReportObserver(self.root, self.logs)
            with self.assertRaises(RuntimeError), observer.track(self.display):
                raise RuntimeError(f"attempt {n}\n=message\t{n}")
        with self.assertRaises(KeyboardInterrupt), observer.track(self.display):
            raise KeyboardInterrupt
        records = rows(self.logs / "errors.tsv")
        self.assertEqual(len(records), 2)
        self.assertEqual(records[0]["exit_code"], "17")
        self.assertEqual(records[1]["reason"], "'=message 2")
        self.assertNotEqual(records[0]["run"], records[1]["run"])
        log = (self.logs / "error.log").read_text()
        self.assertIn("attempt 1", log)
        self.assertIn("attempt 2", log)

    def test_diagnostics_cannot_follow_symlinks_or_hide_failure(self):
        other = self.root / "other"
        other.write_text("unchanged")
        (self.logs / "error.log").symlink_to(other)
        (self.root / "benchmark").symlink_to(self.logs)
        with redirect_stderr(io.StringIO()) as stderr:
            observer = audit.ReportObserver(self.root, self.logs, benchmark=True)
            with self.assertRaisesRegex(RuntimeError, "original"), observer.track(self.display):
                raise RuntimeError("original")
        self.assertIn("диагностику", stderr.getvalue())
        self.assertEqual(other.read_text(), "unchanged")
        self.assertEqual(len(list(self.logs.iterdir())), 1)

    def test_html_contains_only_inert_payload(self):
        label = "Название </script><script>window.injected=true</script>"
        page = audit.render_dashboard({"run": "demo"}, [{"label": label}], [], 1)
        self.assertNotIn(label, page)
        payload = page.split('id="data">', 1)[1].split("</script>", 1)[0]
        self.assertEqual(json.loads(payload)["tasks"][0]["label"], label)
        self.assertNotIn("<script src=", page)
        self.assertNotIn("fetch(", page)

    def test_watch_read_only_end_and_timeout(self):
        path = self.root / reports.STATUS_FILE
        path.write_text("TB-Lite · сборка · ещё идёт\n")
        with redirect_stdout(io.StringIO()) as stdout, \
                patch.object(reports.time, "sleep", side_effect=lambda _: path.write_text(
                    "TB-Lite · отчёты опубликованы · готово\n")):
            self.assertEqual(reports.show_status(self.root, watch=True), 0)
        self.assertIn("ещё идёт", stdout.getvalue())
        self.assertIn("готово", stdout.getvalue())
        path.write_text("TB-Lite · остановлено · ошибка\n")
        with redirect_stdout(io.StringIO()):
            self.assertEqual(reports.show_status(self.root, watch=True), 1)
            self.assertEqual(reports.show_status(self.root), 0)
        path.write_text("TB-Lite · сборка · нет обновлений\n")
        with redirect_stdout(io.StringIO()), patch.object(reports.time, "sleep"), \
                patch.object(reports.time, "monotonic", side_effect=[0, 0, 95]):
            with self.assertRaisesRegex(RuntimeError, "не обновлялся"):
                reports.show_status(self.root, watch=True)
        self.assertEqual(list(self.root.iterdir()).count(path), 1)

    def test_progress_controls_and_interval_validation(self):
        for args in (["--watch"], ["--benchmark-interval", "0"], ["--progress", "x"]):
            with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                reports.parse_args(["--check", *args])
        stream = io.StringIO()
        stream.isatty = lambda: True
        tasks = reports.plan(False)
        with patch.dict(os.environ, TERM="xterm", LINES="8", COLUMNS="110"):
            reports.Display(stream, color=False).show(tasks)
        self.assertIn("готово 0/12", stream.getvalue())
        self.assertNotIn("general.tsv", stream.getvalue())
        self.assertNotIn("\033[90m", stream.getvalue())
        with self.display.monitor(self.root):
            self.display.show(tasks)
        self.assertEqual(self.display.stream.getvalue(), "")
        self.assertIn("general.tsv", (self.root / reports.STATUS_FILE).read_text())
