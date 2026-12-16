"""Synthetic Excel checks: cohort membership must not change DR cell types."""
import importlib.util
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
HAS_EXCEL = all(importlib.util.find_spec(name) for name in ("pandas", "openpyxl", "xlsxwriter"))


@unittest.skipUnless(HAS_EXCEL, "requires the report Python environment")
class FinalTableTypes(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix="tblite-final-types-")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)

    def source(self, rows):
        import openpyxl

        path = self.root / "drug_resist.xlsx"
        book = openpyxl.Workbook()
        sheet = book.active
        sheet.title = "TB-Summary"
        sheet.merge_cells("A1:A2")
        sheet["A1"] = "Sample"
        sheet.merge_cells("B1:C1")
        sheet["B1"] = "Drug"
        sheet["B2"], sheet["C2"] = "Pos", "Freq"
        for row in rows:
            sheet.append(row)
        book.save(path)
        book.close()
        return path

    def build(self, rows):
        import openpyxl

        self.source(rows)
        (self.root / "metrics.tsv").write_text(
            "ID\tMEAN_COVERAGE\tSpol8\n"
            "A\t37.45\t0000123\nB\t22.1\t0000456\nC\t5.0\t0000000\n"
        )
        result = subprocess.run(
            [sys.executable, str(ROOT / "bin/build_final_table.py"),
             "--base-table", "metrics.tsv", "--dr", "drug_resist.xlsx",
             "--join", "left", "--str-cols", "Spol8", "-o", "FINAL_TABLE.xlsx"],
            cwd=self.root, capture_output=True, text=True, timeout=30,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        book = openpyxl.load_workbook(self.root / "FINAL_TABLE.xlsx", read_only=True)
        try:
            sheet = book["Data"]
            headers = [cell.value for cell in sheet[2]]
            return {
                row[0].value: {header: (cell.value, cell.data_type)
                               for header, cell in zip(headers, row)}
                for row in sheet.iter_rows(min_row=3)
            }
        finally:
            book.close()

    def test_dr_strings_do_not_depend_on_other_samples(self):
        for scenario, other in (
            ("single", ["B", "779615", "1.00"]),
            ("multiple", ["B", "779615;4139639", "1.00;0.99"]),
            ("blank", ["B", None, None]),
        ):
            with self.subTest(scenario=scenario):
                rows = self.build([["A", "4139639", "1.00"], other])
                self.assertEqual(rows["A"]["Pos"], ("4139639", "s"))
                self.assertEqual(rows["A"]["Freq"], ("1.00", "s"))
                self.assertEqual(rows["A"]["MEAN_COVERAGE"], (37.45, "n"))
                self.assertEqual(rows["A"]["Spol8"], ("0000123", "s"))
                if scenario != "blank":
                    self.assertEqual(rows["B"]["Pos"], (other[1], "s"))
                    self.assertEqual(rows["B"]["Freq"], (other[2], "s"))
                else:
                    self.assertIsNone(rows["B"]["Pos"][0])
                    self.assertIsNone(rows["B"]["Freq"][0])
                # Samples rejected before genotyping remain in the final report.
                self.assertEqual(rows["C"]["MEAN_COVERAGE"], (5, "n"))
                self.assertIsNone(rows["C"]["Pos"][0])
                self.assertIsNone(rows["C"]["Freq"][0])

    def test_existing_numeric_dr_cells_stay_numeric(self):
        rows = self.build([["A", 4139639, 1.0], ["B", "779615;4139639", "1.00;0.99"]])
        self.assertEqual(rows["A"]["Pos"], (4139639, "n"))
        self.assertEqual(rows["A"]["Freq"], (1, "n"))
        self.assertEqual(rows["B"]["Pos"], ("779615;4139639", "s"))
        self.assertEqual(rows["B"]["Freq"], ("1.00;0.99", "s"))


if __name__ == "__main__":
    unittest.main()
