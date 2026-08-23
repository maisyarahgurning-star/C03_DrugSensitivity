"""End-to-end regression tests for the C03 DrugSensitivity pipeline."""

import csv
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


PROJECT_DIR = Path(__file__).resolve().parents[1]
PIPELINE_PATH = PROJECT_DIR / "src" / "run_pipeline.py"
INPUT_PATH = PROJECT_DIR / "data" / "raw" / "drug_sensitivity_example.csv"

RANKED_PATH = PROJECT_DIR / "data" / "processed" / "drug_sensitivity_ranked.csv"
CELLLINE_SUMMARY_PATH = PROJECT_DIR / "results" / "cellline_sensitivity_summary.csv"
SELECTIVITY_PATH = PROJECT_DIR / "results" / "compound_selectivity_summary.csv"
MATRIX_PATH = PROJECT_DIR / "results" / "ic50_matrix.csv"
HEATMAP_PNG = PROJECT_DIR / "figures" / "drug_sensitivity_heatmap.png"
HEATMAP_PDF = PROJECT_DIR / "figures" / "drug_sensitivity_heatmap.pdf"
SELECTIVITY_PNG = PROJECT_DIR / "figures" / "compound_selectivity.png"
SELECTIVITY_PDF = PROJECT_DIR / "figures" / "compound_selectivity.pdf"

CORE_OUTPUTS = [
    RANKED_PATH,
    CELLLINE_SUMMARY_PATH,
    SELECTIVITY_PATH,
    MATRIX_PATH,
    HEATMAP_PNG,
    HEATMAP_PDF,
    SELECTIVITY_PNG,
    SELECTIVITY_PDF,
]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_dict_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


class DrugSensitivityPipelineTest(unittest.TestCase):
    """Run the public pipeline CLI and validate its persisted results."""

    @classmethod
    def setUpClass(cls) -> None:
        if not INPUT_PATH.is_file():
            raise FileNotFoundError(f"Formal teaching input is missing: {INPUT_PATH}")
        cls.input_hash_before = sha256(INPUT_PATH)

    @classmethod
    def tearDownClass(cls) -> None:
        if sha256(INPUT_PATH) != cls.input_hash_before:
            raise AssertionError("Formal teaching CSV was modified by pipeline tests.")

    def run_pipeline(self, *arguments: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [sys.executable, str(PIPELINE_PATH), *arguments],
            cwd=PROJECT_DIR,
            text=True,
            capture_output=True,
            check=False,
        )

    def assert_core_results(self) -> None:
        for path in CORE_OUTPUTS:
            self.assertTrue(path.is_file(), f"Missing output: {path}")
            self.assertGreater(path.stat().st_size, 0, f"Empty output: {path}")

        ranked = read_dict_rows(RANKED_PATH)
        self.assertEqual(len(ranked), 24)
        self.assertEqual(len({row["Compound"] for row in ranked}), 6)
        self.assertEqual(len({row["CellLine"] for row in ranked}), 4)

        ranks_by_cell_line: dict[str, list[int]] = {}
        for row in ranked:
            ranks_by_cell_line.setdefault(row["CellLine"], []).append(
                int(row["SensitivityRank"])
            )
        self.assertEqual(len(ranks_by_cell_line), 4)
        for cell_line, ranks in ranks_by_cell_line.items():
            self.assertEqual(
                sorted(ranks), list(range(1, 7)), f"Invalid ranks for {cell_line}"
            )

        with MATRIX_PATH.open(newline="", encoding="utf-8") as handle:
            matrix_rows = list(csv.reader(handle))
        self.assertEqual(len(matrix_rows) - 1, 6)
        self.assertEqual(len(matrix_rows[0]) - 1, 4)
        self.assertTrue(all(len(row) - 1 == 4 for row in matrix_rows[1:]))

        selectivity = read_dict_rows(SELECTIVITY_PATH)
        self.assertEqual(len(selectivity), 6)
        self.assertEqual(
            sorted(int(row["SelectivityRank"]) for row in selectivity),
            list(range(1, 7)),
        )
        top = min(selectivity, key=lambda row: int(row["SelectivityRank"]))
        self.assertEqual(top["Compound"], "RSL3")
        self.assertEqual(top["MostSensitiveCellLine"], "MDA-MB-468")
        self.assertAlmostEqual(float(top["SelectivityFold"]), 143.33, delta=0.01)

    def test_01_default_run_succeeds(self) -> None:
        completed = self.run_pipeline()
        self.assertEqual(completed.returncode, 0, completed.stdout + completed.stderr)
        self.assertIn("C03 DrugSensitivity Pipeline Completed", completed.stdout)
        self.assert_core_results()

    def test_02_explicit_input_run_succeeds(self) -> None:
        completed = self.run_pipeline(
            "--input", "data/raw/drug_sensitivity_example.csv"
        )
        self.assertEqual(completed.returncode, 0, completed.stdout + completed.stderr)
        self.assertIn("Top selective compound       RSL3", completed.stdout)
        self.assert_core_results()

    def test_03_missing_required_columns_are_rejected(self) -> None:
        with tempfile.TemporaryDirectory(prefix="c03_pipeline_test_") as temp_dir:
            invalid_path = Path(temp_dir) / "missing_columns.csv"
            with invalid_path.open("w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle)
                writer.writerow(["Compound", "CellLine", "IC50_uM"])
                writer.writerow(["RSL3", "MDA-MB-468", "0.012"])
            completed = self.run_pipeline("--input", str(invalid_path))

        combined = completed.stdout + completed.stderr
        self.assertNotEqual(completed.returncode, 0)
        self.assertIn("Input CSV is missing required columns", combined)
        self.assertIn("FitStatus", combined)
        self.assertIn("Target", combined)
        self.assertNotIn("Traceback (most recent call last)", combined)

    def test_04_formal_teaching_csv_is_unchanged(self) -> None:
        self.assertEqual(sha256(INPUT_PATH), self.input_hash_before)


if __name__ == "__main__":
    unittest.main(verbosity=2)
