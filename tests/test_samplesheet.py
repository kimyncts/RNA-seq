import csv
import unittest

from collections import Counter
from pathlib import Path


class SampleSheetTest(unittest.TestCase):

    @classmethod
    def setUpClass(cls):

        cls.path = (
            Path(__file__).resolve().parents[1]
            / "assets"
            / "samplesheet.csv"
        )

        with cls.path.open(newline="") as handle:

            reader = csv.DictReader(handle)

            cls.columns = reader.fieldnames
            cls.rows = list(reader)

    # 1. Required columns -------------------------------------

    def test_required_columns(self):

        expected = {
            "sample",
            "fastq_1",
            "fastq_2",
            "condition",
            "pH",
            "CO2_percent",
        }

        self.assertEqual(set(self.columns), expected)

    # 2. Number of samples ------------------------------------

    def test_sample_count(self):

        self.assertEqual(len(self.rows), 9)

    # 3. Unique sample identifiers ----------------------------

    def test_unique_sample_ids(self):

        sample_ids = [
            row["sample"]
            for row in self.rows
        ]

        self.assertEqual(len(set(sample_ids)), 9)

    # 4. Experimental groups ----------------------------------

    def test_condition_distribution(self):

        observed = Counter(
            row["condition"]
            for row in self.rows
        )

        expected = {
            "control": 3,
            "high_co2": 3,
            "low_ph": 3,
        }

        self.assertEqual(observed, expected)

    # 5. Sample identity and condition ------------------------

    def test_sample_condition_mapping(self):

        expected = {
            "SRR9336468": "control",
            "SRR9336469": "control",
            "SRR9336470": "control",
            "SRR9336471": "high_co2",
            "SRR9336472": "high_co2",
            "SRR9336473": "high_co2",
            "SRR9336474": "low_ph",
            "SRR9336475": "low_ph",
            "SRR9336476": "low_ph",
        }

        observed = {
            row["sample"]: row["condition"]
            for row in self.rows
        }

        self.assertEqual(observed, expected)

    # 6. Experimental conditions -----------------------------

    def test_experimental_conditions(self):

        expected = {
            "control": (5.0, 0.04),
            "high_co2": (5.0, 50.0),
            "low_ph": (3.0, 0.04),
        }

        for row in self.rows:

            with self.subTest(sample=row["sample"]):

                observed = (
                    float(row["pH"]),
                    float(row["CO2_percent"]),
                )

                self.assertEqual(
                    observed,
                    expected[row["condition"]],
                )

    # 7. Paired-end FASTQ naming ------------------------------

    def test_paired_end_filenames(self):

        for row in self.rows:

            sample = row["sample"]

            with self.subTest(sample=sample):

                self.assertEqual(
                    row["fastq_1"],
                    f"1M_{sample}_1.fastq.gz",
                )

                self.assertEqual(
                    row["fastq_2"],
                    f"1M_{sample}_2.fastq.gz",
                )

    # 8. Unique FASTQ files -----------------------------------

    def test_unique_fastq_files(self):

        fastq_files = []

        for row in self.rows:

            fastq_files.extend([
                row["fastq_1"],
                row["fastq_2"],
            ])

        self.assertEqual(len(fastq_files), 18)
        self.assertEqual(len(set(fastq_files)), 18)

    # 9. Missing metadata -------------------------------------

    def test_no_missing_metadata(self):

        for row in self.rows:

            for column in self.columns:

                with self.subTest(
                    sample=row["sample"],
                    column=column,
                ):

                    self.assertTrue(
                        row[column] is not None
                        and row[column].strip()
                    )


if __name__ == "__main__":

    unittest.main()