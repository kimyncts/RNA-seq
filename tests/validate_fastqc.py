from pathlib import Path
from zipfile import ZipFile

# 1. Input directories

manual_dir = Path("results/qc/raw/fastqc")
nextflow_dir = Path("results_nextflow/qc/raw/fastqc")

manual_files = sorted(manual_dir.glob("*_fastqc.zip"))
nextflow_files = sorted(nextflow_dir.glob("*_fastqc.zip"))

# 2. Validate report completeness

assert len(manual_files) == 18, "Expected 18 manual reports"
assert len(nextflow_files) == 18, "Expected 18 Nextflow reports"

assert {p.name for p in manual_files} == {
    p.name for p in nextflow_files
}, "Report filenames differ"

# 3. Extract report content

def extract_content(archive, filename):
    with ZipFile(archive) as z:
        matches = [
            name for name in z.namelist()
            if name.endswith("/" + filename)
        ]

        assert len(matches) == 1

        return z.read(matches[0])

# 4. Compare manual and automated reports

passed = 0

for manual in manual_files:

    automated = nextflow_dir / manual.name

    data_equal = (
        extract_content(manual, "fastqc_data.txt")
        == extract_content(automated, "fastqc_data.txt")
    )

    summary_equal = (
        extract_content(manual, "summary.txt")
        == extract_content(automated, "summary.txt")
    )

    valid = data_equal and summary_equal
    passed += int(valid)

    status = "PASS" if valid else "FAIL"

    print(
        f"{manual.name}: "
        f"data={data_equal}, "
        f"summary={summary_equal}, "
        f"status={status}"
    )

# 5. Global validation

print(f"\nValidated reports: {passed}/18")

assert passed == 18, "FastQC comparison failed"

print("GLOBAL VALIDATION: PASS")