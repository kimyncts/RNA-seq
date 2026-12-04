from pathlib import Path

# 1. Input directories

manual_dir = Path(
    "results/qc/raw/multiqc/multiqc_report_data"
)

nextflow_dir = Path(
    "results_nextflow/qc/raw/multiqc/multiqc_report_data"
)

# 2. Select scientific output tables

files = sorted(manual_dir.glob("fastqc*.txt"))

files += [
    manual_dir / "multiqc_fastqc.txt",
    manual_dir / "multiqc_general_stats.txt",
]

assert files, "No MultiQC tables found"

# 3. Compare tables independently of row order

passed = 0

for manual in files:

    automated = nextflow_dir / manual.name

    assert automated.is_file(), (
        f"Missing file: {automated}"
    )

    manual_lines = sorted(
        manual.read_text().splitlines()
    )

    automated_lines = sorted(
        automated.read_text().splitlines()
    )

    valid = manual_lines == automated_lines

    passed += int(valid)

    status = "PASS" if valid else "FAIL"

    print(f"{manual.name}: {status}")

# 4. Global validation

print(f"\nValidated tables: {passed}/{len(files)}")

assert passed == len(files), (
    "MultiQC comparison failed"
)

print("GLOBAL VALIDATION: PASS")