from pathlib import Path
import sys


# 1. Configuration

MANUAL = Path("results")
NEXTFLOW = Path("results_nextflow")

SAMPLES = [
    f"SRR933{i}"
    for i in range(6468, 6477)
]


# 2. Read STAR statistics

def read_star_log(path):

    metrics = {}

    with path.open() as handle:

        for line in handle:

            if "|" not in line:
                continue

            key, value = line.split("|", 1)

            key = key.strip()
            value = value.strip()

            # Execution-dependent metrics
            if key.startswith("Started"):
                continue

            if key.startswith("Finished"):
                continue

            if key.startswith("Mapping speed"):
                continue

            metrics[key] = value

    return metrics


# 3. Compare STAR statistics

def compare_star(sample):

    filename = f"{sample}_Log.final.out"

    manual = read_star_log(
        MANUAL / "alignment/star" / sample / filename
    )

    automated = read_star_log(
        NEXTFLOW / "alignment/star" / sample / filename
    )

    differences = []

    for key in sorted(manual.keys() | automated.keys()):

        if manual.get(key) != automated.get(key):

            differences.append(
                (
                    key,
                    manual.get(key),
                    automated.get(key)
                )
            )

    return differences


# 4. Compare splice junctions

def compare_junctions(sample):

    filename = f"{sample}_SJ.out.tab"

    manual = (
        MANUAL / "alignment/star" / sample / filename
    )

    automated = (
        NEXTFLOW / "alignment/star" / sample / filename
    )

    return (
        sorted(manual.read_text().splitlines())
        ==
        sorted(automated.read_text().splitlines())
    )


# 5. Compare SAMtools reports

def compare_samtools(sample, report):

    filename = f"{sample}_{report}.txt"

    manual = (
        MANUAL / "qc/alignment/samtools"
        / sample / filename
    )

    automated = (
        NEXTFLOW / "qc/alignment/samtools"
        / sample / filename
    )

    return manual.read_text() == automated.read_text()


# 6. Run validation

def main():

    passed = 0
    failed = 0

    for sample in SAMPLES:

        print(f"\n=== {sample} ===")

        differences = compare_star(sample)

        checks = {
            "STAR metrics": not differences,
            "Splice junctions": compare_junctions(sample),
            "SAMtools flagstat": compare_samtools(
                sample, "flagstat"
            ),
            "SAMtools idxstats": compare_samtools(
                sample, "idxstats"
            ),
        }

        for name, result in checks.items():

            status = "PASS" if result else "FAIL"

            print(f"{name}: {status}")

            if result:
                passed += 1
            else:
                failed += 1

        for key, manual, automated in differences:

            print(
                f"  {key}: "
                f"manual={manual}, "
                f"nextflow={automated}"
            )

    print("\n=== VALIDATION SUMMARY ===")

    print(f"Passed: {passed}")
    print(f"Failed: {failed}")
    print(f"Total: {passed + failed}")

    if failed:

        print("VALIDATION FAILED")
        sys.exit(1)

    print("VALIDATION PASSED")


if __name__ == "__main__":
    main()