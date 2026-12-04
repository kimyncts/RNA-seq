from pathlib import Path
import csv
import sys


# 1. Configuration

MANUAL = Path("results/quantification/featurecounts")

NEXTFLOW = Path(
    "results_nextflow/quantification/featurecounts"
)

SAMPLES = [
    f"SRR933{i}"
    for i in range(6468, 6477)
]


# 2. Read featureCounts output

def read_table(path):

    with path.open() as handle:

        rows = list(
            csv.reader(
                (
                    line for line in handle
                    if not line.startswith("#")
                ),
                delimiter="\t"
            )
        )

    if not rows:
        raise ValueError(f"Empty file: {path}")

    header = rows[0]

    # Remove execution-dependent BAM paths

    header = [
        Path(column).name.replace(
            "_Aligned.sortedByCoord.out.bam", ""
        )
        for column in header
    ]

    return header, rows[1:]


# 3. Import manual and automated results

manual_header, manual_counts = read_table(
    MANUAL / "gene_counts.txt"
)

nf_header, nf_counts = read_table(
    NEXTFLOW / "gene_counts.txt"
)

manual_summary_header, manual_summary = read_table(
    MANUAL / "gene_counts.txt.summary"
)

nf_summary_header, nf_summary = read_table(
    NEXTFLOW / "gene_counts.txt.summary"
)


# 4. Validate matrix structure

valid_dimensions = (
    len(nf_counts) == 7127
    and len(nf_header) == 15
    and all(len(row) == 15 for row in nf_counts)
)

unique_genes = (
    len({row[0] for row in nf_counts})
    == len(nf_counts)
)

valid_counts = all(
    value.isdigit()
    for row in nf_counts
    for value in row[6:]
)


# 5. Validate library sizes

library_sizes = [
    sum(int(row[i]) for row in nf_counts)
    for i in range(6, 15)
]

assigned_rows = [
    row for row in nf_summary
    if row[0] == "Assigned"
]

assigned = (
    [int(value) for value in assigned_rows[0][1:]]
    if len(assigned_rows) == 1
    else []
)


# 6. Validation checks

checks = {

    "Matrix dimensions":
        valid_dimensions,

    "Unique gene identifiers":
        unique_genes,

    "Sample order":
        nf_header[6:] == SAMPLES,

    "Non-negative integer counts":
        valid_counts,

    "Count matrix header":
        manual_header == nf_header,

    "Exact count matrix equality":
        manual_counts == nf_counts,

    "Assignment summary header":
        manual_summary_header == nf_summary_header,

    "Exact assignment summary equality":
        manual_summary == nf_summary,

    "Library sizes vs assigned fragments":
        library_sizes == assigned,

    "Total assigned fragments":
        sum(library_sizes) == 7424269
}


# 7. Print results

print("=== QUANTIFICATION VALIDATION ===")

for name, result in checks.items():

    status = "PASS" if result else "FAIL"

    print(f"{name}: {status}")

print("\n=== LIBRARY SIZES ===")

for sample, count in zip(SAMPLES, library_sizes):

    print(f"{sample}: {count}")

print("\n=== VALIDATION SUMMARY ===")

passed = sum(checks.values())

print(f"Passed: {passed}")
print(f"Failed: {len(checks) - passed}")
print(f"Total: {len(checks)}")

if not all(checks.values()):

    print("VALIDATION FAILED")
    sys.exit(1)

print("VALIDATION PASSED")