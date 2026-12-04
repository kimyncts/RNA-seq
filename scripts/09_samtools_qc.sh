
#!/usr/bin/env bash

set -euo pipefail

# ==================================================
# Input and output directories
# ==================================================

INPUT_DIR="results/alignment/star"
OUTPUT_ROOT="results/qc/alignment/samtools"

# ==================================================
# Samples and parameters
# ==================================================

SAMPLES=(
    SRR9336468
    SRR9336469
    SRR9336470
    SRR9336471
    SRR9336472
    SRR9336473
    SRR9336474
    SRR9336475
    SRR9336476
)

THREADS=4

# ==================================================
# Software version
# ==================================================

samtools --version

# ==================================================
# Validate input BAM files
# ==================================================

for SAMPLE in "${SAMPLES[@]}"
do
    BAM="$INPUT_DIR/$SAMPLE/${SAMPLE}_Aligned.sortedByCoord.out.bam"

    if [[ ! -s "$BAM" ]]; then
        echo "ERROR: Missing or empty BAM: $BAM" >&2
        exit 1
    fi

    samtools quickcheck -v "$BAM"
done

# ==================================================
# Quality control
# ==================================================

for SAMPLE in "${SAMPLES[@]}"
do
    BAM="$INPUT_DIR/$SAMPLE/${SAMPLE}_Aligned.sortedByCoord.out.bam"
    OUTPUT_DIR="$OUTPUT_ROOT/$SAMPLE"

    mkdir -p "$OUTPUT_DIR"

    echo "=========================================="
    echo "Quality control: $SAMPLE"
    echo "=========================================="

    # 1. Basic BAM integrity
    echo "Running quickcheck..."

    samtools quickcheck -v "$BAM"

    echo "PASS: $BAM" \
        > "$OUTPUT_DIR/${SAMPLE}_quickcheck.txt"

    # 2. BAM indexing
    echo "Indexing BAM..."

    samtools index -@ "$THREADS" "$BAM"

    # 3. SAM flag statistics
    echo "Running flagstat..."

    samtools flagstat -@ "$THREADS" "$BAM" \
        > "$OUTPUT_DIR/${SAMPLE}_flagstat.txt"

    # 4. Detailed alignment statistics
    echo "Running stats..."

    samtools stats -@ "$THREADS" "$BAM" \
        > "$OUTPUT_DIR/${SAMPLE}_stats.txt"

    # 5. Chromosomal distribution
    echo "Running idxstats..."

    samtools idxstats "$BAM" \
        > "$OUTPUT_DIR/${SAMPLE}_idxstats.txt"

    # 6. Validate generated files
    for FILE in \
        "$BAM.bai" \
        "$OUTPUT_DIR/${SAMPLE}_quickcheck.txt" \
        "$OUTPUT_DIR/${SAMPLE}_flagstat.txt" \
        "$OUTPUT_DIR/${SAMPLE}_stats.txt" \
        "$OUTPUT_DIR/${SAMPLE}_idxstats.txt"
    do
        if [[ ! -s "$FILE" ]]; then
            echo "ERROR: Missing or empty output: $FILE" >&2
            exit 1
        fi
    done

    echo "Quality control completed: $SAMPLE"

done

echo "=========================================="
echo "SAMtools QC completed for all samples."
echo "=========================================="
