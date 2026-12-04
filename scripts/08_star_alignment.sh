
#!/usr/bin/env bash

set -euo pipefail

# ==================================================
# Input and output directories
# ==================================================

INPUT_DIR="data/fastq"
INDEX_DIR="data/reference/star_index_gtf"
OUTPUT_ROOT="results/alignment/star"

# ==================================================
# Samples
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

# ==================================================
# Alignment parameters
# ==================================================

THREADS=4
MULTIMAP_MAX=10
MISMATCH_MAX=10
MISMATCH_ALIGNED_RATIO=0.3
MISMATCH_READ_RATIO=1.0

# ==================================================
# Software versions
# ==================================================

STAR --version
samtools --version

# ==================================================
# Validate reference index
# ==================================================

for FILE in \
    "$INDEX_DIR/Genome" \
    "$INDEX_DIR/SA" \
    "$INDEX_DIR/SAindex"
do
    if [[ ! -s "$FILE" ]]; then
        echo "ERROR: Missing or empty file: $FILE" >&2
        exit 1
    fi
done

# ==================================================
# Validate all input FASTQ files
# ==================================================

for SAMPLE in "${SAMPLES[@]}"
do
    for MATE in 1 2
    do
        FILE="$INPUT_DIR/1M_${SAMPLE}_${MATE}.fastq"

        if [[ ! -s "$FILE" ]]; then
            echo "ERROR: Missing or empty file: $FILE" >&2
            exit 1
        fi
    done
done

mkdir -p "$OUTPUT_ROOT"

# ==================================================
# Sequential paired-end alignment
# ==================================================

for SAMPLE in "${SAMPLES[@]}"
do
    R1="$INPUT_DIR/1M_${SAMPLE}_1.fastq"
    R2="$INPUT_DIR/1M_${SAMPLE}_2.fastq"

    OUTPUT_DIR="$OUTPUT_ROOT/$SAMPLE"

    BAM="$OUTPUT_DIR/${SAMPLE}_Aligned.sortedByCoord.out.bam"
    FINAL_LOG="$OUTPUT_DIR/${SAMPLE}_Log.final.out"

    echo "=========================================="
    echo "Sample: $SAMPLE"
    echo "=========================================="

    # Skip existing validated outputs
    if [[ -d "$OUTPUT_DIR" ]]; then

        if [[ -s "$BAM" && -s "$FINAL_LOG" ]] && \
            samtools quickcheck -v "$BAM"
        then
            echo "SKIPPED: Alignment already completed."
            continue
        else
            echo "ERROR: Incomplete or invalid output: $OUTPUT_DIR" >&2
            exit 1
        fi

    fi

    mkdir -p "$OUTPUT_DIR"

    echo "Starting alignment: $(date)"

    STAR \
        --runMode alignReads \
        --runThreadN "$THREADS" \
        --genomeDir "$INDEX_DIR" \
        --readFilesIn "$R1" "$R2" \
        --twopassMode None \
        --outFilterMultimapNmax "$MULTIMAP_MAX" \
        --outFilterMismatchNmax "$MISMATCH_MAX" \
        --outFilterMismatchNoverLmax "$MISMATCH_ALIGNED_RATIO" \
        --outFilterMismatchNoverReadLmax "$MISMATCH_READ_RATIO" \
        --alignEndsType Local \
        --outSAMtype BAM SortedByCoordinate \
        --outSAMattributes NH HI AS nM NM MD \
        --outFileNamePrefix "$OUTPUT_DIR/${SAMPLE}_"

    # Validate generated outputs
    if [[ ! -s "$BAM" || ! -s "$FINAL_LOG" ]]; then
        echo "ERROR: Missing alignment outputs for $SAMPLE" >&2
        exit 1
    fi

    samtools quickcheck -v "$BAM"

    echo "Alignment completed: $SAMPLE"
    echo "Completion time: $(date)"

done

echo "=========================================="
echo "All samples successfully processed."
echo "=========================================="
