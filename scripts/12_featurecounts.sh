
#!/usr/bin/env bash

set -euo pipefail

# Input files
BAM_DIR="results/alignment/star"
ANNOTATION="data/reference/Saccharomyces_cerevisiae.R64-1-1.59.custom.gtf"

# Output directory
OUTPUT_DIR="results/quantification/featurecounts"
OUTPUT="$OUTPUT_DIR/gene_counts.txt"

# Parameters
THREADS=4
STRAND=2

# Samples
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

# Check annotation
if [[ ! -s "$ANNOTATION" ]]; then
    echo "ERROR: Missing annotation: $ANNOTATION" >&2
    exit 1
fi

# Collect and validate BAM files
BAM_FILES=()

for SAMPLE in "${SAMPLES[@]}"; do

    BAM="$BAM_DIR/$SAMPLE/${SAMPLE}_Aligned.sortedByCoord.out.bam"

    if [[ ! -s "$BAM" ]]; then
        echo "ERROR: Missing BAM: $BAM" >&2
        exit 1
    fi

    BAM_FILES+=("$BAM")

done

mkdir -p "$OUTPUT_DIR"

featureCounts -v

echo "Quantifying gene expression for ${#BAM_FILES[@]} samples."

# Gene-level fragment counting
featureCounts \
    -T "$THREADS" \
    -F GTF \
    -t exon \
    -g gene_id \
    -p \
    --countReadPairs \
    -B \
    -s "$STRAND" \
    -a "$ANNOTATION" \
    -o "$OUTPUT" \
    "${BAM_FILES[@]}" \
    2> "$OUTPUT_DIR/featurecounts.log"

# Check output files
for FILE in "$OUTPUT" "${OUTPUT}.summary"; do
    if [[ ! -s "$FILE" ]]; then
        echo "ERROR: Missing or empty output: $FILE" >&2
        exit 1
    fi
done

echo "Gene expression quantification completed."
