
#!/usr/bin/env bash

set -euo pipefail

# Input and output directories
BAM_DIR="results/alignment/star"
ANNOTATION="data/reference/Saccharomyces_cerevisiae.R64-1-1.59.custom.gtf"
OUTPUT_DIR="results/quantification/strandedness"

THREADS=4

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

mkdir -p "$OUTPUT_DIR"

featureCounts -v

# Test forward and reverse strandedness
for SAMPLE in "${SAMPLES[@]}"; do

    BAM="$BAM_DIR/$SAMPLE/${SAMPLE}_Aligned.sortedByCoord.out.bam"

    if [[ ! -s "$BAM" ]]; then
        echo "ERROR: Missing BAM: $BAM" >&2
        exit 1
    fi

    for STRAND in 1 2; do

        OUTPUT="$OUTPUT_DIR/${SAMPLE}_s${STRAND}.txt"
        LOG="$OUTPUT_DIR/${SAMPLE}_s${STRAND}.log"

        # Skip completed tests
        if [[ -s "$OUTPUT" && -s "${OUTPUT}.summary" ]] &&
           grep -q '^Assigned[[:space:]]' "${OUTPUT}.summary"; then
            echo "Skipping $SAMPLE -s $STRAND: already completed."
            continue
        fi

        echo "Testing $SAMPLE -s $STRAND"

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
            "$BAM" \
            2> "$LOG"

    done

done

echo "All strandedness tests completed."
