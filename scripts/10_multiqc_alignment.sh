
#!/usr/bin/env bash

set -euo pipefail

# ==================================================
# Input and output directories
# ==================================================

STAR_DIR="results/alignment/star"
SAMTOOLS_DIR="results/qc/alignment/samtools"
OUTPUT_DIR="results/qc/alignment/multiqc"

# ==================================================
# Validate input directories
# ==================================================

for DIR in "$STAR_DIR" "$SAMTOOLS_DIR"
do
    if [[ ! -d "$DIR" ]]; then
        echo "ERROR: Missing directory: $DIR" >&2
        exit 1
    fi
done

# ==================================================
# Create output directory
# ==================================================

mkdir -p "$OUTPUT_DIR"

# ==================================================
# Software version
# ==================================================

multiqc --version

# ==================================================
# Aggregate alignment quality reports
# ==================================================

multiqc \
    "$STAR_DIR" \
    "$SAMTOOLS_DIR" \
    --module star \
    --module samtools \
    --require-logs \
    --outdir "$OUTPUT_DIR" \
    --filename multiqc_alignment_report.html \
    --title "RNA-seq Alignment - Quality Control" \
    --data-dir \
    --no-ai

# ==================================================
# Validate output report
# ==================================================

REPORT="$OUTPUT_DIR/multiqc_alignment_report.html"

if [[ ! -s "$REPORT" ]]; then
    echo "ERROR: Missing or empty MultiQC report." >&2
    exit 1
fi

echo "MultiQC alignment analysis completed."
