#!/usr/bin/env bash

set -euo pipefail

# Input and output directories
INPUT_DIR="results/qc/raw/fastqc"
OUTPUT_DIR="results/qc/raw/multiqc"

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Display MultiQC version
multiqc --version

# Aggregate FastQC results from raw paired-end reads
multiqc "$INPUT_DIR" \
    --module fastqc \
    --require-logs \
    --outdir "$OUTPUT_DIR" \
    --filename multiqc_report.html \
    --title "Raw RNA-seq Reads - Quality Control" \
    --data-dir \
    --no-ai

echo "MultiQC analysis completed."