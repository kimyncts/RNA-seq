#!/usr/bin/env bash

set -euo pipefail

# Input and output directories
INPUT_DIR="data/RNA-Seq_Sample_Files"
OUTPUT_DIR="results/qc/raw/fastqc"

# Computational parameters
THREADS=4

# Create output directory
mkdir -p "$OUTPUT_DIR"

# Display FastQC version
fastqc --version

# Run quality control on raw paired-end reads
fastqc \
    --threads "$THREADS" \
    --noextract \
    --outdir "$OUTPUT_DIR" \
    "$INPUT_DIR"/*.fastq.gz

echo "FastQC analysis completed."