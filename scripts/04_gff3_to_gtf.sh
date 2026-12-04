#!/usr/bin/env bash

set -euo pipefail

# Input annotation
REFERENCE_DIR="data/reference"
GFF3="$REFERENCE_DIR/Saccharomyces_cerevisiae.R64-1-1.59.gff3"

# Output annotation
GTF="$REFERENCE_DIR/Saccharomyces_cerevisiae.R64-1-1.59.gtf"

# Log directory
LOG_DIR="results/reference"
LOG_FILE="$LOG_DIR/gffread_conversion.log"

mkdir -p "$LOG_DIR"

gffread --version

# Convert GFF3 to GTF
gffread \
    "$GFF3" \
    -T \
    -F \
    --keep-exon-attrs \
    --keep-genes \
    -E \
    -o "$GTF" \
    2> "$LOG_FILE"

echo "GFF3 to GTF conversion completed."