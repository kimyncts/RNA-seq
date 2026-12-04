#!/usr/bin/env bash

set -euo pipefail

# Input files
REFERENCE_DIR="data/reference"
GENOME="$REFERENCE_DIR/Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa"
ANNOTATION="$REFERENCE_DIR/Saccharomyces_cerevisiae.R64-1-1.59.gff3"

# Output directory
INDEX_DIR="$REFERENCE_DIR/star_index"

# Computational resources
THREADS=4
RAM=8000000000

# Genome indexing parameters
SA_INDEX_NBASES=10
CHR_BIN_NBITS=18
SJDB_OVERHANG=149

mkdir -p "$INDEX_DIR"

STAR --version

STAR \
    --runMode genomeGenerate \
    --runThreadN "$THREADS" \
    --genomeDir "$INDEX_DIR" \
    --genomeFastaFiles "$GENOME" \
    --sjdbGTFfile "$ANNOTATION" \
    --sjdbGTFfeatureExon exon \
    --sjdbGTFtagExonParentTranscript Parent \
    --genomeSAindexNbases "$SA_INDEX_NBASES" \
    --genomeChrBinNbits "$CHR_BIN_NBITS" \
    --sjdbOverhang "$SJDB_OVERHANG" \
    --limitGenomeGenerateRAM "$RAM" \
    --outFileNamePrefix "$INDEX_DIR/"

echo "STAR genome indexing completed."