#!/usr/bin/env bash
set -euo pipefail

# ==========================================================
# Step 01: Trimmomatic v0.39
# Quality filtering of raw paired-end RNA-seq reads
#
# Input:
#   data/raw/*_1.fq.gz
#   data/raw/*_2.fq.gz
#
# Output:
#   data/clean/*_1.fq.gz
#   data/clean/*_2.fq.gz
#   (original basenames preserved, note that the raw fq files are deposited in the genbank, 
#    but not stored in this folder 'data/raw', neither clean in 'data/clean'.
#    'data/raw' and 'data/clean' are an example data storing path only)
#
# Steps:
#   - Adapter removal (TruSeq3)
#   - Sliding window trimming (4 bp, Q20)
#   - Minimum length = 50 bp
#   - Unpaired reads retained (for transparency)
# ==========================================================

THREADS=${THREADS:-16}
RAW_DIR=${RAW_DIR:-data/raw}
CLEAN_DIR=${CLEAN_DIR:-data/clean}
LOG_DIR=${LOG_DIR:-logs}
ADAPTERS=${ADAPTERS:-adapters/TruSeq3-PE.fa}

mkdir -p "$CLEAN_DIR"
mkdir -p "$LOG_DIR"

echo "========================================="
echo "Running Trimmomatic v0.39"
echo "Raw directory: $RAW_DIR"
echo "Clean directory: $CLEAN_DIR"
echo "Threads: $THREADS"
echo "========================================="

# Check adapter file
if [ ! -f "$ADAPTERS" ]; then
    echo "ERROR: Adapter file not found: $ADAPTERS"
    exit 1
fi

for R1 in ${RAW_DIR}/*_1.fq.gz; do
    BASE=$(basename "$R1" _1.fq.gz)
    R2=${RAW_DIR}/${BASE}_2.fq.gz

    if [ ! -f "$R2" ]; then
        echo "Warning: missing pair for $BASE"
        continue
    fi

    echo "Processing: $BASE"

    trimmomatic PE \
        -threads $THREADS \
        -phred33 \
        "$R1" "$R2" \
        "${CLEAN_DIR}/${BASE}_1.fq.gz" "${CLEAN_DIR}/${BASE}_1.unpaired.fq.gz" \
        "${CLEAN_DIR}/${BASE}_2.fq.gz" "${CLEAN_DIR}/${BASE}_2.unpaired.fq.gz" \
        ILLUMINACLIP:${ADAPTERS}:2:30:10 \
        SLIDINGWINDOW:4:20 \
        MINLEN:50 \
        &> ${LOG_DIR}/${BASE}_trimmomatic.log

done

echo "Trimmomatic completed successfully."