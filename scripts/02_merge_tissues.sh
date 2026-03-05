#!/usr/bin/env bash
set -euo pipefail

# ==========================================================
# Step 02: Merge tissue-specific reads for each individual
#
# Input (from Trimmomatic):
#   data/clean/
#     S1-1-Leaf_XXXX_1.fq.gz
#     S1-1-Stem_XXXX_1.fq.gz
#     S1-1-Root_XXXX_1.fq.gz
#     S1-1-Flower_XXXX_1.fq.gz
#
# Output:
#   data/merged_individual_alltissues/
#     S1_1merged.left.fq.gz
#     S1_1merged.right.fq.gz
#
# Notes:
#   - All tissues concatenated per individual
#   - Individual ID format: S1-1 → S1_1
#   - Order of concatenation does not affect downstream analysis
# ==========================================================

CLEAN_DIR=${CLEAN_DIR:-data/clean}
MERGED_DIR=${MERGED_DIR:-data/merged_individual_alltissues}
LOG_DIR=${LOG_DIR:-logs}

mkdir -p "$MERGED_DIR"
mkdir -p "$LOG_DIR"

echo "========================================="
echo "Merging tissues per individual"
echo "Clean directory: $CLEAN_DIR"
echo "Output directory: $MERGED_DIR"
echo "========================================="

# Extract unique individual IDs (S1-1, S2-3, etc.)
ls ${CLEAN_DIR}/*_1.fq.gz | \
    sed 's#.*/##' | \
    awk -F'_' '{print $1}' | \
    awk -F'-' '{print $1"-"$2}' | \
    sort -u > ${LOG_DIR}/individuals.txt

while read ID; do

    OUT_ID=$(echo "$ID" | sed 's/-/_/')

    LEFT_FILES=$(ls ${CLEAN_DIR}/${ID}-*_*_1.fq.gz 2>/dev/null || true)
    RIGHT_FILES=$(ls ${CLEAN_DIR}/${ID}-*_*_2.fq.gz 2>/dev/null || true)

    if [ -z "$LEFT_FILES" ] || [ -z "$RIGHT_FILES" ]; then
        echo "Warning: missing tissues for $ID" | tee -a ${LOG_DIR}/merge.log
        continue
    fi

    echo "Processing individual: $ID -> ${OUT_ID}" | tee -a ${LOG_DIR}/merge.log

    # Concatenate all tissues
    cat $LEFT_FILES  > ${MERGED_DIR}/${OUT_ID}merged.left.fq.gz
    cat $RIGHT_FILES > ${MERGED_DIR}/${OUT_ID}merged.right.fq.gz

    # Record file counts
    N_LEFT=$(echo "$LEFT_FILES" | wc -w)
    echo "$OUT_ID : merged $N_LEFT tissue libraries" >> ${LOG_DIR}/merge.log

done < ${LOG_DIR}/individuals.txt

echo "Merging completed."
echo "Outputs in: $MERGED_DIR"