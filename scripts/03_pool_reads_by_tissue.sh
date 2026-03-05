#!/usr/bin/env bash
set -euo pipefail

# ==========================================================
# Step 03: Pool reads across all individuals by tissue type
#
# Input:
#   data/clean/
#     S1-1-Leaf_XXXX_1.fq.gz
#     S2-3-Flower_XXXX_1.fq.gz
#
# Output:
#   data/pooled_by_tissue/
#     panf.left.fq.gz   (flower)
#     panf.right.fq.gz
#     panl.left.fq.gz   (leaf)
#     panl.right.fq.gz
#     pans.left.fq.gz   (stem)
#     pans.right.fq.gz
#     panr.left.fq.gz   (root)
#     panr.right.fq.gz
#
# Notes:
#   Used for tissue-specific Trinity assemblies
# ==========================================================

CLEAN_DIR=${CLEAN_DIR:-data/clean}
OUT_DIR=${OUT_DIR:-data/pooled_by_tissue}
LOG_DIR=${LOG_DIR:-logs}

mkdir -p "$OUT_DIR"
mkdir -p "$LOG_DIR"

echo "========================================="
echo "Pooling reads by tissue"
echo "Input:  $CLEAN_DIR"
echo "Output: $OUT_DIR"
echo "========================================="

# Tissue definitions
declare -A tissues
tissues=(
    [Flower]=panf
    [Leaf]=panl
    [Stem]=pans
    [Root]=panr
)

for tissue in "${!tissues[@]}"; do

    PREFIX=${tissues[$tissue]}

    echo "Processing tissue: $tissue -> $PREFIX" | tee -a ${LOG_DIR}/pool_tissue.log

    LEFT_FILES=$(ls ${CLEAN_DIR}/*-${tissue}_*_1.fq.gz 2>/dev/null || true)
    RIGHT_FILES=$(ls ${CLEAN_DIR}/*-${tissue}_*_2.fq.gz 2>/dev/null || true)

    if [ -z "$LEFT_FILES" ] || [ -z "$RIGHT_FILES" ]; then
        echo "Warning: no files found for $tissue" | tee -a ${LOG_DIR}/pool_tissue.log
        continue
    fi

    # Concatenate
    cat $LEFT_FILES  > ${OUT_DIR}/${PREFIX}.left.fq.gz
    cat $RIGHT_FILES > ${OUT_DIR}/${PREFIX}.right.fq.gz

    # Log counts
    N=$(echo "$LEFT_FILES" | wc -w)
    echo "$tissue pooled from $N libraries" >> ${LOG_DIR}/pool_tissue.log

done

echo "Tissue pooling completed."