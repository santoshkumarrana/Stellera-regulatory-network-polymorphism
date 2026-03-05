#!/usr/bin/env bash
set -euo pipefail

# ==========================================================
# Step 04: Pool cleaned reads by floral morph
#
# Input:
#   data/clean/
#     S3-2-Flower_XXXX_1.fq.gz
#
# Metadata:
#   metadata/population_metadata.csv
#     PopulationID,Morph,...
#
# Output:
#   data/pooled_by_morph/
#     pp.left.fq.gz
#     pp.right.fq.gz
#     rw.left.fq.gz
#     ...
#
# Optional:
#   TISSUE_FILTER=flower / leaf / stem / root / all
#
# Used for morph-specific Trinity assemblies
# ==========================================================

CLEAN_DIR=${CLEAN_DIR:-data/clean}
META=${META:-metadata/population_metadata.csv}
OUT_DIR=${OUT_DIR:-data/pooled_by_morph}
LOG_DIR=${LOG_DIR:-logs}
TISSUE_FILTER=${TISSUE_FILTER:-all}

mkdir -p "$OUT_DIR"
mkdir -p "$LOG_DIR"

echo "========================================="
echo "Pooling reads by morph"
echo "Clean dir : $CLEAN_DIR"
echo "Metadata  : $META"
echo "Output    : $OUT_DIR"
echo "Tissue    : $TISSUE_FILTER"
echo "========================================="

# ----------------------------------------------------------
# Build PopulationID → Morph map
# ----------------------------------------------------------
declare -A pop2morph

tail -n +2 "$META" | while IFS=',' read -r PopulationID Morph _; do
    pop2morph[$PopulationID]=$Morph
done

# Export associative array workaround
export META

# ----------------------------------------------------------
# Loop over morphs
# ----------------------------------------------------------
for MORPH in PP RW RWh YW YY; do

    echo "Processing morph: $MORPH" | tee -a ${LOG_DIR}/pool_morph.log

    LEFT_FILES=()

    # Select files
    for f in ${CLEAN_DIR}/*_1.fq.gz; do
        fname=$(basename "$f")

        # Extract population ID (S3 from S3-2-Flower_xxx)
        pop=$(echo "$fname" | awk -F'[-_]' '{print $1}')

        # Check morph
        morph=$(awk -F',' -v p="$pop" '$1==p{print $2}' "$META")

        if [[ "$morph" != "$MORPH" ]]; then
            continue
        fi

        # Tissue filter
        if [[ "$TISSUE_FILTER" != "all" ]]; then
            tissue=$(echo "$fname" | awk -F'[-_]' '{print $3}')
            if [[ "$tissue" != "$TISSUE_FILTER" ]]; then
                continue
            fi
        fi

        LEFT_FILES+=("$f")
    done

    # Check
    if [[ ${#LEFT_FILES[@]} -eq 0 ]]; then
        echo "WARNING: No files found for $MORPH" | tee -a ${LOG_DIR}/pool_morph.log
        continue
    fi

    echo "  Found ${#LEFT_FILES[@]} libraries" | tee -a ${LOG_DIR}/pool_morph.log

    # Concatenate
    cat "${LEFT_FILES[@]}" > ${OUT_DIR}/${MORPH}.left.fq.gz

    RIGHT_FILES=()
    for f in "${LEFT_FILES[@]}"; do
        RIGHT_FILES+=("${f/_1.fq.gz/_2.fq.gz}")
    done

    cat "${RIGHT_FILES[@]}" > ${OUT_DIR}/${MORPH}.right.fq.gz

done

echo "Morph pooling completed."