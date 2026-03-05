#!/usr/bin/env bash
set -euo pipefail

# ==========================================================
# Step 05: Trinity v2.13.2 de novo assembly
#
# Modes:
#   PAN_ALLTISSUES : pooled individual merged reads
#   PAN_TISSUE     : pooled reads per tissue (panf, panl, pans, panr)
#   MORPH          : pooled reads per morph (PP, RW, RWh, YW, YY)
#
# Example:
#   MODE=PAN_ALLTISSUES TAG=pan bash scripts/02_trinity_assembly.sh
#   MODE=PAN_TISSUE TAG=panf bash scripts/02_trinity_assembly.sh
#   MODE=MORPH TAG=PP bash scripts/02_trinity_assembly.sh
# ==========================================================

THREADS=${THREADS:-32}
MEMORY=${MEMORY:-200G}
SS_LIB=${SS_LIB:-RF}

MODE=${MODE:-PAN_ALLTISSUES}
TAG=${TAG:-pan}
OUTBASE=${OUTBASE:-assembly}

MERGED_DIR=${MERGED_DIR:-data/merged_individual_alltissues}
TISSUE_DIR=${TISSUE_DIR:-data/pooled_by_tissue}
MORPH_DIR=${MORPH_DIR:-data/pooled_by_morph}

LOG_DIR=${LOG_DIR:-logs}
mkdir -p "$LOG_DIR"

OUTDIR=${OUTBASE}/trinity_${TAG}
mkdir -p "$OUTDIR"

echo "========================================="
echo "Trinity Assembly"
echo "Mode: $MODE"
echo "Tag:  $TAG"
echo "Out:  $OUTDIR"
echo "=========================================" | tee ${LOG_DIR}/trinity_${TAG}.log

# ----------------------------------------------------------
# Determine inputs
# ----------------------------------------------------------

if [[ "$MODE" == "PAN_ALLTISSUES" ]]; then

    echo "Collecting individual merged reads..." | tee -a ${LOG_DIR}/trinity_${TAG}.log

    LEFT_FILES=$(ls ${MERGED_DIR}/*merged.left.fq.gz)
    RIGHT_FILES=$(ls ${MERGED_DIR}/*merged.right.fq.gz)

    N_LEFT=$(echo "$LEFT_FILES" | wc -l)
    N_RIGHT=$(echo "$RIGHT_FILES" | wc -l)

    echo "Found $N_LEFT individuals" | tee -a ${LOG_DIR}/trinity_${TAG}.log

    LEFT=$(echo $LEFT_FILES | tr ' ' ',')
    RIGHT=$(echo $RIGHT_FILES | tr ' ' ',')

elif [[ "$MODE" == "PAN_TISSUE" ]]; then

    LEFT=${TISSUE_DIR}/${TAG}.left.fq.gz
    RIGHT=${TISSUE_DIR}/${TAG}.right.fq.gz

    [[ -f "$LEFT" ]] || { echo "Missing $LEFT"; exit 1; }
    [[ -f "$RIGHT" ]] || { echo "Missing $RIGHT"; exit 1; }

    echo "Using tissue pooled files: $TAG" | tee -a ${LOG_DIR}/trinity_${TAG}.log

elif [[ "$MODE" == "MORPH" ]]; then

    LEFT=${MORPH_DIR}/${TAG}.left.fq.gz
    RIGHT=${MORPH_DIR}/${TAG}.right.fq.gz

    [[ -f "$LEFT" ]] || { echo "Missing $LEFT"; exit 1; }
    [[ -f "$RIGHT" ]] || { echo "Missing $RIGHT"; exit 1; }

    echo "Using morph pooled files: $TAG" | tee -a ${LOG_DIR}/trinity_${TAG}.log

else
    echo "ERROR: Unknown MODE $MODE"
    exit 1
fi

# ----------------------------------------------------------
# Run Trinity
# ----------------------------------------------------------

echo "Running Trinity..." | tee -a ${LOG_DIR}/trinity_${TAG}.log

Trinity \
    --seqType fq \
    --left "$LEFT" \
    --right "$RIGHT" \
    --CPU $THREADS \
    --max_memory $MEMORY \
    --SS_lib_type $SS_LIB \
    --full_cleanup \
    --output "$OUTDIR" \
    2>&1 | tee -a ${LOG_DIR}/trinity_${TAG}.log

echo "Assembly completed: $OUTDIR/Trinity.fasta" | tee -a ${LOG_DIR}/trinity_${TAG}.log