#!/usr/bin/env bash
set -euo pipefail

############################################################
# Step 10: Transcript quantification using Salmon v1.8.0
# Mode: quasi-mapping
#
# Input:
#   data/merged_individual_alltissues/
#     S1_1merged.left.fq.gz
#     S1_1merged.right.fq.gz
#
# Output:
#   results/salmon_quant/S1_1_quant/quant.sf
############################################################

THREADS=${THREADS:-16}

MERGED_DIR=${MERGED_DIR:-data/merged_individual_alltissues}
INDEX_DIR=${INDEX_DIR:-results/salmon_index}
OUTDIR=${OUTDIR:-results/salmon_quant}
LOG_DIR=${LOG_DIR:-logs}

mkdir -p "$OUTDIR" "$LOG_DIR"

LOGFILE=${LOG_DIR}/salmon_quant.log

echo "====================================" | tee "$LOGFILE"
echo "Salmon quantification started" | tee -a "$LOGFILE"
echo "Date: $(date)" | tee -a "$LOGFILE"
echo "Threads: $THREADS" | tee -a "$LOGFILE"
echo "Merged reads: $MERGED_DIR" | tee -a "$LOGFILE"
echo "Index: $INDEX_DIR" | tee -a "$LOGFILE"
echo "Output: $OUTDIR" | tee -a "$LOGFILE"
echo "====================================" | tee -a "$LOGFILE"

# Check index
if [[ ! -d "$INDEX_DIR" ]]; then
    echo "ERROR: Salmon index not found: $INDEX_DIR" | tee -a "$LOGFILE"
    exit 1
fi

# Record version
echo "Salmon version:" | tee -a "$LOGFILE"
salmon --version 2>&1 | tee -a "$LOGFILE"
echo | tee -a "$LOGFILE"

############################################################
# Loop over merged samples
############################################################

for LEFT in ${MERGED_DIR}/*merged.left.fq.gz; do

    BASE=$(basename "$LEFT" merged.left.fq.gz)
    RIGHT=${MERGED_DIR}/${BASE}merged.right.fq.gz

    if [[ ! -f "$RIGHT" ]]; then
        echo "WARNING: Missing pair for $BASE — skipping" | tee -a "$LOGFILE"
        continue
    fi

    SAMPLE_OUT=${OUTDIR}/${BASE}_quant
    mkdir -p "$SAMPLE_OUT"

    echo "Processing sample: $BASE" | tee -a "$LOGFILE"

    salmon quant \
        -i "$INDEX_DIR" \
        -l A \
        -1 "$LEFT" \
        -2 "$RIGHT" \
        -p "$THREADS" \
        --validateMappings \
        --gcBias \
        --seqBias \
        --numBootstraps 30 \
        -o "$SAMPLE_OUT" \
        2>&1 | tee -a "$LOGFILE"

done

echo "====================================" | tee -a "$LOGFILE"
echo "Salmon quantification completed: $(date)" | tee -a "$LOGFILE"
echo "Results directory: $OUTDIR"