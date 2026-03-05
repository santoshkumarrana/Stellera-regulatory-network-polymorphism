#!/usr/bin/env bash
set -euo pipefail

############################################################
# Step 09: Build Salmon index for quasi-mapping quantification
# Tool: Salmon v1.8.0
#
# Input:
#   Non-redundant transcriptome (CD-HIT filtered)
#
# Output:
#   salmon_index/
#   logs/salmon_index.log
############################################################

THREADS=${THREADS:-32}

# Input transcriptome
TRANSCRIPTS=${TRANSCRIPTS:-assembly/cdhit_nr/pan_nr.fasta}

# Output index directory
INDEX_DIR=${INDEX_DIR:-results/salmon_index}
LOG_DIR=${LOG_DIR:-logs}
mkdir -p "$INDEX_DIR" "$LOG_DIR"

LOGFILE=${LOG_DIR}/salmon_index.log

echo "====================================" | tee "$LOGFILE"
echo "Salmon index build" | tee -a "$LOGFILE"
echo "Date: $(date)" | tee -a "$LOGFILE"
echo "Threads: $THREADS" | tee -a "$LOGFILE"
echo "Transcriptome: $TRANSCRIPTS" | tee -a "$LOGFILE"
echo "Output index: $INDEX_DIR" | tee -a "$LOGFILE"
echo "====================================" | tee -a "$LOGFILE"

# Check input
if [[ ! -s "$TRANSCRIPTS" ]]; then
    echo "ERROR: Transcriptome not found: $TRANSCRIPTS" | tee -a "$LOGFILE"
    exit 1
fi

# Record version
echo "Salmon version:" | tee -a "$LOGFILE"
salmon --version 2>&1 | tee -a "$LOGFILE"
echo | tee -a "$LOGFILE"

############################################################
# Standard quasi-mapping index
# k=31 recommended for ≥75–100 bp reads (your reads: 150 bp)
############################################################

salmon index \
    -t "$TRANSCRIPTS" \
    -i "$INDEX_DIR" \
    -p "$THREADS" \
    -k 31 \
    2>&1 | tee -a "$LOGFILE"

echo "Salmon index completed." | tee -a "$LOGFILE"
echo "Index location: $INDEX_DIR"