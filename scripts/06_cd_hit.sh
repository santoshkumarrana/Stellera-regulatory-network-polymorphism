#!/usr/bin/env bash
set -euo pipefail

# ==========================================================
# Step 06: Remove redundant transcripts
# Tool: CD-HIT-EST v4.8.1
#
# Purpose:
#   Cluster highly similar transcript sequences to generate a
#   non-redundant reference transcriptome for quantification.
#
# Input:
#   Trinity assembly FASTA (default: assembly/trinity_pan/Trinity.fasta)
#
# Output:
#   assembly/cdhit_nr/pan_nr.fasta
#   assembly/cdhit_nr/pan_nr.fasta.clstr
#
# Parameters (Methods):
#   -c 0.95 (95% identity threshold)
#   -n 10   (word size for 0.95; CD-HIT recommendation)
# ==========================================================

THREADS=${THREADS:-32}

TRINITY_DIR=${TRINITY_DIR:-assembly/trinity_pan}
INPUT_FA=${INPUT_FA:-${TRINITY_DIR}/Trinity.fasta}

OUTDIR=${OUTDIR:-assembly/cdhit_nr}
OUT_FA=${OUT_FA:-${OUTDIR}/pan_nr.fasta}

LOG_DIR=${LOG_DIR:-logs}
mkdir -p "$OUTDIR"
mkdir -p "$LOG_DIR"

LOG=${LOG_DIR}/cdhit_pan_nr.log

echo "=========================================" | tee "$LOG"
echo "CD-HIT-EST non-redundant clustering"       | tee -a "$LOG"
echo "Input:   $INPUT_FA"                       | tee -a "$LOG"
echo "Output:  $OUT_FA"                         | tee -a "$LOG"
echo "Threads: $THREADS"                        | tee -a "$LOG"
echo "=========================================" | tee -a "$LOG"

# ----------------------------------------------------------
# Checks
# ----------------------------------------------------------
[[ -f "$INPUT_FA" ]] || { echo "ERROR: Input FASTA not found: $INPUT_FA" | tee -a "$LOG"; exit 1; }
[[ -s "$INPUT_FA" ]] || { echo "ERROR: Input FASTA is empty: $INPUT_FA" | tee -a "$LOG"; exit 1; }

# Record version
echo "CD-HIT-EST version:" | tee -a "$LOG"
cd-hit-est -h 2>&1 | head -n 2 | tee -a "$LOG"

# Input stats
IN_BYTES=$(wc -c < "$INPUT_FA" | tr -d ' ')
IN_SEQS=$(grep -c "^>" "$INPUT_FA" || true)

echo "Input size (bytes): $IN_BYTES" | tee -a "$LOG"
echo "Input sequences:    $IN_SEQS"  | tee -a "$LOG"

# ----------------------------------------------------------
# Run CD-HIT-EST
# ----------------------------------------------------------
cd-hit-est \
  -i "$INPUT_FA" \
  -o "$OUT_FA" \
  -c 0.95 \
  -n 10 \
  -T "$THREADS" \
  -M 0 \
  2>&1 | tee -a "$LOG"

# ----------------------------------------------------------
# Output checks + summary
# ----------------------------------------------------------
[[ -f "$OUT_FA" ]] || { echo "ERROR: Output FASTA not produced: $OUT_FA" | tee -a "$LOG"; exit 1; }
[[ -s "$OUT_FA" ]] || { echo "ERROR: Output FASTA is empty: $OUT_FA" | tee -a "$LOG"; exit 1; }

OUT_BYTES=$(wc -c < "$OUT_FA" | tr -d ' ')
OUT_SEQS=$(grep -c "^>" "$OUT_FA" || true)

echo "-----------------------------------------" | tee -a "$LOG"
echo "Output size (bytes): $OUT_BYTES"          | tee -a "$LOG"
echo "Output sequences:    $OUT_SEQS"           | tee -a "$LOG"
echo "Cluster file:        ${OUT_FA}.clstr"     | tee -a "$LOG"
echo "CD-HIT completed successfully."           | tee -a "$LOG"