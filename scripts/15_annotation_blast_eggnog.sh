#!/usr/bin/env bash
set -euo pipefail

############################################################
# Step 15: Functional annotation pipeline
# Reproducible transcriptome annotation workflow
#
# Steps
# 1. Predict ORFs with TransDecoder
# 2. BLASTX search against SwissProt
# 3. Extract best-hit annotation table
# 4. eggNOG-mapper functional annotation
#
# Input
#   results/trinity_pan_nr.fasta
#
# Output
#   annotation/
#      blastx_swissprot.outfmt6
#      blast_annotation_top_hits.tsv
#      eggnog.emapper.annotations
#      logs/
############################################################

THREADS=${THREADS:-32}

TRANSCRIPTOME="results/trinity_pan_nr.fasta"

ANNOT_DIR="annotation"
LOG_DIR="$ANNOT_DIR/logs"

SWISSPROT_DB="/path/to/swissprot"      # update
EGGNOG_DATA="/path/to/eggnog_db"       # optional but recommended

mkdir -p "$ANNOT_DIR"
mkdir -p "$LOG_DIR"

echo "=========================================="
echo "Functional annotation pipeline started"
echo "Input transcriptome: $TRANSCRIPTOME"
echo "Threads: $THREADS"
echo "=========================================="

############################################################
# Step 1: ORF prediction using TransDecoder
############################################################

echo "[1/4] Predicting coding regions with TransDecoder..."

TransDecoder.LongOrfs \
    -t "$TRANSCRIPTOME" \
    > "$LOG_DIR/transdecoder_longorfs.log" 2>&1

TransDecoder.Predict \
    -t "$TRANSCRIPTOME" \
    > "$LOG_DIR/transdecoder_predict.log" 2>&1

PEP_FILE="${TRANSCRIPTOME}.transdecoder.pep"

if [[ ! -f "$PEP_FILE" ]]; then
    echo "ERROR: TransDecoder protein file not found."
    exit 1
fi

echo "TransDecoder completed."
echo "Predicted proteins: $PEP_FILE"

############################################################
# Step 2: BLASTX search against SwissProt
############################################################

echo "[2/4] Running BLASTX against SwissProt..."

BLAST_OUT="$ANNOT_DIR/blastx_swissprot.outfmt6"

blastx \
    -query "$TRANSCRIPTOME" \
    -db "$SWISSPROT_DB" \
    -out "$BLAST_OUT" \
    -evalue 1e-5 \
    -num_threads "$THREADS" \
    -max_target_seqs 1 \
    -outfmt "6 qseqid sseqid pident length evalue bitscore stitle" \
    > "$LOG_DIR/blastx.log" 2>&1

echo "BLASTX search completed."

############################################################
# Step 3: Extract best SwissProt hits
############################################################

echo "[3/4] Extracting top-hit annotation table..."

TOP_HITS="$ANNOT_DIR/blast_annotation_top_hits.tsv"

echo -e "TranscriptID\tSwissProtID\tPercentIdentity\tAlignmentLength\tEvalue\tBitscore\tDescription" \
> "$TOP_HITS"

awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5,$6,$7}' "$BLAST_OUT" >> "$TOP_HITS"

echo "Top-hit annotation table generated:"
echo "$TOP_HITS"

############################################################
# Step 4: Functional annotation with eggNOG-mapper
############################################################

echo "[4/4] Running eggNOG-mapper..."

EMAPPER_PREFIX="eggnog"

emapper.py \
    -i "$PEP_FILE" \
    -o "$EMAPPER_PREFIX" \
    --output_dir "$ANNOT_DIR" \
    --cpu "$THREADS" \
    --itype proteins \
    --data_dir "$EGGNOG_DATA" \
    > "$LOG_DIR/eggnog.log" 2>&1

echo "eggNOG annotation completed."

############################################################
# Final summary
############################################################

echo "=========================================="
echo "Functional annotation pipeline completed"
echo "Outputs:"
echo "  BLAST results:        $BLAST_OUT"
echo "  BLAST top hits:       $TOP_HITS"
echo "  eggNOG annotations:   $ANNOT_DIR/${EMAPPER_PREFIX}.emapper.annotations"
echo "=========================================="