#!/usr/bin/env bash
set -euo pipefail

############################################################
# Step 07: BUSCO v5.4.7 completeness assessment (transcriptome mode)
# Lineage: embryophyta_odb10
#
# Expected outputs:
#   results/busco/<label>/short_summary*.txt (or .json)
############################################################

THREADS=${THREADS:-32}
LINEAGE=${LINEAGE:-embryophyta_odb10}

# Point this to where your *NR* assemblies live
ASSEMBLY_DIR=${ASSEMBLY_DIR:-results/assemblies}

# Output base
OUTBASE=${OUTBASE:-results/busco}
mkdir -p "$OUTBASE"

# Define the exact set + labels you want in Fig S1A
# Format: "label:fasta_filename"
ASSEMBLIES=(
  "Flower:panf_nr.fasta"
  "Leaf:panl_nr.fasta"
  "Merged:pan_nr.fasta"
  "Root:panr_nr.fasta"
  "Stem:pans_nr.fasta"
)

echo "[BUSCO] lineage=${LINEAGE} threads=${THREADS}"
echo "[BUSCO] assembly_dir=${ASSEMBLY_DIR}"
echo "[BUSCO] outbase=${OUTBASE}"
echo

for item in "${ASSEMBLIES[@]}"; do
  label="${item%%:*}"
  fa="${item#*:}"
  input="${ASSEMBLY_DIR}/${fa}"

  if [[ ! -s "$input" ]]; then
    echo "ERROR: Missing assembly: $input" >&2
    exit 1
  fi

  # BUSCO will create results in: ${OUTBASE}/${label}/
  # -o sets run name; --out_path sets parent directory
  echo "[BUSCO] Running: ${label}  (${fa})"
  busco \
    -i "$input" \
    -o "$label" \
    -l "$LINEAGE" \
    -m transcriptome \
    -c "$THREADS" \
    --out_path "$OUTBASE"

  echo
done

echo "[BUSCO] Done."
echo "Check: ${OUTBASE}/<label>/short_summary*"