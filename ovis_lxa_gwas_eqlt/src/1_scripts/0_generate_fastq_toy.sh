#!/usr/bin/env bash

# Generate lightweight "toy" FASTQ files by truncating the first N lines from each gzipped FASTQ file.
# - Operates on all *.fastq.gz files in 2_data/fastq_raw
# - Writes truncated files to 2_data/fastq_toy
# - Keeps FASTQ structure intact (4 lines per read)
# - Suitable for demos, teaching, and pipeline smoke tests, NOT intended for biological inference

set -euo pipefail

# Resolve project root (scripts live in 1_scripts/ folder )
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"

# Parameters
IN_DIR="${PROJECT_ROOT}/2_data/fastq_raw"
OUT_DIR="${PROJECT_ROOT}/2_data/fastq_toy"
LINES=1600000 # must be multiple of 4 (FASTQ format)

# Setup
mkdir -p "${OUT_DIR}"
echo "Truncating FASTQs to ${LINES} lines (~$((LINES/4)) reads per file)"
echo "Input:  ${IN_DIR}"
echo "Output: ${OUT_DIR}"
echo

# Main loop
for fq in "${IN_DIR}"/*.fastq.gz; do

    # Get current file
    base=$(basename "${fq}")
    out="${OUT_DIR}/${base/.fastq.gz/.fastq.toy.gz}"
    echo "Processing ${base}"

    # Temporarily disable pipefail, since head will cause SIGPIPE in zcat, and exit early
    set +o pipefail
    
    # Stream decompression, truncate, recompress
    zcat "${fq}" \
      | head -n "${LINES}" \
      | gzip > "${out}"

    # Re-enable pipefail for strict error handling after the truncation pipeline
    set -o pipefail

done

echo
echo "Done."

