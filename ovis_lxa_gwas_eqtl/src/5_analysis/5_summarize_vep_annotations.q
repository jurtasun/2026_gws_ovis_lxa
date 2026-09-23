#!/usr/bin/env bash

# JU260221

# SLURM CONFIG ................................................................

#SBATCH --job-name=vep_parse
#SBATCH --partition=cpu
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=0-02:00:00
#SBATCH --output=logs/slurm-vep-parse-%j.log

# README ......................................................................

# Run from 5_analysis/ directory:
# sbatch 5_vep_parse.q

# MODULES .....................................................................

set -euo pipefail

# SETTINGS ....................................................................

PROJECT_ROOT="$(cd .. && pwd)"

VEP_VCF="${PROJECT_ROOT}/4_variants/filtered_finetuned/cohort.filtered.vep.vcf.gz"
OUT_DIR="${PROJECT_ROOT}/5_analysis/vep_qc"
mkdir -p "${OUT_DIR}"

# PARSE VEP CONSEQUENCES ......................................................

# Extract consequence types from CSQ field and count occurrences
zcat "${VEP_VCF}" | \
    grep -v "^#" | \
    awk '{print $8}' | \
    grep -o 'CSQ=[^;]*' | \
    cut -d'|' -f2 | \
    sort | uniq -c | sort -rn \
    > "${OUT_DIR}/vep_consequences.txt"

# END .........................................................................
