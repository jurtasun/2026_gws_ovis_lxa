#!/usr/bin/env bash

# JU260221

# SLURM CONFIG ................................................................

#SBATCH --job-name=pca
#SBATCH --partition=cpu
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=0-12:00:00
#SBATCH --output=logs/slurm-pca-%j.log

# README ......................................................................

# Run from 5_analysis/ directory:
# sbatch 4_pca.q

# MODULES .....................................................................

set -euo pipefail

module load miniconda3
source $(conda info --base)/etc/profile.d/conda.sh
conda activate gvcf_qc

# SETTINGS ....................................................................

PROJECT_ROOT="$(cd .. && pwd)"

INPUT_VCF="${PROJECT_ROOT}/4_variants/filtered/cohort.snps.filtered.vcf.gz"
PCA_DIR="${PROJECT_ROOT}/5_analysis/pca"
mkdir -p "${PCA_DIR}"

# PCA .........................................................................

# Step 1: compute allele frequencies from your own data
plink2 \
    --vcf "${INPUT_VCF}" \
    --freq \
    --out "${PCA_DIR}/cohort_freq" \
    --allow-extra-chr \
    --threads 8

# Before - shows '.' IDs
zcat "${INPUT_VCF}" | grep -v "^#" | awk '{print $3}' | head -10

# Step 2: # Assign unique CHROM:POS:REF:ALT IDs
# PLINK2's built-in placeholder variables defined
# From @:#:$r:$a: @ means chromosome, # means position, $r means ref, $a means alt. It's documented in the PLINK2 manual under --set-all-var-ids.
plink2 \
    --vcf "${INPUT_VCF}" \
    --set-all-var-ids '@:#:$r:$a' \
    --new-id-max-allele-len 100 \
    --make-just-pvar \
    --out "${PCA_DIR}/cohort_ids" \
    --allow-extra-chr

head -10 "${PCA_DIR}/cohort_ids.pvar"

# Step 3: run PCA using computed frequencies and unique variant IDs
plink2 \
    --vcf "${INPUT_VCF}" \
    --set-all-var-ids '@:#:$r:$a' \
    --new-id-max-allele-len 100 \
    --read-freq "${PCA_DIR}/cohort_freq.afreq" \
    --pca 10 approx \
    --out "${PCA_DIR}/cohort_pca" \
    --allow-extra-chr \
    --threads 8

# END .........................................................................
