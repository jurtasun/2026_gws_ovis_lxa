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

# # Step 1: LD pruning — remove correlated SNPs to avoid inflating PCA with redundant signal
# plink2 \
#     --vcf "${INPUT_VCF}" \
#     --indep-pairwise 50 10 0.1 \
#     --out "${PCA_DIR}/cohort_pruned" \
#     --allow-extra-chr \
#     --threads 8

# # Step 2: Run PCA on LD-pruned SNPs, retain top 10 principal components
# plink2 \
#     --vcf "${INPUT_VCF}" \
#     --extract "${PCA_DIR}/cohort_pruned.prune.in" \
#     --pca 10 \
#     --out "${PCA_DIR}/cohort_pca" \
#     --allow-extra-chr \
#     --threads 8

plink2 \
    --vcf "${INPUT_VCF}" \
    --pca 10 approx \
    --out "${PCA_DIR}/cohort_pca" \
    --allow-extra-chr \
    --threads 8

# END .........................................................................
