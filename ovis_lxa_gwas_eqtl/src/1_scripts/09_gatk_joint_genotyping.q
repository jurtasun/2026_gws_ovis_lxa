#!/usr/bin/env bash

# JU260221

# SLURM CONFIG ................................................................

#SBATCH --job-name=gatk_joint
#SBATCH --partition=cpu
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/slurm-gatk-joint-%j.log

# README ......................................................................

# Run from 1_scripts/ directory:
# sbatch 09_gatk_joint_genotyping.q

# MODULES .....................................................................

set -euo pipefail

module load gatk

# SETTINGS ....................................................................

set -euo pipefail

PROJECT_ROOT="$(cd .. && pwd)"

REF="${PROJECT_ROOT}/2_data/reference_genomes/Ovis_aries/ARS-UI_Ramb_v3.0/sequence/ARS-UI_Ramb_v3.0.fa"

GVCF_DIR="${PROJECT_ROOT}/4_variants/gvcf"
JOINT_DIR="${PROJECT_ROOT}/4_variants/joint"
mkdir -p "${JOINT_DIR}"

SAMPLE_MAP="${JOINT_DIR}/sample_map.txt"
GENOMICSDB="${JOINT_DIR}/cohort_db"
OUT_VCF="${JOINT_DIR}/cohort.raw.vcf.gz"

# PREPARE SAMPLE MAP ..........................................................

# Generate sample-name map required by GenomicsDBImport
ls ${GVCF_DIR}/*.g.vcf.gz | \
    awk -F'/' '{print $NF}' | \
    sed 's/.g.vcf.gz//' | \
    awk -v dir="${GVCF_DIR}" '{print $1 "\t" dir "/" $1 ".g.vcf.gz"}' \
    > "${SAMPLE_MAP}"

# JOINT GENOTYPING ............................................................

# Import per-sample GVCFs into GenomicsDB
gatk --java-options "-Xmx44G" GenomicsDBImport \
    --genomicsdb-workspace-path "${GENOMICSDB}" \
    --sample-name-map "${SAMPLE_MAP}" \
    --reader-threads 8

# Perform joint genotyping across all samples
gatk --java-options "-Xmx44G" GenotypeGVCFs \
    -R "${REF}" \
    -V gendb://"${GENOMICSDB}" \
    -O "${OUT_VCF}"

# END .........................................................................
