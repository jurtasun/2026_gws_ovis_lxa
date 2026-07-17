#!/usr/bin/env bash

# JU260221

# SLURM CONFIG ................................................................

#SBATCH --job-name=gatk_filter
#SBATCH --partition=cpu
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=0-12:00:00
#SBATCH --output=logs/slurm-gatk-filter-%j.log

# README ......................................................................

# Run from 1_scripts/ directory:
# sbatch 10_gatk_variant_filtering.q

# MODULES .....................................................................

set -euo pipefail

module load gatk
module load bcftools

# SETTINGS ....................................................................

PROJECT_ROOT="$(cd .. && pwd)"

# REF="${PROJECT_ROOT}/2_data/reference_genomes/Ovis_aries/ARS-UI_Ramb_v3.0/sequence/ARS-UI_Ramb_v3.0.fa"
REF="/home/jurtasun/mnt/storage/bioinformatics/users/jurtasun/external/2026/2026_gws_ovis_lxa/2_data/reference_genomes/Ovis_aries/ARS-UI_Ramb_v3.0/sequence/ARS-UI_Ramb_v3.0.fa"
JOINT_DIR="${PROJECT_ROOT}/4_variants/joint"
FILTER_DIR="${PROJECT_ROOT}/4_variants/filtered_finetuned"
mkdir -p "${FILTER_DIR}"

TMPDIR_SORT="${FILTER_DIR}/tmp"
mkdir -p "${TMPDIR_SORT}"

RAW_VCF="${JOINT_DIR}/cohort.raw.vcf.gz"
SNP_VCF="${FILTER_DIR}/cohort.snps.vcf.gz"
INDEL_VCF="${FILTER_DIR}/cohort.indels.vcf.gz"

SNP_FILTERED="${FILTER_DIR}/cohort.snps.filtered.vcf.gz"
INDEL_FILTERED="${FILTER_DIR}/cohort.indels.filtered.vcf.gz"

FINAL_VCF="${FILTER_DIR}/cohort.filtered.vcf.gz"

# FAIL EARLY ...................................................................

[[ -f "$RAW_VCF" ]] || { echo "Missing raw cohort VCF"; exit 1; }

# SPLIT SNPs AND INDELs .......................................................

gatk SelectVariants \
    -R "${REF}" \
    -V "${RAW_VCF}" \
    --select-type-to-include SNP \
    -O "${SNP_VCF}"

gatk SelectVariants \
    -R "${REF}" \
    -V "${RAW_VCF}" \
    --select-type-to-include INDEL \
    -O "${INDEL_VCF}"

# HARD FILTERING SNPs .........................................................

# V1 no hard filters applied

# gatk VariantFiltration \
#     -R "${REF}" \
#     -V "${SNP_VCF}" \
#     -O "${SNP_FILTERED}" \
#     --filter-name "QD_lt_2" --filter-expression "QD < 2.0" \
#     --filter-name "FS_gt_60" --filter-expression "FS > 60.0" \
#     --filter-name "MQ_lt_40" --filter-expression "MQ < 40.0" \
#     --filter-name "MQRankSum_lt_-12.5" --filter-expression "MQRankSum < -12.5" \
#     --filter-name "ReadPosRankSum_lt_-8" --filter-expression "ReadPosRankSum < -8.0"

# V2 HARD FILTERING SNPs (thresholds refined from QC inspection of distributions)
# MQ>=50, QD>=5, SOR<=2.5 tightened from defaults based on observed distributions

gatk VariantFiltration \
    -R "${REF}" \
    -V "${SNP_VCF}" \
    -O "${SNP_FILTERED}" \
    --filter-name "QD_lt_5"            --filter-expression "QD < 5.0" \
    --filter-name "FS_gt_60"           --filter-expression "FS > 60.0" \
    --filter-name "SOR_gt_2.5"         --filter-expression "SOR > 2.5" \
    --filter-name "MQ_lt_50"           --filter-expression "MQ < 50.0" \
    --filter-name "MQRankSum_lt_-12.5" --filter-expression "MQRankSum < -12.5" \
    --filter-name "ReadPosRankSum_lt_-8" --filter-expression "ReadPosRankSum < -8.0"

# HARD FILTERING INDELs .......................................................

# V1 no hard filters applied

# gatk VariantFiltration \
#     -R "${REF}" \
#     -V "${INDEL_VCF}" \
#     -O "${INDEL_FILTERED}" \
#     --filter-name "QD_lt_2" --filter-expression "QD < 2.0" \
#     --filter-name "FS_gt_200" --filter-expression "FS > 200.0" \
#     --filter-name "ReadPosRankSum_lt_-20" --filter-expression "ReadPosRankSum < -20.0"

# V2 HARD FILTERING INDELs (thresholds refined from QC inspection of distributions)
# MQ>=50, QD>=5, SOR<=3 tightened from defaults based on observed distributions

gatk VariantFiltration \
    -R "${REF}" \
    -V "${INDEL_VCF}" \
    -O "${INDEL_FILTERED}" \
    --filter-name "QD_lt_5"              --filter-expression "QD < 5.0" \
    --filter-name "FS_gt_200"            --filter-expression "FS > 200.0" \
    --filter-name "SOR_gt_3"             --filter-expression "SOR > 3.0" \
    --filter-name "MQ_lt_50"             --filter-expression "MQ < 50.0" \
    --filter-name "ReadPosRankSum_lt_-20" --filter-expression "ReadPosRankSum < -20.0"


# MERGE BACK AND REMOVE FILTERED SITES ........................................

# bcftools concat -a "${SNP_FILTERED}" "${INDEL_FILTERED}" -Oz -o "${FINAL_VCF}"

# MERGE BACK AND REMOVE FILTERED SITES ........................................

bcftools concat -a "${SNP_FILTERED}" "${INDEL_FILTERED}" \
    | bcftools sort -T "${TMPDIR_SORT}" \
    | bcftools filter --set-GTs . --include 'FMT/GQ >= 20 & FMT/DP >= 5' \
    | bcftools view --apply-filters PASS --min-ac 1 \
    -Oz -o "${FINAL_VCF}"

bcftools index -t "${FINAL_VCF}"

# END .........................................................................
