#!/usr/bin/env bash

# JU260221

# SLURM CONFIG ................................................................

#SBATCH --job-name=vep_complete
#SBATCH --partition=cpu
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/slurm-vep-snps-%j.log

# README ......................................................................

# Run from 5_analysis/ directory:
# Updata input / output files for snps and indels
# sbatch 3_vep_annotation.q 

# MODULES .....................................................................

set -euo pipefail

module load miniconda3
source $(conda info --base)/etc/profile.d/conda.sh
conda activate gvcf_qc

# SETTINGS ....................................................................

PROJECT_ROOT="$(cd .. && pwd)"

# INPUT_VCF="${PROJECT_ROOT}/4_variants/filtered_finetuned/cohort.indels.filtered.vcf.gz"
# INPUT_VCF="${PROJECT_ROOT}/4_variants/filtered_finetuned/cohort.snps.filtered.vcf.gz"
INPUT_VCF="${PROJECT_ROOT}/4_variants/filtered_finetuned/cohort.filtered.vcf.gz"
OUTPUT_VCF="${PROJECT_ROOT}/4_variants/filtered_finetuned/cohort.filtered.vep.vcf.gz"
FASTA="/home/jurtasun/.vep/ovis_aries/116_ARS-UI_Ramb_v3.0/Ovis_aries.ARS-UI_Ramb_v3.0.dna.toplevel.fa.gz"

# VEP ANNOTATION ..............................................................

# Annotate SNPs with Ensembl VEP using local cache for sheep ARS-UI_Ramb_v3.0
# Synonyms flag to map NC_ chromosome names to cache numeric names
vep --cache --offline \
    --species ovis_aries \
    --assembly ARS-UI_Ramb_v3.0 \
    --synonyms ~/.vep/ovis_aries/116_ARS-UI_Ramb_v3.0/chr_synonyms.txt \
    --input_file "${INPUT_VCF}" \
    --output_file "${OUTPUT_VCF}" \
    --vcf \
    --compress_output bgzip \
    --everything \
    --fork 8 \
    --force_overwrite \
    --fasta "${FASTA}"

# Index output
bcftools index -t "${OUTPUT_VCF}"

# END .........................................................................
