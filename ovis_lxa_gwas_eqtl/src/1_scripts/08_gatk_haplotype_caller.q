#!/usr/bin/env bash

# JU260221

# SLURM CONFIG ................................................................

#SBATCH --job-name=gatk_hc
#SBATCH --partition=cpu
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=1-12:00:00
#SBATCH --output=logs/slurm-gatk-hc-%j.log

# README ......................................................................

# Run from 1_scripts/ directory:
# for bam in ../2_data/aligned/bwa_ARS-UI_Ramb_v3.0_markdup/*.sorted.markdup.bam; do sample=$(basename "$bam" .sorted.markdup.bam); sbatch --export=SAMPLE="$sample" 08_gatk_haplotype_caller.q; done

# MODULES .....................................................................

set -euo pipefail

module load gatk
module load samtools

# SETTINGS ....................................................................

set -euo pipefail

PROJECT_ROOT="$(cd .. && pwd)"

REF="${PROJECT_ROOT}/2_data/reference_genomes/Ovis_aries/ARS-UI_Ramb_v3.0/sequence/ARS-UI_Ramb_v3.0.fa"
BAM="${PROJECT_ROOT}/2_data/aligned/bwa_ARS-UI_Ramb_v3.0_markdup/${SAMPLE}.sorted.markdup.bam"

OUT_DIR="${PROJECT_ROOT}/4_variants/gvcf"
mkdir -p "${OUT_DIR}"

OUT_GVCF="${OUT_DIR}/${SAMPLE}.g.vcf.gz"

# VARIANT CALLING .............................................................

# Fail early if input BAM or reference genome file is missing
[[ -f "$BAM" ]] || { echo "Missing BAM for $SAMPLE"; exit 1; }
[[ -f "$REF" ]] || { echo "Missing reference"; exit 1; }

# VCF stands for Variant Call Format, a standardized text format for storing genomic variant information (SNPs, indels, genotypes, annotations)
gatk --java-options "-Xmx28G" HaplotypeCaller \
    -R "${REF}" \
    -I "${BAM}" \
    -O "${OUT_GVCF}" \
    -ERC GVCF \
    --native-pair-hmm-threads 8

# END .........................................................................
