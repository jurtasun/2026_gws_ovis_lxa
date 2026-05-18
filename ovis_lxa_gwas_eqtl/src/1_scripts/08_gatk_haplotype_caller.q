#!/usr/bin/env bash

# JU260221

# SLURM CONFIG ................................................................

#SBATCH --job-name=gatk_hc
#SBATCH --partition=cpu
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=36G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/slurm-gatk-hc-%j.log

# README ......................................................................

# Run from 1_scripts/ directory:
# for bam in ../2_data/aligned/bwa_ARS-UI_Ramb_v3.0_markdup/*.sorted.markdup.bam; do sample=$(basename "$bam" .sorted.markdup.bam); sbatch --export=SAMPLE="$sample" 08_gatk_haplotype_caller.q; done

# MODULES .....................................................................

set -euo pipefail

module load gatk
module load samtools

# SETTINGS ....................................................................

PROJECT_ROOT="$(cd .. && pwd)"

REF="${PROJECT_ROOT}/2_data/reference_genomes/Ovis_aries/ARS-UI_Ramb_v3.0/sequence/ARS-UI_Ramb_v3.0.fa"
BAM="${PROJECT_ROOT}/2_data/aligned/bwa_ARS-UI_Ramb_v3.0_markdup/${SAMPLE}.sorted.markdup.bam"

OUT_DIR="${PROJECT_ROOT}/4_variants/gvcf"
mkdir -p "${OUT_DIR}"

OUT_GVCF="${OUT_DIR}/${SAMPLE}.g.vcf.gz"

# Skip if present
[[ -f "$OUT_GVCF" ]] && { echo "Output exists, skipping $SAMPLE"; exit 0; }

# TMPDIR_LOCAL="${TMPDIR:-/tmp}/${SAMPLE}_hc" # default tmpdir on scratch, no space enough
TMPDIR_LOCAL="${OUT_DIR}/${SAMPLE}_hc_tmp" # directly on outdir
mkdir -p "$TMPDIR_LOCAL"

# Always clean up on exit (free space regardless of success or failure)
trap 'rm -rf "$TMPDIR_LOCAL" "$TMP_GVCF"' EXIT

# TMP_GVCF="${TMPDIR_LOCAL}/${SAMPLE}.g.vcf.gz" # default tmpdir is scratch, no space enough
TMP_GVCF="${OUT_DIR}/${SAMPLE}.g.vcf.gz.tmp.gz" # directly on outdir

# VARIANT CALLING .............................................................

# Fail early if input BAM or reference genome file is missing
[[ -f "$BAM" ]] || { echo "Missing BAM for $SAMPLE"; exit 1; }
[[ -f "$REF" ]] || { echo "Missing reference"; exit 1; }

# Check BAM integrity
samtools quickcheck -v "$BAM" || { echo "Corrupt BAM for $SAMPLE"; exit 1; }

# VCF stands for Variant Call Format, a standardized text format for storing genomic variant information (SNPs, indels, genotypes, annotations)
gatk --java-options "-Xmx30G" HaplotypeCaller \
    -R "${REF}" \
    -I "${BAM}" \
    -O "${TMP_GVCF}" \
    -ERC GVCF \
    --native-pair-hmm-threads 8 \
    --tmp-dir "$TMPDIR_LOCAL"

# VALIDATION ..................................................................

# Validate output (fail if truncated)
gunzip -t "${TMP_GVCF}" || { echo "Corrupt GVCF for $SAMPLE"; exit 1; }

# Move to final location only if valid
mv "${TMP_GVCF}" "${OUT_GVCF}"

# END .........................................................................
