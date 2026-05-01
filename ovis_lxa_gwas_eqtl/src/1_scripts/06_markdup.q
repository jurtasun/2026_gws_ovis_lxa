#!/usr/bin/env bash

# JU260213

# SLURM CONFIG ................................................................

#SBATCH --job-name=markdup
#SBATCH --partition=cpu
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=0-24:00:00
#SBATCH --output=logs/slurm-markdup-%j.log

# README ......................................................................

# Instructions to run from 1_scripts/ directory
# for bam in ../2_data/aligned/bwa_ARS-UI_Ramb_v3.0/*.sorted.bam; do sample=$(basename "$bam" .sorted.bam); sbatch --export=SAMPLE="$sample" 06_markdup.q; done

# MODULES .....................................................................

set -euo pipefail

module load samtools/1.19

# PATHS .......................................................................

PROJECT_ROOT="$(cd .. && pwd)"
IN_DIR="${PROJECT_ROOT}/2_data/aligned/bwa_ARS-UI_Ramb_v3.0"
OUT_DIR="${PROJECT_ROOT}/2_data/aligned/bwa_ARS-UI_Ramb_v3.0_markdup"
mkdir -p "${OUT_DIR}"

SAMPLE="${SAMPLE:?SAMPLE not found}"

IN_BAM="${IN_DIR}/${SAMPLE}.sorted.bam"
OUT_BAM="${OUT_DIR}/${SAMPLE}.sorted.markdup.bam"

# Skip if already completed
[[ -f "${OUT_BAM}" ]] && echo "${SAMPLE}: Markdup exists — skipping" && exit 0

echo "Starting duplicate marking for ${SAMPLE}"
echo "Input:  ${IN_BAM}"
echo "Output: ${OUT_BAM}"

# =================== DUPLICATE WORKFLOW =================

# 1. Name-sort
samtools sort -n \
  -@ "${SLURM_CPUS_PER_TASK}" \
  -m 1500M \
  -o "${OUT_DIR}/${SAMPLE}.namesort.bam" \
  "${IN_BAM}"

# 2. Fixmate (adds MC and ms tags)
samtools fixmate -m \
  -@ "${SLURM_CPUS_PER_TASK}" \
  "${OUT_DIR}/${SAMPLE}.namesort.bam" \
  "${OUT_DIR}/${SAMPLE}.fixmate.bam"

# 3. Coordinate sort again
samtools sort \
  -@ "${SLURM_CPUS_PER_TASK}" \
  -m 1500M \
  -o "${OUT_DIR}/${SAMPLE}.coordsort.bam" \
  "${OUT_DIR}/${SAMPLE}.fixmate.bam"

# 4. Mark duplicates
samtools markdup \
  -@ "${SLURM_CPUS_PER_TASK}" \
	# -d 2500 \ # physical distance (nm) specific for flowcell of machine (check with Nasertic)
  "${OUT_DIR}/${SAMPLE}.coordsort.bam" \
  "${OUT_BAM}"

# ======================= POST-QC ========================

samtools index "${OUT_BAM}"

samtools flagstat "${OUT_BAM}" \
  > "${OUT_DIR}/${SAMPLE}.markdup.flagstat.txt"

# ====================== CLEANUP =========================

rm "${OUT_DIR}/${SAMPLE}.namesort.bam"
rm "${OUT_DIR}/${SAMPLE}.fixmate.bam"
rm "${OUT_DIR}/${SAMPLE}.coordsort.bam"

echo "Duplicate marking complete for ${SAMPLE}"

# END .........................................................................
