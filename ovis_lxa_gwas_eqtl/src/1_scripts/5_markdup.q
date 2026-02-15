#!/usr/bin/env bash

# JU260213

# SLURM CONFIG ................................................................

#SBATCH --job-name=bwa
#SBATCH --partition=cpu
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=0-24:00:00
#SBATCH --output=logs/slurm-bwa-%j.log

# README ......................................................................

# Instructions to run from 1_scripts/ directory
# for bam in ../2_data/aligned/bwa_ARS-UI_Ramb_v2.0/*.sorted.bam; do sample=$(basename "$bam" .sorted.bam); sbatch --export=SAMPLE="$sample" 6_markdup.q; done

# MODULES .....................................................................

module load bwa/0.7.17
module load samtools/1.19

# PATHS .......................................................................

# Root directory
PROJECT_ROOT="$(cd .. && pwd)"

# Reference
REF="${PROJECT_ROOT}/2_data/reference_genomes/Ovis_aries/ARS-UI_Ramb_v2.0/index/bwa/ARS-UI_Ramb_v2.0.fa.gz"

# Inputs
R1="${R1:?R1 not found}"
R2="${R2:?R2 not found}"
SAMPLE="${SAMPLE:?SAMPLE not found}"

# Outputs
OUT_BAM="${PROJECT_ROOT}/2_data/aligned/bwa_ARS-UI_Ramb_v2.0"
OUT_LOG="${PROJECT_ROOT}/3_qc/bwa_ARS-UI_Ramb_v2.0"
mkdir -p "${OUT_BAM}" "${OUT_LOG}"

# RUN BWA ..................................................................

set -euo pipefail

# BWA-MEM: align paired-end reads to the reference genome
bwa mem \
  -t "${SLURM_CPUS_PER_TASK}" \
  -R "@RG\tID:${SAMPLE}\tSM:${SAMPLE}\tPL:ILLUMINA" \
  "${REF}" \
  "${R1}" \
  "${R2}" |

# Samtools sort: convert SAM to coordinate-sorted BAM
samtools sort \
  -@ 4 \
  -m 1G \
  -T "${OUT_BAM}/${SAMPLE}.tmp" \
  -o "${OUT_BAM}/${SAMPLE}.sorted.bam"

# Index the BAM for random access
samtools index "${OUT_BAM}/${SAMPLE}.sorted.bam"

# BASIC STATS ................................................................

samtools flagstat \
  "${OUT_BAM}/${SAMPLE}.sorted.bam" \
  > "${OUT_LOG}/${SAMPLE}.flagstat.txt"

# END .........................................................................


