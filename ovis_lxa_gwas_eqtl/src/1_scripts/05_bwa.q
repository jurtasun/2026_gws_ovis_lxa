#!/usr/bin/env bash

# JU260117

# SLURM CONFIG ................................................................

#SBATCH --job-name=bwa
#SBATCH --partition=cpu
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=0-48:00:00
#SBATCH --output=logs/slurm-bwa-%j.log

# README ......................................................................

# Instructions to run from 1_scripts/ directory
# for r1 in ../2_data/fastq_trimmed/*_R1.trimmed.fastq.gz; do r2="${r1/_R1.trimmed.fastq.gz/_R2.trimmed.fastq.gz}"; sample="$(basename "$r1" _R1.trimmed.fastq.gz)"; out="../2_data/aligned/bwa_ARS-UI_Ramb_v3.0/${sample}.sorted.bam"; [[ -f "$out" ]] && echo "$sample already done — skipping" || sbatch --export=SAMPLE="$sample",R1="$r1",R2="$r2" 05_bwa.q; done

# MODULES .....................................................................

set -euo pipefail

module load bwa/0.7.17
module load samtools/1.19

# PATHS .......................................................................

# Root directory
PROJECT_ROOT="$(cd .. && pwd)"

# Reference
REF="${PROJECT_ROOT}/2_data/reference_genomes/Ovis_aries/ARS-UI_Ramb_v3.0/index/bwa/ARS-UI_Ramb_v3.0.fa.gz"

# Inputs
R1="${R1:?R1 not found}"
R2="${R2:?R2 not found}"
SAMPLE="${SAMPLE:?SAMPLE not found}"

# Outputs
OUT_BAM="${PROJECT_ROOT}/2_data/aligned/bwa_ARS-UI_Ramb_v3.0"
OUT_LOG="${PROJECT_ROOT}/3_qc/bwa"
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
  -m 2G \
  -T "${OUT_BAM}/${SAMPLE}.tmp" \
  -o "${OUT_BAM}/${SAMPLE}.sorted.bam"

# Index the BAM for random access
samtools index "${OUT_BAM}/${SAMPLE}.sorted.bam"

# BASIC STATS ................................................................

samtools flagstat \
  "${OUT_BAM}/${SAMPLE}.sorted.bam" \
  > "${OUT_LOG}/${SAMPLE}.flagstat.txt"

# END .........................................................................
