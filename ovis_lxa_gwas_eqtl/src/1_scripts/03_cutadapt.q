#!/usr/bin/env bash

# JU260117

# SLURM CONFIG ................................................................

#SBATCH --job-name=cutadapt
#SBATCH --partition=nice
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=2G
#SBATCH --time=0-02:00:00
#SBATCH --output=logs/slurm-cutadapt-%j.log

# README ......................................................................

# Instructions to run from 1_scripts/ directory
# for r1 in ../2_data/fastq_raw/*_R1_001.fastq.gz; do r2="${r1/_R1_/_R2_}"; sample="$(basename "$r1" _R1_001.fastq.gz)"; sbatch --export=SAMPLE="$sample",R1="$r1",R2="$r2" 03_cutadapt.q; done

# MODULES .....................................................................

set -euo pipefail

module load py-cutadapt/4.7

# PATHS .......................................................................

# Root directory
PROJECT_ROOT="$(cd .. && pwd)"

# Input/output directories
R1="${R1:?R1 not found}"
R2="${R2:?R2 not found}"
SAMPLE="${SAMPLE:?SAMPLE not found}"
OUT_FASTQ="${PROJECT_ROOT}/2_data/fastq_trimmed/"
OUT_LOG="${PROJECT_ROOT}/3_qc/fastqcutadapt"
mkdir -p "${OUT_FASTQ}" "${OUT_LOG}"

# RUN CUTADAPT ................................................................

cutadapt \
  -j "${SLURM_CPUS_PER_TASK}" \
  -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
  -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
  -n 1 \
  -m 31 \
  --max-n 0 \
  --nextseq-trim 20 \ # polyG as garbage and cut it off
  # -q 20 # generic quality
  -o "${OUT_FASTQ}/${SAMPLE}_R1.trimmed.fastq.gz" \
  -p "${OUT_FASTQ}/${SAMPLE}_R2.trimmed.fastq.gz" \
  "${R1}" \
  "${R2}" \
  > "${OUT_LOG}/${SAMPLE}.cutadapt.log"

# END .........................................................................
