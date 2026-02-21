#!/usr/bin/env bash

# JU260117

# SLURM CONFIG ................................................................

#SBATCH --job-name=fastqc
#SBATCH --partition=nice
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=0-02:00:00
#SBATCH --output=logs/slurm-fastqc-%j.log

# README ......................................................................

# Instructions to run from 1_scripts/ directory
# for fq in ../2_data/fastq_trimmed/*.fastq.gz; do sbatch --export=FASTQ="$fq" 02_fastqc.q; done

# MODULES .....................................................................

set -euo pipefail

module load fastqc/0.12.1

# PATHS .......................................................................

# Root directory
PROJECT_ROOT="$(cd .. && pwd)"

# Input/output directories
FASTQ="${FASTQ:?FASTQ not found}"
OUTDIR="${PROJECT_ROOT}/3_qc/fastqc_trimmed"
mkdir -p "${OUTDIR}"

# RUN FASTQC ..................................................................
fastqc \
  --quiet \
  --outdir "${OUTDIR}" \
  "${FASTQ}"

# END .........................................................................
