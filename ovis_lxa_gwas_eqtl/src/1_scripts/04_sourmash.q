#!/usr/bin/env bash

# JU260213

# SLURM CONFIG ................................................................

#SBATCH --job-name=sourmash
#SBATCH --partition=cpu
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=0-04:00:00
#SBATCH --output=logs/slurm-sourmash-%j.log

# README  ......................................................................

# Instructions to run from 1_scripts/ directory
# for r1 in ../2_data/fastq_trimmed/*_R1.trimmed.fastq.gz; do sample=$(basename "$r1" _R1.trimmed.fastq.gz); sbatch --export=SAMPLE="$sample" 04_sourmash.q; done

# MODULES .....................................................................

set -euo pipefail

module load sourmash

# PATHS .......................................................................

PROJECT_ROOT="$(cd .. && pwd)"
OUT_DIR="${PROJECT_ROOT}/3_qc/sourmash"
mkdir -p "${OUT_DIR}"

set -euo pipefail

R1="${PROJECT_ROOT}/2_data/fastq_trimmed/${SAMPLE}_R1.trimmed.fastq.gz"
R2="${PROJECT_ROOT}/2_data/fastq_trimmed/${SAMPLE}_R2.trimmed.fastq.gz"

sourmash sketch dna \
    -p k=31,scaled=1000 \
    --name "${SAMPLE}" \
    -o "${OUT_DIR}/${SAMPLE}.sig" \
    "${R1}" "${R2}"

# Sourmash gather [...]

# END .........................................................................
