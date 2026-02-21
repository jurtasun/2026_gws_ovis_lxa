#!/usr/bin/env bash

# JU2026213

# SLURM CONFIG ................................................................

#SBATCH --job-name=multiqc
#SBATCH --partition=nice
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=0-01:00:00
#SBATCH --output=logs/slurm-multiqc-%j.log

# README ......................................................................

# Instructions to run from 1_scripts/ directory
# sbatch 07_multiqc.q

# MODULES .....................................................................

set -euo pipefail

module load py-multiqc/1.15-jtstpap

# PATHS .......................................................................

# Root directory
PROJECT_ROOT="$(cd .. && pwd)"

# Input/output directories
QC_DIR="${PROJECT_ROOT}/3_qc/fastqc_trimmed"
ALIGNMENT_DIR="${PROJECT_ROOT}/3_qc/bwa_ARS-UI_Ramb_v2.0"
OUTDIR="${PROJECT_ROOT}/3_qc/multiqc_ARS-UI_Ramb_v2.0"
mkdir -p "${OUTDIR}"

# RUN MULTIQC .................................................................

# multiqc \
#	--outdir "${OUTDIR}" \
#	"${QC_DIR}"

multiqc \
	--outdir "${OUTDIR}" \
	"${QC1_DIR}" \
	"${QC_ALIGNMENT_DIR}" \
	--interactive

# END .........................................................................
