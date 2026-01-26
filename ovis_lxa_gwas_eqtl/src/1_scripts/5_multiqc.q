#!/usr/bin/env bash

# JU250117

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
# sbatch 5_multiqc.q

# MODULES .....................................................................

module load py-multiqc/1.15-jtstpap

# PATHS .......................................................................

# Root directory
PROJECT_ROOT="$(cd .. && pwd)"

# Input/output directories
QC_DIR="${PROJECT_ROOT}/3_qc/bwa"
OUTDIR="${PROJECT_ROOT}/3_qc/multiqc_bwa"
mkdir -p "${OUTDIR}"

# RUN MULTIQC .................................................................

# multiqc \
#	--outdir "${OUTDIR}" \
#	"${QC_DIR}"

multiqc \
	--outdir ../3_qc/multiqc_all \
	../3_qc/fastqc_raw \
	../3_qc/fastqc_trimmed \
	../3_qc/bwa


# END .........................................................................

