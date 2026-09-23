#!/usr/bin/env bash

# JU260221

# SLURM CONFIG ................................................................

#SBATCH --job-name=find_relevant
#SBATCH --partition=cpu
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/slurm_find_relevant-%j.log

# README ......................................................................

# Run from 5_analysis/ directory:
# Parse VEP and output json
# sbatch 8_submit_find_relevant_variants.q

# MODULES .....................................................................

set -euo pipefail

module load miniconda3
conda activate gvcf_qc
python 8_find_relevant_variants_main.py
