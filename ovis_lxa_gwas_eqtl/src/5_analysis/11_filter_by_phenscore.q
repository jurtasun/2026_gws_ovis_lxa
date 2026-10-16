#!/usr/bin/env bash

# JU260221

# SLURM CONFIG ................................................................

#SBATCH --job-name=phen_score
#SBATCH --partition=cpu
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=3-00:00:00
#SBATCH --output=logs/slurm_filter_phen_score-%j.log

# README ......................................................................

# Run from 5_analysis/ directory:
# Filter jsonl file to get subset of variants over a Phen_score threshold
# sbatch 10_filter_by_phenscore.q

# MODULES .....................................................................

set -euo pipefail

module load miniconda3
conda activate gvcf_qc
python 10_filter_by_phenscore.py
