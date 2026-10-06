#!/usr/bin/env bash

# JU260221

# SLURM CONFIG ................................................................

#SBATCH --job-name=phen_score
#SBATCH --partition=cpu
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH --output=logs/slurm_phen_score-%j.log

# README ......................................................................

# Run from 5_analysis/ directory:
# Parse VEP and output json
# sbatch 8_submit_variant_phen_scores_to_jsonl.q

# MODULES .....................................................................

set -euo pipefail

module load miniconda3
conda activate gvcf_qc
python 8_variant_phen_scores_to_jsonl_main.py
