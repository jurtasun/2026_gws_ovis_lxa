#!/usr/bin/env bash
  
# JU260221

# SLURM CONFIG ................................................................

#SBATCH --job-name=phen_score_plotter
#SBATCH --partition=hmem
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=0-12:00:00
#SBATCH --output=logs/slurm-phen-score-plotter-%j.log

# README ......................................................................

# Run from 5_analysis/ directory:
# sbatch 9_plot_phen_score.q

# MODULES .....................................................................

set -euo pipefail

module load miniconda3
conda activate gvcf_qc

# SETTINGS ....................................................................

python 9_plot_phen_score.py \
    --jsonl variants_phen_score.jsonl.gz \
    --out variants_visualization/phen_score_hist.png
    