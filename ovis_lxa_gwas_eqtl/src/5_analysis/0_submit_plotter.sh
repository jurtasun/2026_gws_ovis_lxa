#!/usr/bin/env bash
  
# JU260221

# SLURM CONFIG ................................................................

#SBATCH --job-name=qc_plotter
#SBATCH --partition=hmem
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=128G
#SBATCH --time=0-12:00:00
#SBATCH --output=logs/slurm-filtered-plotter-%j.log

# README ......................................................................

# Run from 5_analysis/ directory:
# sbatch 0_submit_plotter.q

# MODULES .....................................................................

set -euo pipefail

module load miniconda3
conda activate gvcf_qc

# SETTINGS ....................................................................

python 2_visualize_filtered_data.py
