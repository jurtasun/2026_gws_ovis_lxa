#!/usr/bin/env bash
#SBATCH --job-name=vep-sample-split
#SBATCH --partition=hmem
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=0-06:00:00
#SBATCH --output=logs/slurm-vep-sample-split-%j.log

set -euo pipefail
module load miniconda3
source $(conda info --base)/etc/profile.d/conda.sh
conda activate gvcf_qc

python 6_summarize_annotations_by_group.py \
    --vcf ../4_variants/filtered_finetuned/cohort.filtered.vep.vcf.gz \
    --dict ../documentation/00_parsing_dict_ids.txt \
    --out_dir vep_qc
