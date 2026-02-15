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

# README 

# for bam in ../2_data/aligned/bwa_markdup/*.markdup.bam; do sample=$(basename "$bam" .markdup.bam); sbatch --export=SAMPLE="$sample" 6_sourmash.q; done


# MODULES .....................................................................

module load sourmash

# PATHS .......................................................................

PROJECT_ROOT="$(cd .. && pwd)"

IN_BAM="${PROJECT_ROOT}/2_data/aligned/bwa_markdup/${SAMPLE}.markdup.bam"

OUT_DIR="${PROJECT_ROOT}/3_qc/sourmash"
mkdir -p "${OUT_DIR}"

set -euo pipefail

# Extract reads and compute MinHash sketch
samtools fastq "${IN_BAM}" | \
    sourmash sketch dna \
        -p k=31,scaled=1000 \
        -o "${OUT_DIR}/${SAMPLE}.sig" \
        -

# Optional: compute stats
sourmash sig describe "${OUT_DIR}/${SAMPLE}.sig" \
    > "${OUT_DIR}/${SAMPLE}.sourmash.txt"

