#!/usr/bin/env bash

# JU260221

# SLURM CONFIG ................................................................

#SBATCH --job-name=gatk_joint
#SBATCH --partition=cpu
#SBATCH --qos=qos_batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/slurm-gatk-joint-%j.log

# README ......................................................................

# Run from 1_scripts/ directory:
# sbatch 09_gatk_joint_genotyping.q

set -euo pipefail

module load gatk

# SETTINGS ....................................................................

# Reference and basic paths
PROJECT_ROOT="$(cd .. && pwd)"
REF="${PROJECT_ROOT}/2_data/reference_genomes/Ovis_aries/ARS-UI_Ramb_v3.0/sequence/ARS-UI_Ramb_v3.0.fa"
GVCF_DIR="${PROJECT_ROOT}/4_variants/gvcf"
JOINT_DIR="${PROJECT_ROOT}/4_variants/joint"
mkdir -p "${JOINT_DIR}"

# Generate intervals list from reference (all chromosomes/scaffolds from reference header; for GATK to know which regions to process)
INTERVALS="${JOINT_DIR}/intervals.list"
# grep "^>" "${REF}" | awk '{print $1}' | sed 's/>//' > "${INTERVALS}" # keep both NC and NW as intervals
grep "^>" "${REF}" | grep "chromosome\|mitochondrion" | awk '{print $1}' | sed 's/>//' > "${INTERVALS}" # keep only known chromosomes NC

# Generate sample map and cohort
SAMPLE_MAP="${JOINT_DIR}/sample_map.txt" # tab-separated file mapping sample names to their GVCF paths, required by GenomicsDBImport
GENOMICSDB="${JOINT_DIR}/cohort_db" # path where the GenomicsDB database will be created
OUT_VCF="${JOINT_DIR}/cohort.raw.vcf.gz" # final output multi-sample raw VCF

# PREPARE SAMPLE MAP ..........................................................

# Generate sample-name map required by GenomicsDBImport
ls ${GVCF_DIR}/*.g.vcf.gz | \
    awk -F'/' '{print $NF}' | \
    sed 's/.g.vcf.gz//' | \
    awk -v dir="${GVCF_DIR}" '{print $1 "\t" dir "/" $1 ".g.vcf.gz"}' \
    > "${SAMPLE_MAP}"

# JOINT GENOTYPING ............................................................

# Skip if GenomicsDB already exists (avoids overwrite on resubmission)
if [[ ! -d "$GENOMICSDB" ]]; then
    # Import per-sample GVCFs into GenomicsDB (requires intervals to define genomic scope)
    gatk --java-options "-Xmx60G" GenomicsDBImport \
        --genomicsdb-workspace-path "${GENOMICSDB}" \
        --sample-name-map "${SAMPLE_MAP}" \
        --intervals "${INTERVALS}" \
        --reader-threads 8
else
    echo "GenomicsDB exists, skipping import"
fi

# Perform joint genotyping across all samples
gatk --java-options "-Xmx60G" GenotypeGVCFs \
    -R "${REF}" \
    -V gendb://"${GENOMICSDB}" \
    -O "${OUT_VCF}"

# END .........................................................................
