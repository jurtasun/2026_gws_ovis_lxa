#!/usr/bin/env python3

"""
6_summarize_annotations_by_group.q.py

Compares VEP variant consequences between high (+) and low (-) milk yield sheep.
For each variant in the VEP-annotated VCF, checks which samples carry the alternate
allele, groups them by milk yield phenotype, and compares consequence type frequencies.

Usage:
    python 6_summarize_annotations_by_group.py \
        --vcf ../4_variants/filtered_finetuned/cohort.filtered.vep.vcf.gz \
        --dict ../documentation/00_parsing_dict_ids.txt \
        --out_dir vep_qc
"""



# Import libraries ................................................................................

import os
import gzip
import argparse
import subprocess
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from collections import Counter, defaultdict



# Functions .......................................................................................

def load_phenotype_dict(dict_path):
    """
    Load sample phenotype dict mapping BEZ IDs to milk yield group (+/-).
    Returns dict: {BEZ_id: '+'|'-'}
    """
    phenotype = {}
    with open(dict_path) as f:
        for line in f:
            parts = line.strip().split(",")
            if len(parts) >= 3:
                bez_id = parts[1].strip() # e.g. BEZ3615
                group  = parts[2].strip() # + or -
                phenotype[bez_id] = group
    return phenotype


def match_vcf_samples(vcf_samples, phenotype):
    """
    Match VCF sample names (e.g. OV-BEZ3615_S60) to phenotype dict keys (e.g. BEZ3615).
    Returns dict: {vcf_sample_name: '+'|'-'}
    """
    sample_group = {}
    for s in vcf_samples:
        # strip OV- prefix and _S## suffix
        bez = s.replace("OV-", "").split("_")[0]   # OV-BEZ3615_S60 -> BEZ3615
        if bez in phenotype:
            sample_group[s] = phenotype[bez]
        else:
            print(f"WARNING: sample {s} (parsed as {bez}) not found in dict")
    return sample_group


def get_primary_consequence(csq_field):
    """
    Extract the most severe consequence from the CSQ INFO field.
    CSQ is pipe-separated per transcript; take the first transcript's consequence (field index 1).
    Returns consequence string or 'unknown'.
    """
    if "CSQ=" not in csq_field:
        return "unknown"
    csq_str = csq_field.split("CSQ=")[1].split(";")[0]
    first_entry = csq_str.split(",")[0]
    fields = first_entry.split("|")
    if len(fields) > 1:
        return fields[1]
    return "unknown"


def has_alt_allele(gt):
    """
    Returns True if the genotype carries at least one alternate allele.
    Handles phased (|) and unphased (/) genotypes. Missing (.) returns False.
    """
    gt = gt.split(":")[0] # take GT field only
    alleles = gt.replace("|", "/").split("/")
    return any(a not in ("0", ".") for a in alleles)





def stream_and_count(vcf_path, sample_group):
    """
    Stream VEP VCF line by line, count consequence types per individual sample.
    Returns dict: {sample_name: Counter of consequences}
    """
    counts_per_sample = {s: Counter() for s in sample_group}
    vcf_samples = []

    # For toy filtered VCF
    # proc = subprocess.Popen(
    #     f"cat {vcf_path}", shell = True, stdout = subprocess.PIPE, stderr = subprocess.PIPE, text = True
    # )

    # For real filtered VCF
    proc = subprocess.Popen(
        f"zcat {vcf_path}", shell = True, stdout = subprocess.PIPE, stderr = subprocess.PIPE, text = True
    )

    for line in proc.stdout:
        if line.startswith("#CHROM"):
            cols = line.strip().split("\t")
            vcf_samples = cols[9:]
            sample_idx = {s: i for i, s in enumerate(vcf_samples)}
            continue

        if line.startswith("#"):
            continue

        cols = line.strip().split("\t")
        if len(cols) < 10:
            continue

        info   = cols[7]
        gts    = cols[9:]
        conseq = get_primary_consequence(info)

        # count per sample if that sample carries the alt allele
        for sample, group in sample_group.items():
            if sample in sample_idx:
                i = sample_idx[sample]
                if i < len(gts) and has_alt_allele(gts[i]):
                    counts_per_sample[sample][conseq] += 1

    proc.wait()
    return counts_per_sample


def save_counts(counts_per_sample, sample_group, out_path):
    rows = []
    for sample, counter in counts_per_sample.items():
        for conseq, count in counter.items():
            rows.append({
                "sample": sample,
                "group": sample_group[sample],
                "consequence": conseq,
                "count": count
            })
    pd.DataFrame(rows).to_csv(out_path, sep="\t", index=False)
    print(f"Saved: {out_path}")


# Main ........................................................................

def main():

    # Parse arguments
    parser = argparse.ArgumentParser()
    parser.add_argument("--vcf", required = True, help = "VEP-annotated VCF (gzipped)")
    parser.add_argument("--dict", required = True, help = "Sample phenotype dict (CSV)")
    parser.add_argument("--out_dir", required = True, help = "Output directory")
    args = parser.parse_args()

    # Create output directory
    os.makedirs(args.out_dir, exist_ok = True)

    # Load phenotype mapping
    print("Loading phenotype dict ...")
    phenotype = load_phenotype_dict(args.dict)
    print(f"  {sum(v=='+' for v in phenotype.values())} high yield (+) samples")
    print(f"  {sum(v=='-' for v in phenotype.values())} low yield (-) samples")

    print(phenotype)

    # Match VCF sample names to phenotype: get sample names VCF header

    # For toy filtered VCF
    # result = subprocess.run(
    #     f"cat {args.vcf} | grep '^#CHROM' | head -1", shell = True, capture_output = True, text = True
    # ) 
    
    # For real filtered VCF
    result = subprocess.run(
        f"zcat {args.vcf} | grep '^#CHROM' | head -1", shell = True, capture_output = True, text = True
    )

    vcf_header_samples = result.stdout.strip().split("\t")[9:]
    sample_group = match_vcf_samples(vcf_header_samples, phenotype)
    print(f"  Matched {len(sample_group)} samples to phenotype")

    # Stream VCF and count consequences per group
    print("Streaming VCF and counting consequences ...")
    counts_per_sample = stream_and_count(args.vcf, sample_group)
    save_counts(counts_per_sample, sample_group, os.path.join(args.out_dir, "consequence_counts_by_sample.tsv"))

    print("Done.")


if __name__ == "__main__":
    main()
