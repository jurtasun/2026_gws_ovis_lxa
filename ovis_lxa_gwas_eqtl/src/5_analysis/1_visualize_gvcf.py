#!/usr/bin/env python3

"""
plot_gvcf_qc.py

For each sample GVCF, produces two plots:
  1. Bar plot of nucleotide fractions in REF and ALT columns (variant sites only)
  2. Mutation spectrum bar plot (SNP substitution types, e.g. A>C, C>T ...)

Usage:
    python plot_gvcf_qc.py --gvcf_dir ../4_variants/gvcf --out_dir 1_gvcf_qc
"""

# Import libraries ............................................................

import os
import argparse
import subprocess
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from collections import Counter


# Constants ...................................................................

# The four DNA bases; all variant calls should use only these
BASES = ["A", "C", "G", "T"]

# All 12 possible single-base substitutions (SNP types)
SNP_TYPES = [
        "A>C", "A>G", "A>T",
        "C>A", "C>G", "C>T",
        "G>A", "G>C", "G>T",
        "T>A", "T>C", "T>G"]

# Transitions: substitutions between chemically similar bases (purine<>purine, pyrimidine<>pyrimidine)
# Expected to dominate in real data (~Ti/Tv > 2.0 for WGS); enrichment for transversions suggests errors
TRANSITIONS = {"A>G", "G>A", "C>T", "T>C"}


# Functions ...................................................................

def stream_and_count(gvcf_path):
    """
    Stream bcftools output line by line and count directly without storing pairs.
    Avoids accumulating millions of tuples in memory for large GVCFs.
    """
    ref_counts = Counter()
    alt_counts = Counter()
    snp_types  = Counter()

    proc = subprocess.Popen(
        f"bcftools view -v snps,indels {gvcf_path} | bcftools query -f '%REF\\t%ALT\\n'",
        shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
    )

    for line in proc.stdout:
        parts = line.strip().split("\t")
        if len(parts) != 2:
            continue
        ref = parts[0].upper()
        alt = parts[1].upper()

        # strip <NON_REF> from multi-allelic ALT fields
        alts = [a for a in alt.split(",") if a != "<NON_REF>"]
        if not alts:
            continue

        # count REF base
        if ref in BASES:
            ref_counts[ref] += 1

        # count ALT bases and SNP substitution type
        for a in alts:
            if a in BASES:
                alt_counts[a] += 1
                if ref in BASES and len(ref) == 1 and len(a) == 1:
                    snp_types[f"{ref}>{a}"] += 1

    proc.wait()
    if proc.returncode != 0:
        raise RuntimeError(f"bcftools failed for {gvcf_path}:\n{proc.stderr.read()}")

    return ref_counts, alt_counts, snp_types

# Plot 1 : nucleotide fractions ...............................................

def plot_nucleotide_fractions(ref_counts, alt_counts, sample, out_path):

    """
    Compare the base composition of REF vs ALT alleles at variant sites.
    A healthy genome should show roughly equal REF and ALT base frequencies,
    reflecting the underlying GC content of the reference genome.
    Strong deviations may indicate strand bias or systematic sequencing errors.
    """

    fig, ax = plt.subplots(figsize=(7, 5))

    # normalise to fractions so samples with different variant counts are comparable
    ref_total = sum(ref_counts[b] for b in BASES) or 1
    alt_total = sum(alt_counts[b] for b in BASES) or 1

    ref_fracs = [ref_counts[b] / ref_total for b in BASES]
    alt_fracs = [alt_counts[b] / alt_total for b in BASES]

    x = np.arange(len(BASES))
    w = 0.35

    colors_ref = ["#4C72B0", "#55A868", "#C44E52", "#8172B2"]
    colors_alt = ["#64B5F6", "#81C784", "#E57373", "#BA68C8"]

    bars_ref = ax.bar(x - w/2, ref_fracs, w, color=colors_ref, label="REF", alpha=0.9, edgecolor="black", linewidth=0.5)
    bars_alt = ax.bar(x + w/2, alt_fracs, w, color=colors_alt, label="ALT", alpha=0.9, edgecolor="black", linewidth=0.5)

    # Axes and labels
    ax.set_xticks(x)
    ax.set_xticklabels(BASES, fontsize=11)
    ax.set_ylabel("Fraction", fontsize=11)
    ax.set_title(f"{sample}\nNucleotide fractions at variant sites", fontsize=10)
    ax.set_ylim(0, max(max(ref_fracs), max(alt_fracs)) * 1.2)
    ax.legend(fontsize=8)

    # Value labels
    for bar in list(bars_ref) + list(bars_alt):
        h = bar.get_height()
        ax.text(bar.get_x() + bar.get_width() / 2, h + 0.005,
                f"{h:.2f}", ha="center", va="bottom", fontsize=8)

    # Save figure
    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()


# Plot 2 : mutation spectrum ..................................................

def plot_mutation_spectrum(snp_types, sample, out_path):

    """
    Visualise the 12 SNP substitution types and compute Ti/Tv ratio.
    In real WGS data, C>T transitions dominate due to spontaneous deamination of cytosine,
    and Ti/Tv should be ~2.0. Values well below 2.0 suggest sequencing artefacts or
    incorrect variant calling, as random errors produce equal substitution probabilities.
    """

    counts = [snp_types.get(t, 0) for t in SNP_TYPES]
    total  = sum(counts) or 1
    fracs  = [c / total for c in counts]

    # Ti = transitions (chemically similar bases), Tv = transversions (chemically different)
    ti   = sum(snp_types[t] for t in TRANSITIONS if t in snp_types)
    tv   = sum(snp_types[t] for t in snp_types if t not in TRANSITIONS)
    titv = ti / tv if tv > 0 else float("nan")

    # colour transitions red, transversions blue for visual separation
    colors = ["#E57373" if t in TRANSITIONS else "#64B5F6" for t in SNP_TYPES]

    fig, ax = plt.subplots(figsize=(10, 5))
    bars = ax.bar(SNP_TYPES, fracs, color=colors, alpha=0.9, edgecolor="black", linewidth=0.5)

    ax.set_ylabel("Fraction of SNPs", fontsize=12)
    ax.set_title(f"{sample}\nMutation spectrum  |  Ti/Tv = {titv:.3f}", fontsize=10)
    ax.set_ylim(0, max(fracs) * 1.25 if fracs else 1)
    ax.tick_params(axis="x", labelsize=8)

    ti_patch = mpatches.Patch(color="#E57373", label="Transition (Ti)")
    tv_patch = mpatches.Patch(color="#64B5F6", label="Transversion (Tv)")
    ax.legend(handles=[ti_patch, tv_patch], fontsize=11)

    for bar, f in zip(bars, fracs):
        if f > 0:
            ax.text(bar.get_x() + bar.get_width() / 2, f + 0.002,
                    f"{f:.2f}", ha="center", va="bottom", fontsize=7.5)

    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()

# Summary plot 3 : Ti/Tv ratio per sample .....................................

def plot_summary_titv(all_titv, samples, out_path):

    """
    Ti/Tv ratio per sample across the cohort.
    Allows quick identification of outlier samples with unexpectedly low Ti/Tv,
    which may indicate poor sequencing quality or variant calling issues.
    Expected range for WGS: ~2.0-2.2.
    """

    fig, ax = plt.subplots(figsize=(12, 5))

    # shorten sample names for readability on x axis
    short = [s.split("_")[0] for s in samples]
    colors = ["#E57373" if v < 1.8 else "#4C72B0" for v in all_titv]

    bars = ax.bar(short, all_titv, color=colors, edgecolor="black", linewidth=0.5, alpha=0.9)

    # reference line at expected WGS Ti/Tv
    ax.axhline(2.0, color="black", linestyle="--", linewidth=1, label="Expected WGS Ti/Tv = 2.0")

    ax.set_ylabel("Ti/Tv ratio", fontsize=11)
    ax.set_title("Cohort summary — Ti/Tv ratio per sample", fontsize=10)
    ax.tick_params(axis="x", labelsize=8, rotation=45)
    ax.legend(fontsize=8)

    for bar, v in zip(bars, all_titv):
        ax.text(bar.get_x() + bar.get_width() / 2, v + 0.02,
                f"{v:.2f}", ha="center", va="bottom", fontsize=7)

    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()


# Summary plot 4 : SNP type fractions heatmap .................................

def plot_summary_snp_heatmap(all_snp_fracs, samples, out_path):

    """
    Heatmap of SNP substitution type fractions across all samples.
    Rows = samples, columns = substitution types.
    Allows visual comparison of mutation spectra across the cohort;
    consistent patterns indicate shared biology, outliers may indicate
    sample-specific issues or contamination.
    """

    matrix = np.array(all_snp_fracs)   # shape: (n_samples, 12)
    short  = [s.split("_")[0] for s in samples]

    fig, ax = plt.subplots(figsize=(14, 7))
    im = ax.imshow(matrix, aspect="auto", cmap="YlOrRd")

    ax.set_xticks(range(len(SNP_TYPES)))
    ax.set_xticklabels(SNP_TYPES, fontsize=9)
    ax.set_yticks(range(len(short)))
    ax.set_yticklabels(short, fontsize=8)
    ax.set_title("Cohort summary — SNP type fractions heatmap", fontsize=10)

    plt.colorbar(im, ax=ax, label="Fraction of SNPs")
    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()


# Summary plot 5 : nucleotide fractions heatmap ...............................

def plot_summary_nuc_heatmap(all_ref_fracs, all_alt_fracs, samples, out_path):

    """
    Heatmap of REF and ALT nucleotide fractions across all samples.
    Each row is a sample; left half = REF fractions, right half = ALT fractions.
    Consistent ~0.25 across all bases and samples is expected; deviations
    may indicate GC bias or strand-specific sequencing errors.
    """

    ref_matrix = np.array(all_ref_fracs)   # shape: (n_samples, 4)
    alt_matrix = np.array(all_alt_fracs)
    short = [s.split("_")[0] for s in samples]

    fig, axes = plt.subplots(1, 2, figsize=(12, 7), sharey=True)

    for ax, matrix, label in zip(axes, [ref_matrix, alt_matrix], ["REF", "ALT"]):
        im = ax.imshow(matrix, aspect="auto", cmap="Blues", vmin=0.15, vmax=0.35)
        ax.set_xticks(range(len(BASES)))
        ax.set_xticklabels(BASES, fontsize=10)
        ax.set_yticks(range(len(short)))
        ax.set_yticklabels(short, fontsize=8)
        ax.set_title(f"{label} nucleotide fractions", fontsize=10)
        plt.colorbar(im, ax=ax, label="Fraction")

    fig.suptitle("Cohort summary — Nucleotide fractions heatmap", fontsize=11)
    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()


# Main ........................................................................

def main():

    parser = argparse.ArgumentParser()
    parser.add_argument("--gvcf_dir", required=True, help="Directory with .g.vcf.gz files")
    parser.add_argument("--out_dir",  required=True, help="Output directory for plots")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)

    # find all per-sample GVCFs produced by HaplotypeCaller
    gvcfs = sorted(f for f in os.listdir(args.gvcf_dir) if f.endswith(".g.vcf.gz"))

    if not gvcfs:
        print("No .g.vcf.gz files found in", args.gvcf_dir)
        return

    samples       = []
    all_titv      = []
    all_snp_fracs = []
    all_ref_fracs = []
    all_alt_fracs = []

    for gvcf in gvcfs:
        sample = gvcf.replace(".g.vcf.gz", "")
        path   = os.path.join(args.gvcf_dir, gvcf)
        print(f"Processing {sample} ...")

        # fast bcftools extraction of variant sites, then count and plot
        ref_counts, alt_counts, snp_types = stream_and_count(path)

        plot_nucleotide_fractions(
            ref_counts, alt_counts, sample,
            os.path.join(args.out_dir, f"{sample}_nucleotide_fractions.png")
        )

        plot_mutation_spectrum(
            snp_types, sample,
            os.path.join(args.out_dir, f"{sample}_mutation_spectrum.png")
        )

        # collect cohort-level data
        samples.append(sample)

        ti   = sum(snp_types[t] for t in TRANSITIONS if t in snp_types)
        tv   = sum(snp_types[t] for t in snp_types if t not in TRANSITIONS)
        titv = ti / tv if tv > 0 else float("nan")
        all_titv.append(titv)

        snp_total = sum(snp_types.get(t, 0) for t in SNP_TYPES) or 1
        all_snp_fracs.append([snp_types.get(t, 0) / snp_total for t in SNP_TYPES])

        ref_total = sum(ref_counts[b] for b in BASES) or 1
        alt_total = sum(alt_counts[b] for b in BASES) or 1
        all_ref_fracs.append([ref_counts[b] / ref_total for b in BASES])
        all_alt_fracs.append([alt_counts[b] / alt_total for b in BASES])

    # cohort summary plots
    print("Generating cohort summary plots ...")

    plot_summary_titv(
        all_titv, samples,
        os.path.join(args.out_dir, "summary_titv.png")
    )
    plot_summary_snp_heatmap(
        all_snp_fracs, samples,
        os.path.join(args.out_dir, "summary_snp_heatmap.png")
    )
    plot_summary_nuc_heatmap(
        all_ref_fracs, all_alt_fracs, samples,
        os.path.join(args.out_dir, "summary_nucleotide_heatmap.png")
    )

    print("Done. Plots saved to", args.out_dir)


if __name__ == "__main__":
    main()

