#!/usr/bin/env python3

"""
7_plot_consequences_by_sample.py

Plots per-sample VEP consequence counts as grouped bar plots.
High yield (+) samples on the left in blue, low yield (-) on the right in red.
One plot per consequence type.

Usage:
    python 7_plot_mutation_annotations.py \
        --tsv vep_qc/consequence_counts_by_sample.tsv \
        --out_dir vep_qc
"""

# Import libraries ............................................................

import os
import argparse
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np


# Functions ...................................................................

def plot_consequence(df_conseq, consequence, out_path):
    """
    Bar plot for a single consequence type.
    + samples left in blue, - samples right in red.
    """

    pos = df_conseq[df_conseq["group"] == "+"].sort_values("sample")
    neg = df_conseq[df_conseq["group"] == "-"].sort_values("sample")

    # shorten sample names for x axis
    pos_labels = [s.replace("OV-", "").split("_")[0] for s in pos["sample"]]
    neg_labels = [s.replace("OV-", "").split("_")[0] for s in neg["sample"]]

    all_labels = pos_labels + [""] + neg_labels   # gap between groups
    all_counts = list(pos["count"]) + [0] + list(neg["count"])
    all_colors = ["#1565C0"] * len(pos) + ["white"] + ["#B71C1C"] * len(neg)

    fig, ax = plt.subplots(figsize=(14, 5))

    x = np.arange(len(all_labels))
    bars = ax.bar(x, all_counts, color=all_colors, edgecolor="black", linewidth=0.5)

    ax.set_xticks(x)
    ax.set_xticklabels(all_labels, rotation=45, ha="right", fontsize=8)
    ax.set_ylabel("Variant count", fontsize=11)
    ax.set_title(f"{consequence}\nper sample — high yield (+, blue) vs low yield (−, red)", fontsize=11)

    # group labels
    ax.axvline(len(pos) - 0.5, color="grey", linestyle="--", linewidth=0.8)
    ax.text(len(pos) / 2, ax.get_ylim()[1] * 0.95, "High yield (+)",
            ha="center", fontsize=9, color="#1565C0")
    ax.text(len(pos) + 1 + len(neg) / 2, ax.get_ylim()[1] * 0.95, "Low yield (−)",
            ha="center", fontsize=9, color="#B71C1C")

    plt.tight_layout()
    fname = consequence.replace("&", "_").replace(" ", "_") + ".png"
    plt.savefig(os.path.join(out_path, fname), dpi=150)
    plt.close()



def plot_heatmap(df, out_path):
    """
    Heatmap: samples as rows, consequence types as columns, colour = variant count.
    Samples sorted by group (+ first, - second) to visually separate the two groups.
    """
    # pivot to wide format
    pivot = df.pivot_table(index="sample", columns="consequence", values="count", fill_value=0)

    # sort rows: + group first, then - group, alphabetically within each
    group_map = df[["sample", "group"]].drop_duplicates().set_index("sample")["group"]
    pivot["_group"] = pivot.index.map(group_map)
    pivot = pivot.sort_values("_group", ascending=False).drop(columns="_group")

    # shorten sample names
    pivot.index = [s.replace("OV-", "").split("_")[0] for s in pivot.index]

    fig, ax = plt.subplots(figsize=(max(14, len(pivot.columns) * 0.6), max(6, len(pivot) * 0.4)))
    im = ax.imshow(pivot.values, aspect="auto", cmap="YlOrRd")

    ax.set_xticks(range(len(pivot.columns)))
    ax.set_xticklabels(pivot.columns, rotation=90, fontsize=7)
    ax.set_yticks(range(len(pivot)))
    ax.set_yticklabels(pivot.index, fontsize=8)
    ax.set_title("Variant consequences per sample — colour = count\n(+ group top, − group bottom)", fontsize=11)

    # dividing line between + and - groups
    n_pos = (df[df["group"] == "+"]["sample"].nunique())
    ax.axhline(n_pos - 0.5, color="white", linewidth=2, linestyle="--")

    plt.colorbar(im, ax=ax, label="Variant count", shrink=0.5)
    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    plt.close()
    print(f"Saved: {out_path}")


# Main ........................................................................

def main():

    parser = argparse.ArgumentParser()
    parser.add_argument("--tsv",     required=True, help="Per-sample consequence counts TSV")
    parser.add_argument("--out_dir", required=True, help="Output directory for plots")
    args = parser.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)

    df = pd.read_csv(args.tsv, sep="\t")

    consequences = df["consequence"].unique()
    print(f"Plotting {len(consequences)} consequence types ...")

    for conseq in consequences:
        df_c = df[df["consequence"] == conseq]
        plot_consequence(df_c, conseq, args.out_dir)
        print(f"  {conseq}")

    plot_heatmap(df, os.path.join(args.out_dir, "summary_heatmap.png"))
    
    print(f"Done. Plots saved to {args.out_dir}")


if __name__ == "__main__":
    main()