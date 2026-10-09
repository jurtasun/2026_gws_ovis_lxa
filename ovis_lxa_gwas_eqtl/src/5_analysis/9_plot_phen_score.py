#!/usr/bin/env python3

"""
9_plot_phen_score.py

Streams variants_phen_score.jsonl.gz line by line and plots a histogram of Phen_score.

Usage:
    python 9_plot_phen_score.py \
        --jsonl variants_phen_score.jsonl.gz \
        --out variants_visualization/phen_score_hist.png
"""

# Import libraries
import gzip
import json
import argparse
import matplotlib.pyplot as plt
import os

def main():

    # Parse argumentd
    parser = argparse.ArgumentParser()
    parser.add_argument("--jsonl", required = True)
    parser.add_argument("--out", required = True)
    args = parser.parse_args()

    # Ensure output dir exists
    os.makedirs(os.path.dirname(args.out), exist_ok = True)

    # Open jsonl and fill scores
    scores = []
    with gzip.open(args.jsonl, "rt") as f:

        for line in f:
            line = line.strip()
            if not line:
                continue
            v = json.loads(line)
            score = v.get("Phen_score")
            if score is not None:
                scores.append(score)

    print(f"Loaded {len(scores):,} variants with Phen_score")

    # Summarise variant counts by Phen_score range
    bins = {"near_-1 (< -0.8)": 0, "neutral (-0.2 to 0.2)": 0, "near_+1 (> 0.8)": 0, "other": 0}
    for s in scores:
        if s < -0.8:
            bins["near_-1 (< -0.8)"] += 1
        elif -0.2 <= s <= 0.2:
            bins["neutral (-0.2 to 0.2)"] += 1
        elif s > 0.8:
            bins["near_+1 (> 0.8)"] += 1
        else:
            bins["other"] += 1

    summary_path = os.path.splitext(args.out)[0] + "_summary.csv"
    with open(summary_path, "w") as f_sum:
        f_sum.write("range,count\n")
        for k, v in bins.items():
            f_sum.write(f"{k},{v}\n")
    print(f"Summary saved: {summary_path}")

    # Plot as histogram
    plt.figure(figsize = (8, 5))
    plt.hist(scores, bins = 100, color = "#4C72B0", edgecolor = "black", linewidth = 0.3)
    plt.xlabel("Phen_score", fontsize = 12)
    plt.ylabel("Frequency", fontsize = 12)
    plt.title("Distribution of Phen_score", fontsize = 12)
    plt.tight_layout()
    plt.savefig(args.out, dpi = 150)
    plt.close()
    print(f"Saved: {args.out}")

if __name__ == "__main__":
    main()