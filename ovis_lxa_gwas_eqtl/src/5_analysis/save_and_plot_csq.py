### Libraries.
import gzip
import json
import csv
import matplotlib.pyplot as plt

### Functions.
def parse_variants_jsonl(jsonl_file):
    """ This function reads in a jsonl file with variants and returns
    a list of dictionaries, where each dictionary is a new variant. """

    variants = []
    with gzip.open(jsonl_file, "rt") as f:
        for line in f:
            variants.append(json.loads(line))
    return(variants)

def filter_variants_by_gt(variants, gt_ratio):
    """ This function reads in the list of variants and filters them according
    to the number of animals that have a called genotype (gt ratio). gt = 1 means
    all animlas have a called geenotype, 0 means none of them (./.). """

    filtered_variants = []
    for variant in variants:
        # Get all animal genotypes for each variant. 
        genotypes = [sample["GT"] for sample in variant["samples"].values()]
        # Get all called genotypes (without missing values).
        called = sum("." not in gt for gt in genotypes)

        # Calculate gt ratio and filter according to threshold.
        if called / len(genotypes) >= gt_ratio:
            filtered_variants.append(variant)

    return(filtered_variants)

def consequence_sumary(variants):
    """This function reads in a variant list and returns a dictionary
    with a summary of all the consequence calls. If one variant has more
    than one consequence, the most impactful is considered. """

    csq_summary = {}
    impact_rank = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "MODIFIER": 3}

    for variant in variants:
        most_severe = min(variant["CSQ"], key=lambda x: impact_rank[x["IMPACT"]])
        csq = most_severe["Consequence"]

        if csq not in csq_summary.keys():
            csq_summary[csq] = 1
        else:
            csq_summary[csq] += 1

    return(csq_summary)

def save_variants_csv(variants, output_file):
    """ This function reads in a variants lits of dictionaries and saves
    relevant fields as a csv, where every row is a different variant and csq"""

    # Sort the variants by phen score.
    variants = sorted(variants, key=lambda x: float(x["Phen_score"]), reverse=True)

    # Get relevant fields.
    fields = ["CHROM", "POS", "REF", "ALT", "Phen_score", "AC", "AN", "AF"]
    csq_fields = ["Consequence", "IMPACT", "SYMBOL", "Gene", "BIOTYPE",
                  "Feature", "CANONICAL", "HGVSc", "HGVSp",
                  "Existing_variation", "SIFT"]

    # Open output file.
    with open(output_file, "w", newline = "") as f:

        # Write column headers.
        writer = csv.writer(f)
        writer.writerow(fields + csq_fields)

        for variant in variants:
            for csq in variant["CSQ"]:

                # Make new row and add relevant info.
                row = []
                for key in fields:
                    value = variant[key]
                    # Use isinstance to check if a value is sotre as a list, in that case reformat it.
                    if isinstance(value, list):
                        value = ",".join(value)
                    row.append(value)

                # Add VEP annotation information.
                for key in csq_fields:
                    row.append(csq.get(key, ""))

                # Save the completed row.
                writer.writerow(row)

def save_variants_jsonl(variants, output_file):
    """Save filtered variants in compressed JSONL format."""

    with gzip.open(output_file, "wt") as f:
        for variant in variants:
            f.write(json.dumps(variant) + "\n")

def plot_consequences(csq_summary, outdir_plot):
    """Plot variant consequences as a pie chart and save as PDF and PNG."""

    pie_data = {}
    other = {}

    for csq, count in csq_summary.items():
        if count >= 10:
            pie_data[csq] = count
        else:
            other[csq] = count

    pie_data["Other*"] = sum(other.values())

    fig, ax = plt.subplots(figsize=(12, 8))
    # This displays raw counts instead of percentages.
    ax.pie(pie_data.values(), labels=pie_data.keys(),
           autopct=lambda pct: str(round(pct * sum(pie_data.values()) / 100)),
           textprops={"fontsize": 14},
           radius=1.2)

    footnote = "\n".join(f"{csq}: {count}" for csq, count in other.items())

    fig.text(0.05, 0.04, "*Other includes:\n" + footnote, fontsize=11, va="bottom")
    fig.subplots_adjust(bottom=0.30)

    # fig.savefig(outdir_plot + ".pdf", bbox_inches="tight")
    # fig.savefig(outdir_plot + ".png", dpi=300, bbox_inches="tight")
    plt.show()

def main():

    # Read input file and make output names.
    input_file = "../2_data/vep_annotated_variants/variants_phen_score_pm08.jsonl.gz"
    genotype_filter = 0.9
    outdir_plot = f"variants_visualization/final_variants_{genotype_filter}genratio"
    outdir_data = f"../2_data/vep_annotated_variants/final_variants_{genotype_filter}genratio"
    
    variants = parse_variants_jsonl(input_file)
    # for i in variants:
    #     var = i["samples"]
    #     print()
    #     for j in var.items():
    #         print(j)
    # print(len(variants))

    # Extract variants that are called in most animals.
    filtered_variants = filter_variants_by_gt(variants, genotype_filter)
    print(len(filtered_variants))
    #print(len(filtered_variants))
    # Exclude variants on mitochondrial chromosome, because GATK called variants using diploid.
    filtered_variants = [variant for variant in filtered_variants if variant["CHROM"] != "NC_001941.1"]
    #print(len(filtered_variants))
    # Save jsonl and csv with final variants.
    # save_variants_csv(filtered_variants, outdir_data + ".csv")
    # save_variants_jsonl(filtered_variants, outdir_data + ".jsonl.gz")
    
    # Make the consequeces sumary.
    csq_summary = consequence_sumary(filtered_variants)

    ### Visualize consequences.
    # Print summary.
    for i in csq_summary:
        print(i, csq_summary[i])
    # Plot summary.
    plot_consequences(csq_summary, outdir_plot)

if __name__ == "__main__":
    main()