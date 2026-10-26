
# Libraries
import gzip
import json
import matplotlib.pyplot as plt


# 
def parse_variants_jsonl(jsonl_file):
    variants = []
    with gzip.open(jsonl_file, "rt") as f:
        for line in f:
            variants.append(json.loads(line))
    return(variants)

# Get variants with 80% or more called phenotypes, to avoid extreme 1 or -1 due to only small anymals.
def filter_variants_by_gt(variants, gt_ratio):
    filtered_variants = []
    for variant in variants:
        genotypes = [sample["GT"] for sample in variant["samples"].values()]
        called = sum(gt not in ("./.", ".|.") for gt in genotypes)

        if called / len(genotypes) >= gt_ratio:
            filtered_variants.append(variant)
    return(filtered_variants)

# 
def consequence_sumary(variants):
    csq_summary = {}
    for variant in variants:
        csq = variant["CSQ"][0]["Consequence"]
        if csq not in csq_summary.keys():
            csq_summary[csq] = 1
        else:
            csq_summary[csq] += 1
    return(csq_summary)


def main():

    input_file = "../2_data/vep_annotated_variants/variants_phen_score_pm08.jsonl.gz"
    variants = parse_variants_jsonl(input_file)
    filtered_variants = filter_variants_by_gt(variants, 0.8)
    csq_summary = consequence_sumary(filtered_variants)
    for i in csq_summary:
        print(i, csq_summary[i])



    # #####
    # PLOT
    pie_data = {}

    for csq, count in csq_summary.items():
        key = csq if count >= 10 else "Other"
        pie_data[key] = pie_data.get(key, 0) + count

    fig, ax = plt.subplots(figsize=(10, 8))
    ax.pie(pie_data.values(), labels=pie_data.keys(),
        autopct="%1.1f%%", textprops={"fontsize": 14})
    plt.tight_layout()
    plt.show()

if __name__ == "__main__":
    main()