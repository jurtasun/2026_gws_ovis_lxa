### Documentation:
# VCF file format: https://samtools.github.io/hts-specs/VCFv4.1.pdf
# Filtering VCF files: https://www.htslib.org/workflow/filter.html
#-----------------------------------------------------------------#

### Libraries.
import matplotlib.pyplot as plt
import pandas as pd

### Variables.
#inputfile = "../4_variants/cohort.filtered.vcf.toy.gz"
#inputfile = "../4_variants/cohort.snp.vcf.toy.gz"
inputfile = "../4_variants/cohort.indels.vcf.toy.gz"
outputdir = "../5_analysis/"

# Set QC thresholds to filter out poor quality variants.
snp_thresholds = {
    "AN": 40, # Keep variants called by 90% of samples, max AN is 44 (22 diploid samples).
    "MQ": 50, # Reads supporting the variant must map reliably to the reference genome.
    "QD": 2, # Remove weak variants relative to read depth.
    "SOR": 3, # Remove strong strand bias.
    "FS": 60 # Remove strong Fisher strand bias.
}
indel_thresholds = {
    "AN": 40,
    "MQ": 30, # Indels are more difficult to map, lenient threshold.
    "QD": 2,
    "SOR": 10, # Same reason for strand bias, indels threshold more lenient.
    "FS": 200
}

# Decide which thresholds to use based on the input file.
if ".snp" in inputfile:
    qc_thresholds = snp_thresholds
elif ".indel" in inputfile:
    qc_thresholds = indel_thresholds
else:
    raise ValueError(f"Don't know which thresholds to use, is this SNP or INDEL variants? filename: {inputfile}")

# Make list with VCF columns that are numeric to change format donwstream.
numeric_columns = [
    "POS",
    "AC",
    "AF",
    "AN",
    "BaseQRankSum",
    "DP",
    "ExcessHet",
    "FS",
    "InbreedingCoeff",
    "MLEAC",
    "MLEAF",
    "MQ",
    "MQRankSum",
    "QD",
    "ReadPosRankSum",
    "SOR"
]

# Master list to store the QC info of all variant.
variants_qc = []

# n = 0
# Open file and skip headers.
with open(inputfile, "r") as f:
    for line in f:
        # if n > 100:
        #     break
        if line.startswith("#"):
            continue

        # Make a dict with each variant information.
        line = line.split()
        variant = {
            "CHROM": line[0],
            "POS": line[1],
            "REF": line[3],
            "ALT": line[4]
        }

        # Add the QC of each variant.
        info_col = line[7].split(";")
        variant.update(dict(item.split("=") for item in info_col))

        # Append it to the master list.
        variants_qc.append(variant)
        # n += 1

variants_df = pd.DataFrame(variants_qc)

# Need .to_numeric because vcf by default are all strings.
# "coerce" turns anything that can't be converted into NaN silently, so use it only on the numeric columns.
for col in numeric_columns:
    if col in variants_df.columns:
        variants_df[col] = pd.to_numeric(variants_df[col], errors="coerce")

#print(variants_qc)

filtered_variants_df = variants_df[
    (variants_df["AN"] >= qc_thresholds["AN"]) & # Keep variants called by 90% of samples, max AN is 44 (22 diploid samples).
    (variants_df["MQ"] >= qc_thresholds["MQ"]) & # mapping quality, normally 60 threshold but most samples ~30, so being lenient given sheep genome, probably repetitions.
    (variants_df["QD"] >= qc_thresholds["QD"]) & # quality by depth
    (variants_df["SOR"] <= qc_thresholds["SOR"]) & # strand bias, this will remove quite a few
    (variants_df["FS"] <= qc_thresholds["FS"]) # fisher strand bias, remove variants coming only form one side
]

# check how much each filter removes individually
print(f'Failed AN>={qc_thresholds["AN"]}: ', (variants_df["AN"] < qc_thresholds["AN"]).sum())
print(f'Failed MQ>={qc_thresholds["MQ"]}: ', (variants_df["MQ"] < qc_thresholds["MQ"]).sum())
print(f'Failed QD>={qc_thresholds["QD"]}: ', (variants_df["QD"] < qc_thresholds["QD"]).sum())
print(f'Failed SOR<={qc_thresholds["SOR"]}: ', (variants_df["SOR"] > qc_thresholds["SOR"]).sum())
print(f'Failed FS<={qc_thresholds["FS"]}: ', (variants_df["FS"] > qc_thresholds["FS"]).sum())

print(f"Before: {len(variants_df)} variants")
print(f"After:  {len(filtered_variants_df)} variants")
print(f"Removed: {len(variants_df) - len(filtered_variants_df)}")

### Plots ###
#----------#
# fig, axes = plt.subplots(2, 3, figsize=(14, 8))

# df["AN"].hist(ax=axes[0, 0], bins=30, color="steelblue")
# axes[0, 0].set_title("Allele number (AN)")
# axes[0, 0].set_xlabel("AN")
# axes[0, 0].set_ylabel("Variants")

# df["AF"].hist(ax=axes[0, 1], bins=30, color="seagreen")
# axes[0, 1].set_title("Allele frequency (AF)")
# axes[0, 1].set_xlabel("AF")

# df["DP"].hist(ax=axes[0, 2], bins=30, color="salmon")
# axes[0, 2].set_title("Depth (DP)")
# axes[0, 2].set_xlabel("DP")

# df["QD"].hist(ax=axes[1, 0], bins=30, color="mediumpurple")
# axes[1, 0].set_title("Quality by depth (QD)")
# axes[1, 0].set_xlabel("QD")

# df["MQ"].hist(ax=axes[1, 1], bins=30, color="goldenrod")
# axes[1, 1].set_title("Mapping quality (MQ)")
# axes[1, 1].set_xlabel("MQ")

# df["SOR"].hist(ax=axes[1, 2], bins=30, color="teal")
# axes[1, 2].set_title("Strand odds ratio (SOR)")
# axes[1, 2].set_xlabel("SOR")

# # reduce x tick labels across all plots
# for ax in axes.flat:
#     ax.tick_params(axis="x", rotation=90, labelsize=7)

# plt.tight_layout()
# plt.savefig("qc_plots.png", dpi=150)
# plt.show()