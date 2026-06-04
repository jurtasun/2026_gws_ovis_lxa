
### Libraries.
import matplotlib.pyplot as plt
import pandas as pd

### Variables.
#inputfile = "../4_variants/cohort.filtered.vcf.toy.gz"
inputfile = "../4_variants/cohort.snp.vcf.toy.gz"
#inputfile = "../4_variants/cohort.indels.vcf.toy.gz"

### Parse relevant information from VCF to a list of dictionaries. Each dictionary is one variant with QC metrics ###
#-------------------------------------------------------------------------------------------------------------------#

# Master list to store the QC info of all variant.
variants_qc = []

n=0
# Open file and skip headers.
with open(inputfile, "r") as f:     
    for line in f:
        if n > 200:
            break
        if line.startswith("#"):
            continue
        
        # Make a dict with each variant information.
        line = line.split()
        variant = {
            "CHROM":line[0],
            "POS":line[1],
            "REF":line[3],
            "ALT":line[4]
        }
        # Add the QC of each variant.
        info_col = line[7].split(";")
        variant.update(dict(item.split("=") for item in info_col))
        # Append it to the master list.
        variants_qc.append(variant)
        n = n+1
df = pd.DataFrame(variants_qc)
# Need .to_numeric to use vcf strings as integers.
# "coerce" turns anything that can't be converted into NaN silently.
df.apply(pd.to_numeric, errors = "coerce")


### Plots ###
#----------#

fig, axes = plt.subplots(2, 3, figsize=(14, 8))

df["AN"].hist(ax=axes[0, 0], bins=30, color="steelblue")
axes[0, 0].set_title("Allele number (AN)")
axes[0, 0].set_xlabel("AN")
axes[0, 0].set_ylabel("Variants")

df["AF"].hist(ax=axes[0, 1], bins=30, color="seagreen")
axes[0, 1].set_title("Allele frequency (AF)")
axes[0, 1].set_xlabel("AF")

df["DP"].hist(ax=axes[0, 2], bins=30, color="salmon")
axes[0, 2].set_title("Depth (DP)")
axes[0, 2].set_xlabel("DP")

df["QD"].hist(ax=axes[1, 0], bins=30, color="mediumpurple")
axes[1, 0].set_title("Quality by depth (QD)")
axes[1, 0].set_xlabel("QD")

df["MQ"].hist(ax=axes[1, 1], bins=30, color="goldenrod")
axes[1, 1].set_title("Mapping quality (MQ)")
axes[1, 1].set_xlabel("MQ")

df["SOR"].hist(ax=axes[1, 2], bins=30, color="teal")
axes[1, 2].set_title("Strand odds ratio (SOR)")
axes[1, 2].set_xlabel("SOR")

plt.tight_layout()
plt.savefig("qc_plots.png", dpi=150)
plt.show()
    
