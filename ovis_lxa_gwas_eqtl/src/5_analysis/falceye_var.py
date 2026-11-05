### I use this script to analyze and summaryze the final variants. The final_genratio.csv has one row per variant, but same mutaions
### with different transcripts appear as different rows, therefore are many more rows that mutations. The functions in this script 
### helpt to visualize this through the terminal, and are also used by falceye_var_plot.py to make plots.

### Libraries.
import csv

### Functions.
def summary_unique_genes(variants_file):
    """ This function reads the 09genraito.csv file with all variants as rows and produces a nested dictionary
    with unique genes as keys. The values are dictionaries where each key is a unique mutation in that gene and
    the values are different transcripts affected. """

        # Make a dictionary to store unique mutations (on VEP, same mutation affecting different trasncripts are stored as different rows).
    unique_genes = {}
    with open(variants_file, "r") as f:
        reader = csv.DictReader(f)

        # Nested dict: key are Gene names (ENSXXX'GeneName'), values are dicts with unique mut as keys and set of unique transcripts as values.
        for row in reader:
            gene = row["Gene"] + "'" + row["SYMBOL"] + "'"
            mut = row["CHROM"] + "," + row["POS"] + row["REF"] + ">" + row["ALT"] + "," + str(round(float(row["Phen_score"]), 2))

            transcript = ",".join([row["Consequence"], row["IMPACT"], row["BIOTYPE"], row["Feature"],])

            if gene not in unique_genes:
                unique_genes[gene] = {}

            if mut not in unique_genes[gene]:
                unique_genes[gene][mut] = set()

            unique_genes[gene][mut].add(transcript)
    # Rename the empty key for intergenic mutations, as they don't have a geneID or name.
    if "''" in unique_genes:
        unique_genes["intergenic"] = unique_genes.pop("''")

    return unique_genes

def gene_mut_freq(unique_genes):
    """ This function counts how many unique mutations are on each gene and returns a list of lists, where
    each list is a gene name and an integer with the number of mutations. """
    # Small table for genes mutation frequencies
    n_muts = []
    for i in unique_genes:
        n_muts.append([i, len(unique_genes[i])])
    # Sort decreasing by number of mutations.
    n_muts.sort(key = lambda x: x[1], reverse = True)
    return n_muts

def main():

    # Read input.
    input_file = "../2_data/vep_annotated_variants/final_variants_0.9genratio.csv"

    # Get all unique genes and mutations in a nested dictionary.
    unique_genes = summary_unique_genes(input_file)
    # Make small table for mutation frequencies.
    n_muts = gene_mut_freq(unique_genes)

    for i in unique_genes:
        #if "SOS1" in i:
            print(i)
            print(unique_genes[i])
    print()
    print(n_muts)

if __name__ == "__main__":
    main()