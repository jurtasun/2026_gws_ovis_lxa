### Libraries
from parse_vep import parse_vep_file
import json

### Functions.
def parse_phenotype_file(phenotype_input_file):
    """ This function reads in the file with sample IDs and phenotypes and 
    returns a dictionary with Nasertic IDs as keys and phenotypes as values """

    with open(phenotype_input_file, "r") as f:
        pheno_dict = {}
        for line in f:
            line = line.rstrip().split(",")
            pheno_dict[line[1]] = line[2] # line[2] has "+" for high milk yields and "-" for low yields.

    return pheno_dict

def calculate_phen_score(variants, phenotype):
    """ This function calculates a score for each variant. The score represents the difference in
    carrier frequency between the two phenotype conditions and ranges from -1 to 1. A score of 1 means
    that all samples in the + condition carry the variant and none in the - condition carry it. -1 means
    the reverse. A score of 0 means equal carrier frequency across the two phenotype conditions. """

    for variant in variants:
        # Initialize counters to calculate final score for each variant.
        total_high = 0
        total_low = 0
        n_high = 0
        n_low = 0

        for sample in variant["samples"]:
            # Extract sample name (BEZXXXX) from sample format (OV-BEZXXXX_SXX) to match sample names in phenotype.
            sample_name = sample.split("-")[1].split("_")[0]
            # Extract genotype (1/0, 0|1, etc) and alleles (["1", "0"], ["0", "1"], etc) of each sample.
            sample_gt = variant["samples"][sample]["GT"]
            alleles = sample_gt.replace("|","/").split("/")

            # Exclude samples with missing genotypes ("./.", "0/.", etc).
            if "." in sample_gt:
                continue
            # Increase + phenotype counters.
            if phenotype[sample_name] == "+":
                total_high = total_high + 1
                if alleles[0] != "0" or alleles[1] != "0":
                    n_high = n_high + 1
            # Increase - phenotype counters,
            elif phenotype[sample_name] == "-":
                total_low = total_low + 1
                if alleles[0] != "0" or alleles[1] != "0":
                    n_low = n_low + 1
    
        # Calculate the score.
        if total_high == 0 or total_low == 0:
            phen_s = 0 # JUE / JMU used to be NONE cause 0 would mean equally distributed in +/- phenotypes
        else:
            phen_s = n_high/total_high - n_low/total_low
        variant["Phen_score"] = phen_s

    return variants

def writeout_json_results(relevant_variants_list, file_name):
    """ This function writes out a list with all the revelant variants selected based on the Phen score. Each
    variant in the list is a nested dictionary with many fields, this is why we use json as an output format, 
    to keep the whole object intact and be able to retrieve it easily later with json.load(json_file). """
        
    with open(file_name, "w") as f:
        json.dump(relevant_variants_list, f, indent = 2)

    # json_test = json.dumps(relevant_variants, indent=2) # This gets the json format to a variable without opening files.
    # print(json_test)

    print(f"Results written out to {file_name}\n")

def readin_json_results(json_file):
    """ This function reads in the json_file containing the relevant variants. The return is a list of nested
    dictionaries, each of them being a different variant. """

    with open(json_file, "r") as f:

        relevant_variants = json.load(f)
        print(f"Variant data read from {json_file}")

        return relevant_variants

def main():

    ### Variables.
    phenotype_file = "../documentation/00_parsing_dict_ids.txt"
    vep_file = "../4_variants/filtered_finetuned/cohort.filtered.vep.vcf.gz"
    out_file = "relevant_variants.json"
    print(f"Input file: {vep_file}",)
    print(f"Phenotype file: {phenotype_file}")
    #print(f"Output written to: {out_dir}")

    # Parse the sample IDs and phenotypes.
    phenotype = parse_phenotype_file(phenotype_file)
    
    # Parse the vep file and calculate a score for each variant.
    variants = calculate_phen_score(parse_vep_file(vep_file), phenotype)

    # print(variants)
    # print("Length variants: ", len(variants))

    # Extract relevant variants according to the frequency score.
    relevant_variants = []
    for variant in variants:

        # print("Score: ", variant["Phen_score"])
        # import pdb
        # pdb.set_trace()

        if abs(variant["Phen_score"]) > 0.3:
        # if variant["Phen_score"] is not None and abs(variant["Phen_score"]) > 0.2: # JUE
            relevant_variants.append(variant)

    # print(relevant_variants)

    # Write out to json format.
    writeout_json_results(variants, out_file)

    # # Read in the json file with the variants preserving the original format.
    # retrieved_variants = readin_json_results(out_file)

if __name__ == "__main__":
    main()
