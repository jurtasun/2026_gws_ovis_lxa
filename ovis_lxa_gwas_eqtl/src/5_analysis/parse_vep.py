# Documentation:
# VEP formats: https://www.ensembl.org/info/docs/tools/vep/vep_formats.html
#--------------------------------------------------------------------------#

### Libraries.
import pdb 
import gzip

### Functions.
def parse_vep_file(vep_input_file):
    """ This function reads in the vep file with mutations impact information and
    process one variant at a time using yield (this avoids high memory usage). Each variant
    is a dictionary containing position, mutation, quality, consequence info, etc. """

    #n=0 # code testing counter.
    with gzip.open(vep_input_file, "rt") as f:

        for line in f:

            ### 1. Read relevant headers.
            #----------------------------#
            # Read in the sample IDs from the header.
            if line.startswith("#CHROM"):
                sample_ids = line.strip().split()[9:]
                continue
            
            # Read in the consequence fields separated by "|" from the header.
            if line.startswith("##INFO=<ID=CSQ,"):
                csq_fields = line.split("Format: ", 1)[1].removesuffix('">\n').split("|")
                continue
            
            # Skip all other the headers.
            if line.startswith("#"):
                continue

            ### 2. Create variant dictionary and fill in relevant info.
            #----------------------------------------------------------#
            # Split lines and fill in the variant dictionary.
            line = line.rstrip("\n").split("\t")                        
            variant = {
                "CHROM" : line[0],
                "POS" : line[1],
                "REF" : line[3],
                "ALT" : line[4],
                "QUAL" : line[5],
                "FILTER" : line[6],
                
                # line[8] has the format legend to read the following lines (line[9:]).
                # Every following colum is one animal, showing its genotype for this mutation. 
            }

            ### 3. Parse the consequence info and add it to the variant dict.
            #----------------------------------------------------------------#
            info_col = line[7].split(";")
            consequence = []
            for item in info_col:
                if item.startswith("AC="):
                    variant["AC"] = item.split("=", 1)[1].split(",") # AC and AF are lists to also capture multialelic variants info.
                elif item.startswith("AF="):
                    variant["AF"] = item.split("=", 1)[1].split(",")
                elif item.startswith("AN="):
                    variant["AN"] = item.split("=", 1)[1]
                elif item.startswith("CSQ="):
                    consequence = item.split("=", 1)[1].split(",")

            # Parse the consequence string with parse_csq() function.
            variant["CSQ"] = parse_csq(consequence, csq_fields)

            ### 4. Parse the samples genotype.
            #---------------------------------#
            # Get the genotype format for this variant.
            genotype_format = line[8].split(":")
            # Create a samples dictionary.
            samples = {}

            # Zip samples IDs and sample values (line 9 contains values of one sample, line 10 another, etc) to loop in order.
            for sample_id, sample_genotype in zip(sample_ids, line[9:]):
                #print(sample_id, sample_genotype)
                sample_genotype_i = sample_genotype.split(":")

                # Number of fields and genotype values must be of same lenght (one filed filled with one value).
                if len(sample_genotype_i) < len(genotype_format):
                    # add "." if a trailing value is missing.
                    sample_genotype_i += ["."] * (len(genotype_format) - len(sample_genotype_i)) 
                elif len(sample_genotype_i) > len(genotype_format): 
                    # error message if there are more values than fields.
                    raise ValueError(f"{variant['CHROM']}:{variant['POS']} - {sample_id}: more genotype values than FORMAT fields")

                # Fill in sample dict with sample ID as key and a dict with genotype fields and values as value.
                samples[sample_id] = dict(zip(genotype_format, sample_genotype_i))
            variant["samples"] = samples
            #variants_csq.append(variant)            

            yield variant # This turns parse_vep_file() a generator function, yielding one variant at a time instead of keeping all variants in memory.
            # pdb.set_trace()
            #print("variant: ", n)

            # n += 1
            # if n > 9700:
            #     break # breaks after 9240 because cuting the original file in 10000 lines truncates the end of the toy data.


def parse_csq(csq_string, csq_fields):
    """ This function reads in the string containing the variant consequence
    within vepfile line[7] and the consequence fields format, and returns a 
    dictionary with all the consequence fields formated correctly """

    parsed_csq = []
    for vep_record in csq_string:
        csq_values = vep_record.split("|")
        parsed_csq.append(dict(zip(csq_fields, csq_values)))

    return parsed_csq

