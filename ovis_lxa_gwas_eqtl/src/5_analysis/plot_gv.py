
import matplotlib.pyplot as plt

def parse_phenotype_file(phenotype_input_file):
    """ This function reads in the file with sample IDs and phenotypes and 
    returns a dictionary with Nasertic IDs as keys and phenotypes as values. """

    with open(phenotype_input_file, "r") as f:
        pheno_dict = {}
        for line in f:
            line = line.rstrip().split(",")
            crotal = line[0][len(line[0])-5:len(line[0])]
            if (crotal[0] == str(0)):
                crotal = crotal[1:]
            pheno_dict[crotal] = line[2] # line[2] has "+" for high milk yields and "-" for low yields.

    return pheno_dict

def parse_cleanData(cleanData_file):
    """ This function reads in the cleanData file with the animals milk measures and 
    returns a dictionary with crotals as keys and all milk measurements as values. """

    # Output variable
    clean_data = {}    

    with open(cleanData_file, "r") as f:
        # Save the headers on a variable.
        headers = f.readline().strip().split('","')[1:]

        # Format each line and zip it with the headers
        for line in f:
            line = line.strip().split('","')[1:]
            animal = dict(zip(headers, line))
            # Append the animal to the output variable and index it by the crotal ID.  
            clean_data[animal['crotal']] = animal

    return clean_data

def plot_milk_data(clean_data, key_to_plot, ax):
    crotals = list(clean_data)
    values = [float(clean_data[i][key_to_plot].replace(",", ".")) for i in crotals]
    colors = [{"+": "green", "-": "red", 0: "lightblue"}[clean_data[i]["phen"]] for i in crotals]

    bars = ax.bar(crotals, values, color=colors)

    for i, bar in zip(crotals, bars):
        if clean_data[i]["phen"] != 0:
            ax.annotate(clean_data[i]["valgen"],
                        (bar.get_x() + bar.get_width()/2, bar.get_height()),
                        xytext=(0, 10), textcoords="offset points",
                        ha="center", va="center", fontsize=9, zorder=10,
                        bbox=dict(facecolor="white", edgecolor="black", pad=2))

    ax.set_xlabel("Crotal")
    ax.set_ylabel(key_to_plot)
    ax.tick_params(axis="x", labelrotation=75, labelsize=8)
    ax.margins(x=0.005)

def main():
    
    # Input data
    clean_data = parse_cleanData("../../../documentation/cleanData2024.csv")
    pheno_dict = parse_phenotype_file("../../../documentation/00_parsing_dict_ids.txt")
    outdir = "genval_visualization/"

    # Add a new key to clean data to storey the milk +/- phenotype. Fill 0 by default.
    for i in clean_data:
        clean_data[i]["phen"] = 0

    # Add the corresponding +/- phenotype from the phenotype file.
    for i in pheno_dict:
        clean_data[i]["phen"] = pheno_dict[i]

    ##################################################################################
    # Verification checks of correct parsing:

    # print(len({i:clean_data[i] for i in clean_data if clean_data[i]["phen"] != 0}))
    # print(len(pheno_dict))

    # for i in pheno_dict:
    #     assert clean_data[i]["phen"] == pheno_dict[i]
    # print("All phenotypes assigned correctly")

    # print(sum(animal["phen"] == "+" for animal in clean_data.values()))
    # print(sum(animal["phen"] == "-" for animal in clean_data.values()))
    ##################################################################################

    #########################################
    #USE THIS FOR SINGLE PLOT
    #fig, ax = plt.subplots(figsize=(22, 12))
    #plot_milk_data(clean_data, "ordeULT", ax)
    ####################################################
    #USE THIS FOR 2x2 grid
    fig, axes = plt.subplots(2, 2, figsize=(22, 12))
    plot_milk_data(clean_data, "ordeULT", axes[0, 0])
    plot_milk_data(clean_data, "tipoULT", axes[0, 1])
    plot_milk_data(clean_data, "orderPROM", axes[1, 0])
    plot_milk_data(clean_data, "tipoPROM", axes[1, 1])
    #####################################################

    plt.tight_layout()
    plt.savefig(outdir+"orde_tipo_ULT_PROM.pdf", bbox_inches="tight")
    plt.savefig(outdir+"orde_tipo_ULT_PROM.png", dpi=300, bbox_inches="tight")
    plt.show()
    plt.show()
if __name__ == "__main__":
    main()