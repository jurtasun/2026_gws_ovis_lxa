
from pathlib import Path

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

    widths = [0.75 if clean_data[i]["phen"] != 0 else 0.25 for i in crotals]
    bars = ax.bar(crotals, values, color=colors, width=widths)

    for i, bar in zip(crotals, bars):
        if clean_data[i]["phen"] != 0:
            ax.annotate(clean_data[i]["valgen"],
                        (bar.get_x() + bar.get_width()/2, bar.get_height()),
                        xytext=(0, 11), textcoords="offset points",
                        ha="center", va="center", fontsize=10, zorder=10,
                        bbox=dict(facecolor="white", edgecolor="black", pad=2))

    ax.set_xlabel("Ear tag ID")
    ax.set_ylabel("TIPO milk yield (L)", labelpad=1)
    ax.tick_params(axis="y", pad=2)
    ax.tick_params(axis="x", labelrotation=87, labelsize=9)
    ax.margins(x=0.005)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

def main():
    here = Path(__file__).resolve().parent
    documentation = here.parents[2] / "documentation"
    clean_data = parse_cleanData(documentation / "cleanData2024.csv")
    pheno_dict = parse_phenotype_file(documentation / "00_parsing_dict_ids.txt")

    plot_data = {
        crotal: {**animal, "phen": pheno_dict.get(crotal, 0)}
        for crotal, animal in clean_data.items()
    }
    missing = pheno_dict.keys() - plot_data.keys()
    if missing:
        raise ValueError(f"Selected animals missing from milk records: {sorted(missing)}")

    fig, ax = plt.subplots(figsize=(23, 12))
    plot_milk_data(plot_data, "tipoULT", ax)
    fig.tight_layout()
    fig.savefig(here / "0B_plot_gv.pdf", bbox_inches="tight")
    fig.savefig(here / "0B_plot_gv.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
