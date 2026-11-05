### Libraries.
import matplotlib.pyplot as plt
from falceye_var import summary_unique_genes, gene_mut_freq

def unique_genes_muts_plot(unique_genes, n_muts):
    # Group genes with 2 or fewer mutations into Other.
        other = [i for i in n_muts if i[1] <= 2]
        n_muts = [i for i in n_muts if i[1] > 2]
        n_muts.append(["Other*", 0])
    
        # Extract genes, mutation counts and highest absolute Phen_score.
        genes = [i[0] for i in n_muts]
        counts = [i[1] for i in n_muts]
    
        scores = []
        colors = []
    
        for gene in genes:
            if gene == "Other*":
                scores.append(0)
                colors.append("gray")
            else:
                phen_scores = []
                for mut in unique_genes[gene]:
                    phen_scores.append(float(mut.split(",")[-1]))
    
                score = max(phen_scores, key=abs)
                scores.append(score)
    
                if score > 0:
                    colors.append("green")
                elif score < 0:
                    colors.append("red")
                else:
                    colors.append("gray")
    
        # Horizontal bar plot.
        fig, ax = plt.subplots(figsize=(12, 10))
        ax.barh(genes, counts, color=colors)
        ax.invert_yaxis()
    
        # Add Phen_score at the end of each bar.
        for i, (count, score) in enumerate(zip(counts, scores)):
            if genes[i] != "Other*":
                ax.text(count + 0.5, i, f"{score:+.2f}",
                        va="center", fontsize=9)
    
        ax.set_xlim(0, max(counts) * 1.15)
        ax.set_xlabel("Number of unique mutations")
        ax.set_ylabel("Gene ID")
    
        # Footnote listing genes grouped into Other.
        footnote = "\n".join(
            f"{gene}: {count}" for gene, count in other
        )
    
        fig.text(0.05, 0.02, "*Other (≤2 mutations):\n" + footnote,
                 fontsize=8, va="bottom")
    
        fig.subplots_adjust(left=0.35, bottom=0.30)
    
        plt.show()

def biotype_freq_plot(unique_genes):
    biotypes = {}

    for gene in unique_genes:
        unique_transcripts = set()

        for mut in unique_genes[gene]:
            for annotation in unique_genes[gene][mut]:
                consequence, impact, biotype, transcript = annotation.split(",")

                if transcript not in unique_transcripts:
                    unique_transcripts.add(transcript)
                    biotypes[biotype] = biotypes.get(biotype, 0) + 1

    # Pie chart.
    fig, ax = plt.subplots(figsize=(10, 8))

    ax.pie(
        biotypes.values(),
        labels=biotypes.keys(),
        autopct="%1.1f%%",
        startangle=90
    )

    ax.set_title("Biotype distribution of unique transcripts")

    plt.tight_layout()
    plt.show()

def biotype_consequence_plot(unique_genes):
    data = {}

    for gene in unique_genes:
        unique_annotations = set()

        for mut in unique_genes[gene]:
            for annotation in unique_genes[gene][mut]:
                consequence, impact, biotype, transcript = annotation.split(",")

                unique_annotations.add((transcript, biotype, consequence))

        for transcript, biotype, consequence in unique_annotations:
            if biotype not in data:
                data[biotype] = {}

            data[biotype][consequence] = data[biotype].get(consequence, 0) + 1

    # Sort biotypes by total frequency.
    data = dict(sorted(
        data.items(),
        key=lambda x: sum(x[1].values()),
        reverse=True
    ))

    inner_labels = []
    inner_sizes = []
    outer_labels = []
    outer_sizes = []

    for biotype, consequences in data.items():
        inner_labels.append(biotype)
        inner_sizes.append(sum(consequences.values()))

        for consequence, count in consequences.items():
            outer_labels.append(consequence)
            outer_sizes.append(count)

    fig, ax = plt.subplots(figsize=(12, 10))

    # Inner ring: biotypes.
    ax.pie(
        inner_sizes,
        radius=0.7,
        labels=inner_labels,
        wedgeprops=dict(width=0.3, edgecolor="white")
    )

    # Outer ring: consequences.
    ax.pie(
        outer_sizes,
        radius=1,
        labels=outer_labels,
        wedgeprops=dict(width=0.3, edgecolor="white"),
        textprops=dict(fontsize=8)
    )

    ax.set_title("Biotypes and VEP consequences")
    plt.tight_layout()
    plt.show()

def main():
    # Read input.
    input_file = "../2_data/vep_annotated_variants/final_variants_0.9genratio.csv"
    unique_genes = summary_unique_genes(input_file)
    n_muts = gene_mut_freq(unique_genes)
    
    # Plot
    #unique_genes_muts_plot(unique_genes, n_muts)
    #biotype_freq_plot(unique_genes)
    biotype_consequence_plot(unique_genes)
    
if __name__ == "__main__":
    main()
