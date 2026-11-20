"""Plot distinct shortlisted records per VEP gene and the intergenic bucket."""
from collections import defaultdict, Counter
from importlib import import_module

from reportlab.lib.colors import HexColor
from reportlab.pdfgen import canvas

shared = import_module("3_plot_candidate_consequences")
COLORS = {
    "Protein-coding": HexColor("#356A9A"),
    "lncRNA": HexColor("#A05289"),
    "T-cell receptor V gene": HexColor("#51816D"),
    "Small nuclear RNA (snRNA)": HexColor("#B16B2C"),
    "Other / mixed biotype": HexColor("#707A85"),
}


def summarize_genes(variants):
    genes = defaultdict(lambda: {"records": set(), "biotypes": set(), "symbols": set()})
    for index, variant in enumerate(variants):
        annotations = defaultdict(list)
        for entry in variant["CSQ"]:
            if entry.get("Gene"):
                annotations[entry["Gene"]].append(entry)
        for gene_id, entries in annotations.items():
            gene = genes[gene_id]
            gene["records"].add(index)
            gene["biotypes"].update(e["BIOTYPE"] for e in entries if e.get("BIOTYPE"))
            gene["symbols"].update(e["SYMBOL"] for e in entries if e.get("SYMBOL"))
    return genes


def biotype(gene):
    if gene["biotypes"] == {"protein_coding"}:
        return "Protein-coding"
    if gene["biotypes"] == {"lncRNA"}:
        return "lncRNA"
    if gene["biotypes"] == {"TR_V_gene"}:
        return "T-cell receptor V gene"
    if gene["biotypes"] == {"snRNA"}:
        return "Small nuclear RNA (snRNA)"
    return "Other / mixed biotype"


def main():
    variants, ranks = shared.load_data()
    genes = summarize_genes(variants)
    intergenic = sum(shared.highest_ranked(v["CSQ"], ranks) == "intergenic_variant"
                     for v in variants)
    totals = Counter(biotype(gene) for gene in genes.values())
    annotated = set().union(*(gene["records"] for gene in genes.values()))
    assignments = sum(len(gene["records"]) for gene in genes.values())
    symbol_counts = Counter(symbol for gene in genes.values() for symbol in gene["symbols"])

    def label(gene_id, gene):
        symbols = ", ".join(sorted(gene["symbols"]))
        if not symbols or any(symbol_counts[symbol] > 1 for symbol in gene["symbols"]):
            return f"{symbols} ({gene_id})" if symbols else gene_id
        return symbols

    direction_colors = {1: HexColor("#00876C"), -1: HexColor("#D7263D")}

    def directions(gene):
        return {1 if variants[i]["Phen_score"] > 0 else -1 for i in gene["records"]}

    rows = sorted(
        ((label(gene_id, gene), len(gene["records"]), biotype(gene), directions(gene))
         for gene_id, gene in genes.items()),
        key=lambda row: (-row[1], row[0])
    )
    lnc_records = set().union(*(gene["records"] for gene in genes.values()
                               if biotype(gene) == "lncRNA"))
    output = shared.HERE / "4_all_candidate_genes"
    fig = canvas.Canvas(str(output.with_suffix(".pdf")), pagesize=(940, 760))
    fig.setTitle("Candidate variant records per annotated gene")
    ink = shared.INK
    fig.setFillColor(ink)
    fig.setFont("Helvetica-Bold", 18)
    fig.drawString(22, 728, "Candidate variant records per annotated gene")
    fig.setFont("Helvetica", 11)
    fig.drawString(22, 709, f"{len(variants):,} shortlisted records | {len(genes)} Ensembl gene IDs")
    fig.drawString(22, 692, f"{len(annotated)} distinct gene-annotated records contribute {assignments} variant-to-gene assignments.")
    fig.drawString(22, 675, "Bars count distinct records per gene, including nearby variants annotated by VEP.")

    limit = 25 * ((max(intergenic, max(row[1] for row in rows)) + 24) // 25)
    scale = 242 / limit
    gray = HexColor("#4D5762")
    fig.setFont("Helvetica-Bold", 11)
    fig.setFillColor(ink)
    fig.drawRightString(198, 646, "Intergenic")
    fig.setFillColor(gray)
    fig.rect(205, 644, intergenic * scale, 8, stroke=0, fill=1)
    fig.setFillColor(ink)
    fig.drawString(211 + intergenic * scale, 646, f"{intergenic} ({intergenic / len(variants):.1%})")
    fig.setFont("Helvetica", 10)
    fig.drawString(535, 646, f"{len(lnc_records)} distinct records annotated to {totals['lncRNA']} lncRNA genes")

    row_gap = 11.7
    columns = (len(rows) + 1) // 2
    for col in range(2):
        x0 = 205 + col * 462
        top = 600
        bottom = top - row_gap * (columns - 1) - 8
        for value in range(0, limit + 1, 50):
            x = x0 + value * scale
            fig.setStrokeColor(HexColor("#E5E9ED"))
            fig.setLineWidth(0.5)
            fig.line(x, bottom, x, top + 8)
            fig.setFillColor(ink)
            fig.setFont("Helvetica", 8)
            fig.drawCentredString(x, top + 15, str(value))
        for index, (name, count, group, signs) in enumerate(rows[col * columns:(col + 1) * columns]):
            y = top - index * row_gap
            fig.setFont("Helvetica", 8)
            fig.setFillColor(ink)
            fig.drawRightString(x0 - 7, y - 2.5, name)
            width = count * scale
            fig.setFillColor(COLORS[group])
            fig.rect(x0, y - 2.6, width, 5.2, stroke=0, fill=1)
            fig.setFillColor(ink)
            count_x = x0 + width + 4
            fig.drawString(count_x, y - 2.5, str(count))
            dot_x = count_x + fig.stringWidth(str(count), "Helvetica", 8) + 6
            for dot_index, sign in enumerate(sorted(signs, reverse=True)):
                fig.setFillColor(direction_colors[sign])
                fig.circle(dot_x + dot_index * 7, y, 2.25, fill=1, stroke=0)

    fig.setFillColor(ink)
    fig.setFont("Helvetica-Bold", 9)
    fig.drawString(22, 25, "VEP biotype (number of gene IDs)")
    groups = [(group, color) for group, color in COLORS.items() if totals[group]]
    for x, (group, color) in zip((205, 382, 510, 690, 820), groups):
        fig.setFillColor(color)
        fig.rect(x, 25, 8, 8, stroke=0, fill=1)
        fig.setFillColor(ink)
        fig.setFont("Helvetica", 9)
        fig.drawString(x + 13, 25, f"{group} ({totals[group]} genes)")
    fig.setFillColor(ink)
    fig.setFont("Helvetica-Bold", 9)
    fig.drawString(22, 43, "Phenotype-score direction")
    for x, sign, description in (
        (205, 1, "Positive: higher carrier proportion in high-yield group"),
        (490, -1, "Negative: higher carrier proportion in low-yield group"),
    ):
        fig.setFillColor(direction_colors[sign])
        fig.circle(x + 4, 46, 2.25, fill=1, stroke=0)
        fig.setFillColor(ink)
        fig.setFont("Helvetica", 9)
        fig.drawString(x + 13, 43, description)
    shared.export(fig, output)
    print("Gene score directions:", Counter(tuple(sorted(row[3])) for row in rows))
    print(f"{len(genes)} genes; {intergenic} intergenic records; {len(lnc_records)} records annotated to lncRNA.")


if __name__ == "__main__":
    main()
