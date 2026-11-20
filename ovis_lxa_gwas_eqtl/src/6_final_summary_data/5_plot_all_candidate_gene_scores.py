"""Plot signed phenotype scores for all Ensembl gene IDs in the final shortlist."""
from collections import Counter, defaultdict
from math import sqrt

from reportlab.lib.colors import HexColor, white
from reportlab.pdfgen import canvas

from importlib import import_module

consequences = import_module("3_plot_candidate_consequences")


POSITIVE = HexColor("#23804A")
NEGATIVE = HexColor("#B34146")
CODING = {
    "stop_gained", "frameshift_variant", "stop_lost", "start_lost", "inframe_insertion",
    "inframe_deletion", "missense_variant", "protein_altering_variant",
    "start_retained_variant", "stop_retained_variant", "synonymous_variant",
    "coding_sequence_variant",
}


def group_consequence(term):
    if term in CODING:
        return "Coding"
    if term == "intron_variant":
        return "Intronic"
    if term in {"upstream_gene_variant", "downstream_gene_variant"}:
        return "Upstream / downstream"
    return "Other"


def collect_points(variants, ranks):
    points = defaultdict(Counter)
    symbols = defaultdict(set)
    for variant in variants:
        by_gene = defaultdict(list)
        for entry in variant["CSQ"]:
            gene = entry.get("Gene")
            if gene:
                by_gene[gene].append(entry)
                if entry.get("SYMBOL"):
                    symbols[gene].add(entry["SYMBOL"])
        for gene, annotations in by_gene.items():
            category = group_consequence(consequences.highest_ranked(annotations, ranks))
            points[gene][round(float(variant["Phen_score"]), 12), category] += 1
    return points, symbols


def draw_marker(figure, x, y, radius, category, color):
    figure.setFillColor(color)
    figure.setStrokeColor(white)
    figure.setLineWidth(0.65)
    if category == "Intronic":
        figure.circle(x, y, radius, fill=1, stroke=1)
    elif category == "Upstream / downstream":
        side = sqrt(3.14159) * radius
        figure.rect(x - side / 2, y - side / 2, side, side, fill=1, stroke=1)
    else:
        path = figure.beginPath()
        diagonal = sqrt(3.14159 / 2) * radius
        path.moveTo(x, y + diagonal)
        path.lineTo(x + diagonal, y)
        path.lineTo(x, y - diagonal)
        path.lineTo(x - diagonal, y)
        path.close()
        figure.drawPath(path, fill=1, stroke=1 if category == "Coding" else 0)
        if category == "Other":
            figure.setStrokeColor(white)
            figure.line(x - radius / 2, y, x + radius / 2, y)


def main():
    variants, ranks = consequences.load_data()
    points, symbols = collect_points(variants, ranks)
    gene_counts = Counter(symbol for names in symbols.values() for symbol in names)

    def label(gene):
        names = sorted(symbols[gene])
        if not names:
            return gene
        name = ", ".join(names)
        return f"{name} ({gene})" if any(gene_counts[n] > 1 for n in names) else name

    totals = {gene: sum(records.values()) for gene, records in points.items()}
    genes = sorted(points, key=lambda gene: (-totals[gene], label(gene), gene))
    n_columns = 3
    rows_per_column = (len(genes) + n_columns - 1) // n_columns
    lanes = max(
        sum((score > 0) == positive for score, _ in points[gene])
        for gene in genes for positive in (False, True)
    )
    row_height = max(21, 8 + 6 * (lanes - 1))
    column_width = 455
    width = n_columns * column_width + 30
    height = 140 + row_height * rows_per_column
    output = consequences.HERE / "5_all_candidate_gene_scores"
    figure = canvas.Canvas(str(output.with_suffix(".pdf")), pagesize=(width, height))
    ink = consequences.INK
    figure.setTitle("Signed phenotype scores for all annotated candidate genes")
    figure.setFillColor(ink)
    figure.setFont("Helvetica-Bold", 18)
    figure.drawString(16, height - 26, "Signed phenotype scores for all annotated candidate genes")
    figure.setFont("Helvetica", 11)
    figure.drawString(16, height - 46, f"{len(genes)} Ensembl gene IDs | {sum(totals.values())} variant-to-gene assignments")
    figure.drawString(16, height - 62, "Each record is counted once per gene. Labels beside markers show counts of two or more.")

    def score_x(score):
        return 151 + (score + .92) * 980 if score < 0 else 303 + (score - .80) * 980

    top = height - 105
    bottom = top - rows_per_column * row_height + row_height / 2
    for column in range(n_columns):
        figure.saveState()
        figure.translate(15 + column_width * column, 0)
        for score in (-.92, -.88, -.84, -.80, .80, .84, .88, .92):
            x = score_x(score)
            figure.setStrokeColor(HexColor("#DFE5EA"))
            figure.setLineWidth(.55)
            figure.line(x, bottom, x, top + row_height / 2)
            figure.setFillColor(ink)
            figure.setFont("Helvetica", 8)
            figure.drawCentredString(x, bottom - 12, f"{score:+.2f}")

        subset = genes[column * rows_per_column:(column + 1) * rows_per_column]
        for index, gene in enumerate(subset):
            y = top - row_height * index
            figure.setStrokeColor(HexColor("#EFF2F5"))
            figure.line(0, y - row_height / 2, 445, y - row_height / 2)
            figure.setFont("Helvetica", 8)
            figure.setFillColor(ink)
            figure.drawRightString(139, y - 2.5, label(gene))
            figure.drawRightString(447, y - 2.5, f"n = {totals[gene]}")
            for positive in (False, True):
                side = sorted((score, category, count)
                              for (score, category), count in points[gene].items()
                              if (score > 0) == positive)
                for lane, (score, category, count) in enumerate(side):
                    marker_y = y + 6 * ((len(side) - 1) / 2 - lane)
                    x = score_x(score)
                    draw_marker(figure, x, marker_y, 2.5, category,
                                POSITIVE if positive else NEGATIVE)
                    if count > 1:
                        figure.setFillColor(ink)
                        figure.setFont("Helvetica", 7)
                        figure.drawString(x + 4, marker_y - 2, str(count))
        figure.restoreState()

    figure.setFont("Helvetica", 10)
    for x, color, description in (
        (16, NEGATIVE, "Higher carrier proportion in low-yield group"),
        (260, POSITIVE, "Higher carrier proportion in high-yield group"),
    ):
        figure.setFillColor(color)
        figure.drawString(x, 15, description)
    for x, category in zip((540, 642, 809, 893),
                           ("Intronic", "Upstream / downstream", "Coding", "Other")):
        draw_marker(figure, x, 18, 3.5, category, ink)
        figure.setFillColor(ink)
        figure.drawString(x + 10, 15, category)
    consequences.export(figure, output)


if __name__ == "__main__":
    main()
