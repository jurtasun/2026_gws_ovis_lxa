"""Plot signed phenotype scores for the candidate genes in 00_progress.txt."""
from collections import Counter, defaultdict
from math import sqrt

from reportlab.lib.colors import HexColor, white
from reportlab.pdfgen import canvas

from plot_candidate_consequences import HERE, INK, export, highest_ranked, load_data


# Symbols in the 2026-11-17 project notes. Expand each symbol to its VEP gene IDs.
SYMBOLS = (
    "KLHDC10", "ZC3HC1", "TLE3", "TJP1", "MLXIPL", "U6", "ATP10B",
    "LILRA4", "MDGA2", "SIPA1L3", "DNAI3", "TMEM161B", "LPAR3", "ABCC4",
)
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
    for variant in variants:
        by_gene = defaultdict(list)
        for entry in variant["CSQ"]:
            symbol, gene = entry.get("SYMBOL"), entry.get("Gene")
            if symbol in SYMBOLS and gene:
                by_gene[symbol, gene].append(entry)
        for gene, annotations in by_gene.items():
            consequence = group_consequence(highest_ranked(annotations, ranks))
            points[gene][round(float(variant["Phen_score"]), 12), consequence] += 1
    missing = set(SYMBOLS) - {symbol for symbol, _ in points}
    if missing:
        raise ValueError(f"Selected symbols absent from candidate annotations: {sorted(missing)}")
    return points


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
    variants, ranks = load_data()
    points = collect_points(variants, ranks)
    rows = sorted(points, key=lambda item: (SYMBOLS.index(item[0]), item[1]))
    gene_counts = Counter(symbol for symbol, _ in rows)
    categories = ("Intronic", "Upstream / downstream", "Coding", "Other")
    row_height = 45
    output = HERE / "selected_candidate_genes"
    height = 144 + row_height * len(rows)
    figure = canvas.Canvas(str(output.with_suffix(".pdf")), pagesize=(660, height))
    figure.setTitle("Variants annotated to selected candidate genes")
    figure.setFillColor(INK)
    figure.setFont("Helvetica-Bold", 15)
    figure.drawString(16, height - 24, "Variants annotated to selected candidate genes")
    figure.setFont("Helvetica", 9)
    figure.drawString(16, height - 41, "Numbers beside markers show groups of two or more records.")

    def score_x(score):
        # Display the two retained score ranges without the empty middle.
        return 194 + (score + 1) * 940 if score < 0 else 430 + (score - 0.8) * 940

    bottom = height - 75 - row_height * (len(rows) - 1) - 15
    for score in (-1, -0.9, -0.8, 0.8, 0.9, 1):
        x = score_x(score)
        figure.setStrokeColor(HexColor("#DFE5EA"))
        figure.setLineWidth(0.65)
        figure.line(x, bottom, x, height - 60)
        figure.setFillColor(INK)
        figure.drawCentredString(x, bottom - 13, f"{score:+.1f}")

    for index, (symbol, gene_id) in enumerate(rows):
        y = height - 75 - row_height * index
        figure.setFont("Helvetica", 9)
        figure.setFillColor(INK)
        label = f"{symbol} ({gene_id})" if gene_counts[symbol] > 1 else symbol
        figure.drawRightString(169, y - 3, label)
        figure.drawRightString(650, y - 3, f"n = {sum(points[symbol, gene_id].values())}")
        for positive in (False, True):
            side = sorted(
                (score, category, count)
                for (score, category), count in points[symbol, gene_id].items()
                if (score > 0) == positive
            )
            for lane, (score, category, count) in enumerate(side):
                marker_y = y + 7 * ((len(side) - 1) / 2 - lane)
                x = score_x(score)
                draw_marker(figure, x, marker_y, 2.8, category,
                            POSITIVE if positive else NEGATIVE)
                if count > 1:
                    figure.setFillColor(INK)
                    figure.setFont("Helvetica", 7)
                    figure.drawString(x + 5, marker_y - 2, str(count))

    figure.setFont("Helvetica", 9)
    figure.setFillColor(NEGATIVE)
    figure.drawCentredString(288, bottom - 29, "Higher carrier proportion in low-yield group")
    figure.setFillColor(POSITIVE)
    figure.drawCentredString(524, bottom - 29, "Higher carrier proportion in high-yield group")
    figure.setFillColor(INK)
    figure.drawCentredString(406, bottom - 43, "Phenotype score")
    for x, category in zip((169, 249, 381, 449), categories):
        draw_marker(figure, x, 21, 3.5, category, INK)
        figure.setFillColor(INK)
        figure.drawString(x + 9, 18, category)
    export(figure, output)


if __name__ == "__main__":
    main()


