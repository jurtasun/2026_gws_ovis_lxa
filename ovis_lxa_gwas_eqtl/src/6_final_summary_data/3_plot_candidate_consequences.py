"""Plot one highest-ranked VEP consequence per shortlisted variant record."""
from collections import Counter
import gzip
import json
from pathlib import Path
import re

import pypdfium2 as pdfium
from reportlab.lib.colors import HexColor
from reportlab.pdfgen import canvas


HERE = Path(__file__).resolve().parent
SRC = HERE.parent
CANDIDATES = SRC / "2_data/vep_annotated_variants/final_variants_0.9genratio.jsonl.gz"
REPORT = SRC / "4_variants/filtered_finetuned/cohort.filtered.vep.vcf.gz_summary.html"
INK = HexColor("#182330")


def load_data():
    with gzip.open(CANDIDATES, "rt", encoding="utf-8") as handle:
        variants = [json.loads(line) for line in handle]
    keys = {(v["CHROM"], v["POS"], v["REF"], tuple(v["ALT"])) for v in variants}
    if not variants or len(keys) != len(variants):
        raise ValueError("Expected one JSONL row per distinct candidate variant record.")

    html = REPORT.read_text(encoding="utf-8")
    table = re.search(r"var var_cons_table = [^\r\n]+", html)
    if table is None:
        raise ValueError(f"Could not find the ranked consequence table in {REPORT}")
    terms = re.findall(r"\['([^']+)',\d+\]", table[0])
    return variants, {term: index for index, term in enumerate(terms)}


def highest_ranked(annotations, ranks):
    terms = {term for entry in annotations for term in entry["Consequence"].split("&")}
    return min(terms, key=ranks.__getitem__)


def export(figure, output):
    figure.showPage()
    figure.save()
    with pdfium.PdfDocument(str(output.with_suffix(".pdf"))) as document:
        page = document[0]
        bitmap = page.render(scale=300 / 72)
        bitmap.to_pil().save(output.with_suffix(".png"), dpi=(300, 300))
        bitmap.close()
        page.close()


def main():
    variants, ranks = load_data()
    labels = {
        "intron_variant": "Intronic",
        "intergenic_variant": "Intergenic",
        "upstream_gene_variant": "Upstream of gene",
        "downstream_gene_variant": "Downstream of gene",
        "non_coding_transcript_exon_variant": "Noncoding transcript exon",
        "3_prime_UTR_variant": "3' UTR",
        "5_prime_UTR_variant": "5' UTR",
    }
    classes = {"SNV": 0, "insertion": 1, "deletion": 1, "sequence_alteration": 2}
    palette = [
        ("SNVs", "#356A9A"),
        ("Insertions and deletions", "#D58D33"),
        ("Sequence alterations", "#858F99"),
    ]
    counts = {}
    for variant in variants:
        annotations = variant["CSQ"]
        variant_classes = {entry["VARIANT_CLASS"] for entry in annotations}
        if len(variant_classes) != 1:
            raise ValueError("Expected a single VEP variant class per record.")
        term = highest_ranked(annotations, ranks)
        counts.setdefault(term, Counter())[classes[variant_classes.pop()]] += 1
    assert sum(sum(row.values()) for row in counts.values()) == len(variants)

    output = HERE / "3_candidate_consequences"
    height = 140 + 24 * len(counts)
    figure = canvas.Canvas(str(output.with_suffix(".pdf")), pagesize=(600, height))
    figure.setTitle("VEP consequences of candidate variants")
    figure.setFillColor(INK)
    figure.setFont("Helvetica-Bold", 16)
    figure.drawString(18, height - 26, "VEP consequences of candidate variants")
    figure.setFont("Helvetica", 10)
    figure.drawString(18, height - 44, f"Most severe consequence per record (n = {len(variants):,})")

    rows = sorted(counts.items(), key=lambda row: (-sum(row[1].values()), ranks[row[0]]))
    largest = max(sum(row.values()) for _, row in rows)
    step = 50
    axis_max = step * ((largest + step - 1) // step)
    scale = 294 / axis_max
    origin = 160
    top = height - 97
    bottom = top - 24 * (len(rows) - 1) - 12
    figure.setFont("Helvetica", 8)
    for tick in range(0, axis_max + 1, step):
        x = origin + scale * tick
        figure.setStrokeColor(HexColor("#E4E9EE"))
        figure.setLineWidth(0.6)
        figure.line(x, top + 10, x, bottom)
        figure.drawCentredString(x, bottom - 12, str(tick))
    figure.setFont("Helvetica", 10)
    for index, (term, classes_by_term) in enumerate(rows):
        row_y = top - 24 * index
        label = labels.get(term, term.replace("_variant", "").replace("_", " ").capitalize())
        figure.setFillColor(INK)
        figure.drawRightString(origin - 8, row_y - 3, label)
        x = origin
        for class_id, (_, color) in enumerate(palette):
            width = classes_by_term[class_id] * scale
            if width:
                figure.setFillColor(HexColor(color))
                figure.rect(x, row_y - 5, width, 10, fill=1, stroke=0)
                x += width
        n = sum(classes_by_term.values())
        figure.setFillColor(INK)
        figure.drawString(x + 6, row_y - 3, f"{n:,} ({n / len(variants):.2%})")
    legend_x = origin + 170
    for index, (label, color) in enumerate(palette):
        y = top - 78 - 15 * index
        figure.setFillColor(HexColor(color))
        figure.rect(legend_x, y, 8, 8, fill=1, stroke=0)
        figure.setFillColor(INK)
        figure.drawString(legend_x + 13, y, label)

    figure.setFont("Helvetica", 9)
    figure.drawCentredString(origin + 147, 16, "Number of candidate variants")
    export(figure, output)


if __name__ == "__main__":
    main()
