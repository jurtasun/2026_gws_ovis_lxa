"""Generate the cohort-wide VEP variant-class figure (PDF and 300 dpi PNG).

Dependencies: reportlab, pypdfium2, Pillow.
"""
from pathlib import Path
import re

import pypdfium2 as pdfium
from reportlab.lib.colors import HexColor, white
from reportlab.pdfgen import canvas


HERE = Path(__file__).resolve().parent
REPORT = (
    HERE.parent / "4_variants" / "filtered_finetuned"
    / "cohort.filtered.vep.vcf.gz_summary.html"
)
OUTPUT = HERE / "1_vep_variant_classes"


def read_counts():
    html = REPORT.read_text(encoding="utf-8")
    table = re.search(r"var var_class_table = [^\r\n]+", html)
    total_match = re.search(r"Variants processed</td><td>(\d+)</td>", html)
    if table is None or total_match is None:
        raise ValueError(f"Could not find the VEP class counts in {REPORT}")
    counts = {
        name: int(count)
        for name, count in re.findall(r"\['([^']+)',(\d+)\]", table[0])
    }
    total = int(total_match[1])
    expected_classes = {"SNV", "insertion", "deletion", "sequence_alteration"}
    if set(counts) != expected_classes or total <= 0 or sum(counts.values()) != total:
        raise ValueError("VEP variant classes do not match the expected cohort total.")
    return counts, total


def make_figure(counts, total):
    categories = [
        ("SNVs", counts["SNV"], "#74469A"),
        ("Insertions and deletions", counts["insertion"] + counts["deletion"], "#AA4F3E"),
        ("Sequence alterations", counts["sequence_alteration"], "#858F99"),
    ]

    pdf_path = OUTPUT.with_suffix(".pdf")
    figure = canvas.Canvas(str(pdf_path), pagesize=(430, 210))
    figure.setTitle("VEP variant classes")
    figure.setFillColor(HexColor("#182330"))
    figure.setFont("Helvetica-Bold", 15)
    figure.drawString(18, 185, "VEP variant classes")
    figure.setFont("Helvetica", 10)
    figure.drawString(18, 168, f"{total:,} quality-filtered variant records")

    center_x, center_y, radius = 195, 83, 66
    angle = 55
    for _, count, color in categories:
        extent = 360 * count / total
        figure.setFillColor(HexColor(color))
        figure.setStrokeColor(white)
        figure.setLineWidth(0.8)
        figure.wedge(center_x - radius, center_y - radius,
                     center_x + radius, center_y + radius,
                     angle, extent, stroke=1, fill=1)
        angle += extent

    label_positions = [(283, 125), (283, 83), (283, 41)]
    for (label, count, color), (x, y) in zip(categories, label_positions):
        figure.setFillColor(HexColor(color))
        figure.rect(x - 13, y, 8, 8, fill=1, stroke=0)
        figure.setFillColor(HexColor("#182330"))
        figure.setFont("Helvetica-Bold", 11)
        figure.drawString(x, y, label)
        figure.setFont("Helvetica", 10)
        figure.drawString(x, y - 14, f"{100 * count / total:.2f}%  ({count:,})")

    figure.showPage()
    figure.save()

    with pdfium.PdfDocument(str(pdf_path)) as document:
        page = document[0]
        bitmap = page.render(scale=300 / 72)
        bitmap.to_pil().save(OUTPUT.with_suffix(".png"), dpi=(300, 300))
        bitmap.close()
        page.close()


if __name__ == "__main__":
    make_figure(*read_counts())

