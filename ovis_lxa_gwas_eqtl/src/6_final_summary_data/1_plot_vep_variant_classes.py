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
        ("SNVs", counts["SNV"], "#356A9A"),
        ("Insertions and deletions", counts["insertion"] + counts["deletion"], "#D58D33"),
        ("Sequence alterations", counts["sequence_alteration"], "#858F99"),
    ]

    pdf_path = OUTPUT.with_suffix(".pdf")
    figure = canvas.Canvas(str(pdf_path), pagesize=(410, 210))
    figure.setTitle("VEP variant classes")
    figure.setFillColor(HexColor("#182330"))
    figure.setFont("Helvetica-Bold", 15)
    figure.drawString(18, 185, "VEP variant classes")
    figure.setFont("Helvetica", 10)
    figure.drawString(18, 168, f"{total:,} quality-filtered variant records")

    angle = 90
    for _, count, color in categories:
        extent = 360 * count / total
        figure.setFillColor(HexColor(color))
        figure.setStrokeColor(white)
        figure.setLineWidth(0.8)
        figure.wedge(18, 17, 150, 149, angle, extent, stroke=1, fill=1)
        angle += extent

    for index, (label, count, color) in enumerate(categories):
        y = 122 - 37 * index
        figure.setFillColor(HexColor(color))
        figure.rect(171, y - 1, 9, 9, fill=1, stroke=0)
        figure.setFillColor(HexColor("#182330"))
        figure.setFont("Helvetica-Bold", 11)
        figure.drawString(188, y, label)
        figure.setFont("Helvetica", 10)
        figure.drawString(188, y - 14, f"{100 * count / total:.2f}%  ({count:,})")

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

