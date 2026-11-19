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
    counts = Counter(highest_ranked(v["CSQ"], ranks) for v in variants)
    labels = {
        "intron_variant": "Intronic",
        "intergenic_variant": "Intergenic",
        "upstream_gene_variant": "Upstream of gene",
        "downstream_gene_variant": "Downstream of gene",
        "non_coding_transcript_exon_variant": "Noncoding transcript exon",
        "3_prime_UTR_variant": "3′ UTR",
        "5_prime_UTR_variant": "5′ UTR",
    }
    output = HERE / "candidate_consequences"
    height = 90 + 23 * len(counts)
    figure = canvas.Canvas(str(output.with_suffix(".pdf")), pagesize=(480, height))
    figure.setTitle("VEP consequences of candidate variants")
    figure.setFillColor(INK)
    figure.setFont("Helvetica-Bold", 15)
    figure.drawString(16, height - 25, "VEP consequences of candidate variants")
    figure.setFont("Helvetica", 10)
    figure.drawString(16, height - 43, f"Most severe consequence per record (n = {len(variants):,})")
    for index, (term, count) in enumerate(counts.most_common()):
        y = height - 68 - 23 * index
        width = 218 * count / max(counts.values())
        label = labels.get(term, term.replace("_variant", "").replace("_", " ").capitalize())
        figure.setFillColor(INK)
        figure.drawRightString(147, y - 3, label)
        figure.setFillColor(HexColor("#356A9A"))
        figure.rect(155, y - 5, width, 10, fill=1, stroke=0)
        figure.setFillColor(INK)
        figure.drawString(161 + width, y - 3, f"{count:,} ({count / len(variants):.2%})")
    figure.setFont("Helvetica", 9)
    figure.drawString(155, 17, "Number of candidate variant records")
    export(figure, output)


if __name__ == "__main__":
    main()

