"""Assemble Supplementary Fig. 20 (medication sensitivity) panels a-d into one PDF + PNG.

Panels are the individual vector PDFs written by medication.qmd:
  out/pdf/s20/s20a.pdf  (heatmap, Models 8a/8b)
  out/pdf/s20/s20b.pdf  (PCA)
  out/pdf/s20/s20c.pdf  (subject-mean PCs)
  out/pdf/s20/s20d.pdf  (visit-estimate robustness)

Output:
  figures-pdf/Figure-S20-Medication.pdf
  figures-png/Figure-S20-Medication.png

Layout: a | b on the first row, c on the second, d on the third, with bold
panel letters. Vector content is preserved in the PDF; the PNG is 300 dpi.

Usage: python3 src/assemble_s20_medication.py   (requires pymupdf: pip install pymupdf)
"""

from pathlib import Path

import pymupdf

REPO = Path(__file__).resolve().parent.parent
PDF_DIR = REPO / "out" / "pdf" / "s20"
OUT_PDF = REPO / "figures-pdf" / "Figure-S20-Medication.pdf"
OUT_PNG = REPO / "figures-png" / "Figure-S20-Medication.png"

MARGIN = 36.0   # pt
HGAP = 24.0     # between panels a and b
VGAP = 26.0     # between rows
LETTER_W = 16.0 # space reserved left of each panel for its letter

panels = {k: pymupdf.open(PDF_DIR / f"s20{k}.pdf") for k in "abcd"}
ra, rb, rc, rd = (panels[k][0].rect for k in "abcd")

page_w = 2 * MARGIN + LETTER_W + ra.width + HGAP + LETTER_W + rb.width
page_h = 2 * MARGIN + max(ra.height, rb.height) + VGAP + rc.height + VGAP + rd.height

out = pymupdf.open()
page = out.new_page(width=page_w, height=page_h)


def place(key, x, y):
    page.insert_text(pymupdf.Point(x, y + 13), key, fontsize=14, fontname="hebo")
    r = panels[key][0].rect
    page.show_pdf_page(pymupdf.Rect(x + LETTER_W, y, x + LETTER_W + r.width, y + r.height),
                       panels[key], 0)


place("a", MARGIN, MARGIN)
place("b", MARGIN + LETTER_W + ra.width + HGAP, MARGIN)
y = MARGIN + max(ra.height, rb.height) + VGAP
place("c", MARGIN, y)
y += rc.height + VGAP
place("d", MARGIN, y)

out.save(OUT_PDF)
page.get_pixmap(dpi=300).save(OUT_PNG)
print("wrote", OUT_PDF)
print("wrote", OUT_PNG)
