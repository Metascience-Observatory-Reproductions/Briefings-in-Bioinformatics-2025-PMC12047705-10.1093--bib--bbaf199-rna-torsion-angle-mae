"""Read the plotted points of Figure 5 (page 7) out of the article PDF.

Figure 5 is a vector graphic: each of the nine series is a polyline with one marker per length
bin, and the y axis has tick marks at 0, 10, ..., 60. This script reads the polyline vertices
(PDF y coordinates, in points), converts them to Mean Absolute Error with the tick marks, and
writes two files:

  <csv name>.csv               the MAE read off the figure (this is what replay.py compares)
  figure5_pdf_coordinates.csv  the raw PDF y coordinates and the tick positions

It needs PyMuPDF (`pip install pymupdf`) and the article PDF in sources/. It is not needed to run
replay.py or checks.py, which read the CSV files committed here.

Run:  python extract_figure5.py
"""
import csv
from pathlib import Path

import fitz  # PyMuPDF

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1093--bib--bbaf199.pdf"
OUT = HERE / "Briefings-in-Bioinformatics-2025-PMC12047705-10.1093--bib--bbaf199-rna-torsion-angle-mae.csv"

SERIES = ["Alpha (α)", "Beta (β)", "Gamma (γ)", "Delta (δ)", "Epsilon (ε)", "Zeta (ζ)", "Chi (χ)",
          "Eta (η)", "Theta (θ)"]                     # legend order of Figure 5, which is also draw order
BINS = ["1-47", "47-63", "63-78", "78-94", "94-109", "109-124", "124-140", "140-155", "155-171",
        "171-186"]                                    # x tick labels printed under the plot

page = fitz.open(PDF)[6]                              # page 7
draw = page.get_drawings()
# y-axis tick marks: short horizontal lines at x = 324.5-325.6, from the value 0 (bottom) to 60
ticks = sorted((d["rect"].y0 for d in draw if d["type"] == "fs" and 324 < d["rect"].x0 < 325
                and abs(d["rect"].x1 - d["rect"].x0 - 1.134) < 0.01 and d["rect"].y0 < 330), reverse=True)
assert len(ticks) == 7, ticks
y0, y60 = ticks[0], ticks[-1]                         # PDF y of MAE = 0 and MAE = 60
scale = (y0 - y60) / 60.0                             # points per MAE unit
lines = [d for d in draw if d["type"] == "s" and len(d["items"]) == 9]   # the 9 series polylines
assert len(lines) == 9
ys = [[it[1].y for it in d["items"]][:1] + [it[2].y for it in d["items"]] for d in lines]

with open(OUT, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["Length Bins"] + SERIES)
    for i, b in enumerate(BINS):
        w.writerow([b] + [repr((y0 - ys[k][i]) / scale) for k in range(9)])
with open(HERE / "figure5_pdf_coordinates.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["Length Bins"] + SERIES)
    for i, b in enumerate(BINS):
        w.writerow([b] + [repr(ys[k][i]) for k in range(9)])
    w.writerow(["tick MAE=0 (pdf y)", repr(y0)] + [""] * 8)
    w.writerow(["tick MAE=60 (pdf y)", repr(y60)] + [""] * 8)
print(f"wrote {OUT.name} and figure5_pdf_coordinates.csv: 9 series x 10 bins, "
      f"{scale:.6f} points per MAE unit")
