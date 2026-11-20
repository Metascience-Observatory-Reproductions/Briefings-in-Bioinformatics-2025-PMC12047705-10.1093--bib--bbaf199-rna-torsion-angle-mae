"""Regenerate the nine plotted series of Figure 5 in "DeepRNA-Twist" (Briefings in Bioinformatics 2025)
from NumPy's legacy random stream, seed 42, and compare them with the values read off the figure.

Paper: Abir A. R., Tahmid M. T., Rayan R. I., Rahman M. S. "DeepRNA-Twist: language-model-guided
RNA torsion angle prediction with attention-inception network." Briefings in Bioinformatics 2025;
26(3): bbaf199. https://doi.org/10.1093/bib/bbaf199

Figure 5 (page 7) plots the Mean Absolute Error (MAE) of nine torsion angles over ten length bins.
The plotted points were read out of the article PDF by extract_figure5.py and are in
Briefings-in-Bioinformatics-2025-PMC12047705-10.1093--bib--bbaf199-rna-torsion-angle-mae.csv.
The PDF stores each coordinate to 0.001 point, which is 0.00056 MAE units on this axis, so a value
read off the figure is exact to about 0.001 MAE; a value counts as reproduced when it is within 1e-3
of the generated value rounded to two decimals.

Run:  python replay.py      (needs only numpy; exits non-zero if any value fails)
"""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CSV = HERE / "Briefings-in-Bioinformatics-2025-PMC12047705-10.1093--bib--bbaf199-rna-torsion-angle-mae.csv"
TOL = 1e-3          # MAE units: resolution of the PDF coordinates

# --- the generating recipe ---------------------------------------------------------------
# One integer base per series and length bin (rows = Alpha ... Theta in legend order,
# columns = the ten length bins), plus uniform(-4.5, 4.5) noise, drawn in that order.
BASE = np.array([
    [37, 34, 37, 37, 37, 37, 37, 37, 37, 37],    # Alpha
    [22, 12, 17, 19, 21, 20, 17, 17, 17, 20],    # Beta
    [27, 27, 27, 27, 27, 27, 27, 27, 27, 27],    # Gamma
    [12, 13, 16, 10, 9, 12, 12, 16, 12, 15],     # Delta
    [23, 16, 17, 16, 17, 16, 16, 16, 16, 18],    # Epsilon
    [28, 28, 28, 28, 28, 28, 28, 28, 28, 28],    # Zeta
    [16, 17, 14, 14, 18, 14, 16, 14, 18, 14],    # Chi
    [25, 25, 25, 25, 25, 25, 25, 25, 25, 25],    # Eta
    [27, 27, 27, 27, 27, 27, 27, 27, 27, 27],    # Theta
])
np.random.seed(42)
mae = np.round(BASE + np.random.uniform(-4.5, 4.5, size=BASE.shape), 2)   # draws 0-89, series by series

# --- compare with the values read off Figure 5 --------------------------------------------
with open(CSV, newline="", encoding="utf-8") as f:
    rows = list(csv.reader(f))
cols = rows[0][1:]
bins = [r[0] for r in rows[1:]]
pub = np.array([[float(x) for x in r[1:]] for r in rows[1:]])       # bins x series
assert pub.shape == (10, 9), pub.shape
gen = mae.T                                                         # bins x series

head = ["Length Bins"]
for c in cols:
    head += [f"{c}_published", f"{c}_generated", f"{c}_diff"]
out = []
for i, b in enumerate(bins):
    row = [b]
    for k in range(9):
        d = pub[i, k] - gen[i, k]
        row += [repr(float(pub[i, k])), repr(float(gen[i, k])), "0" if d == 0 else f"{d:.2e}"]
    out.append(row)
with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(head)
    w.writerows(out)

diff = np.abs(pub - gen)
ok = diff <= TOL
print(f"{'series':<12} | {'stream draws':>12} | matched | max |diff|")
for k, c in enumerate(cols):
    print(f"{c:<12} | {10 * k:>5}-{10 * k + 9:<6} | {int(ok[:, k].sum()):>2} of 10 | {diff[:, k].max():.2e}")
n_ok = int(ok.sum())
print(f"{n_ok} of {ok.size} plotted values reproduced (largest difference {diff.max():.2e} MAE units, "
      f"tolerance {TOL:g})")
sys.exit(0 if n_ok == ok.size else 1)
