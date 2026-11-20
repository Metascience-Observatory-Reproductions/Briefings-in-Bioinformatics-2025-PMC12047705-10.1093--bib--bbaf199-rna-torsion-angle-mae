"""Consistency checks for Figure 5 that need no generator beyond the stream itself.

Reads the values read off Figure 5 and the raw PDF coordinates; needs numpy only.
Run:  python checks.py
"""
import csv
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CSV = HERE / "Briefings-in-Bioinformatics-2025-PMC12047705-10.1093--bib--bbaf199-rna-torsion-angle-mae.csv"


def read(path):
    with open(path, newline="", encoding="utf-8") as f:
        r = list(csv.reader(f))
    return r


def table(rows, n=10):
    return rows[0][1:], np.array([[float(v) for v in x[1:]] for x in rows[1:1 + n]])


cols, pub = table(read(CSV))
pub = pub.T                                           # series x bins
yrows = read(HERE / "figure5_pdf_coordinates.csv")
_, ypdf = table(yrows)
ypdf = ypdf.T
y0, y60 = float(yrows[11][1]), float(yrows[12][1])    # tick rows: MAE 0 and MAE 60
scale = (y0 - y60) / 60
u = np.random.RandomState(42).random_sample(90).reshape(9, 10)       # np.random.seed(42); random_sample(90)

print("1. y-axis calibration from the PDF tick marks")
print(f"   MAE 0 at y = {y0:.3f} pt, MAE 60 at y = {y60:.3f} pt; {scale:.6f} pt per MAE unit; "
      f"one PDF coordinate step (0.001 pt) = {0.001 / scale:.5f} MAE")

print("2. every plotted value is integer base + uniform(-4.5, 4.5) on stream positions 0-89")
# value = base - 4.5 + 9 u, so (value - 9 u + 4.5) must be an integer for every point
b = pub - 9 * u + 4.5
print(f"   (value - 9u + 4.5) is within {np.abs(b - np.round(b)).max():.4f} of an integer for all 90 points "
      f"(up to 0.005 because the plotted values are rounded to 2 decimals); the integers are the 'base' values in replay.py")
dmax = np.abs(b - np.round(b)).max()
print(f"   an arbitrary offset would fall that close to an integer with probability {2 * dmax:.4f} per point")

print("3. rounding to two decimals")
base = np.round(b)
g = base - 4.5 + 9 * u
print(f"   max |published - unrounded generated| = {np.abs(pub - g).max():.5f}")
print(f"   max |published - generated rounded to 2 decimals| = {np.abs(pub - np.round(g, 2)).max():.5f}")
print(f"   the second is {np.abs(pub - g).max() / np.abs(pub - np.round(g, 2)).max():.0f} times smaller: "
      f"the plotted points sit on 2-decimal values")
back = y0 - scale * np.round(g, 2)
print(f"   regenerated PDF y (from the 2-decimal values) vs stored y: max difference "
      f"{np.abs(back - ypdf).max():.5f} pt")

print("4. base values per series")
for k, c in enumerate(cols):
    vals = [int(v) for v in base[k]]
    print(f"   {c:<12} {vals}  {'constant' if len(set(vals)) == 1 else 'varies: ' + str(sorted(set(vals)))}")
print("   Gamma, Zeta, Eta and Theta use one base for all ten bins; Alpha uses 37 for nine bins and 34 for one")

print("5. series means against Table 2 of the paper (DeepRNA-Twist rows, MAE in degrees)")
T = {"VL": [40.32, 17.40, 29.76, 14.83, 17.12, 34.68, 20.20, 29.47, 35.93],
     "TS1": [39.16, 17.67, 28.77, 12.79, 16.98, 29.50, 16.33, 27.12, 28.52],
     "TS2": [35.71, 16.12, 24.29, 13.90, 14.44, 25.00, 15.56, 25.19, 24.96],
     "TS3": [34.13, 16.89, 29.54, 11.30, 19.32, 24.17, 13.92, 22.20, 25.84]}
m = pub.mean(axis=1)
print("   Figure 5 series means:", np.round(m, 2).tolist())
for k, v in T.items():
    d = m - np.array(v)
    print(f"   minus {k}: {np.round(d, 2).tolist()}  (range {d.min():.2f} to {d.max():.2f})")
print("   the bins hold different numbers of nucleotides, so an unweighted mean need not equal Table 2;")
close = [(k, c, j) for k, v in T.items() for j, c in enumerate(cols) if abs(m[j] - v[j]) < 0.05]
print(f"   values within 0.05 of a Table 2 entry: {[(k, c) for k, c, j in close]}; none of the four rows is matched across the nine angles")
