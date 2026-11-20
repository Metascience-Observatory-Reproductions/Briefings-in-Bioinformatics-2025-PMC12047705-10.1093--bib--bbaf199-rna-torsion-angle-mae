"""Overlay the generated values on Figure 5 (page 7) of the article PDF.

Two panels of the same crop of the page:
  left   Figure 5 as published;
  right  the same figure with
           - every point that replay.py reproduces circled in red,
           - the generated value (integer base + np.random.uniform(-4.5, 4.5), rounded to two decimals,
             after np.random.seed(42)) drawn as a black + at the point's own x position and the y position
             of the generated value,
           - points that are not reproduced circled in grey (there are none in this figure),
           - each series labelled with its stream positions and base values.

Writes overlays/figure_5_overlay.png and overlays/figure_5_zoom_low_series.png, and
figure5_points_xy.csv (the page position of each of the 90 plotted points).
Needs PyMuPDF, NumPy and matplotlib, the article PDF in sources/, and compare.csv (written by replay.py).

Run:  python make_overlays.py
"""
import csv
from pathlib import Path

import fitz
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = Path(__file__).resolve().parent
PDF = HERE / "sources" / "10.1093--bib--bbaf199.pdf"
PAGE = 7                                   # Figure 5 is on page 7
COORDS = HERE / "figure5_pdf_coordinates.csv"
COMPARE = HERE / "compare.csv"
POINTS_XY = HERE / "figure5_points_xy.csv"
OUT = HERE / "overlays"
ZOOM = 6                                   # render scale (pixels per pt)
TOL = 1e-3                                 # tolerance of replay.py (MAE units)
RED = "#d62728"
GREY = "0.55"

SERIES = ["Alpha (α)", "Beta (β)", "Gamma (γ)", "Delta (δ)", "Epsilon (ε)", "Zeta (ζ)", "Chi (χ)",
          "Eta (η)", "Theta (θ)"]          # legend order, which is also the draw order (ten draws each)
BASE = [  # integer base per series and length bin, as in replay.py (used only for the labels)
    [37, 34, 37, 37, 37, 37, 37, 37, 37, 37],
    [22, 12, 17, 19, 21, 20, 17, 17, 17, 20],
    [27] * 10,
    [12, 13, 16, 10, 9, 12, 12, 16, 12, 15],
    [23, 16, 17, 16, 17, 16, 16, 16, 16, 18],
    [28] * 10,
    [16, 17, 14, 14, 18, 14, 16, 14, 18, 14],
    [25] * 10,
    [27] * 10,
]


def label_for(k):
    b = BASE[k]
    base = f"{b[0]} (all bins)" if len(set(b)) == 1 else " ".join(str(v) for v in b)
    return f"{SERIES[k].split()[0]} draws {10 * k}-{10 * k + 9}: {base}"


def render(page, clip):
    pix = page.get_pixmap(matrix=fitz.Matrix(ZOOM, ZOOM), clip=clip)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[..., :3]


def read_points(page):
    """x and y (PDF points) of the 90 polyline vertices, series in legend order."""
    lines = [d for d in page.get_drawings() if d["type"] == "s" and len(d["items"]) == 9]
    assert len(lines) == 9
    pts = []
    for d in lines:
        xs = [d["items"][0][1].x] + [it[2].x for it in d["items"]]
        ys = [d["items"][0][1].y] + [it[2].y for it in d["items"]]
        pts.append((xs, ys))
    return pts


def main():
    OUT.mkdir(exist_ok=True)
    doc = fitz.open(PDF)
    page = doc[PAGE - 1]

    # published y positions (written by extract_figure5.py) and the axis calibration
    rows = list(csv.reader(open(COORDS, encoding="utf-8")))
    bins = [r[0] for r in rows[1:11]]
    y_pub = np.array([[float(v) for v in r[1:]] for r in rows[1:11]])            # bins x series
    y0, y60 = float(rows[11][1]), float(rows[12][1])                              # PDF y of MAE 0 and 60
    scale = (y0 - y60) / 60.0                                                     # points per MAE unit

    # x positions from the vector graphic; each vertex is matched to its row of the points CSV by y
    xy = read_points(page)
    recs = []
    for k in range(9):
        xs, ys = xy[k]
        for i in range(10):
            assert abs(ys[i] - y_pub[i, k]) < 1e-3, (k, i, ys[i], y_pub[i, k])
            recs.append({"series": SERIES[k], "k": k, "bin": bins[i], "i": i, "x": xs[i], "y": ys[i]})

    # compare.csv: published, generated, diff for every point; reproduced = within replay.py's tolerance
    cmp_rows = list(csv.DictReader(open(COMPARE, encoding="utf-8")))
    assert [r["Length Bins"] for r in cmp_rows] == bins
    for r in recs:
        c = cmp_rows[r["i"]]
        r["published"] = float(c[f"{r['series']}_published"])
        r["generated"] = float(c[f"{r['series']}_generated"])
        r["diff"] = float(c[f"{r['series']}_diff"])
        r["ok"] = abs(r["diff"]) <= TOL
        r["y_gen"] = y0 - r["generated"] * scale                                  # page y of the generated value
        assert abs(r["y"] - (y0 - r["published"] * scale)) < 0.01                 # CSV value and PDF y agree

    with open(POINTS_XY, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["series", "length_bin", "page", "x_pt", "y_pt", "published", "generated",
                    "y_generated_pt", "reproduced"])
        for r in recs:
            w.writerow([r["series"], r["bin"], PAGE, repr(r["x"]), repr(r["y"]), repr(r["published"]),
                        repr(r["generated"]), repr(r["y_gen"]), int(r["ok"])])

    sim = [r for r in recs if r["ok"]]
    other = [r for r in recs if not r["ok"]]

    # crop: plot, axes, tick labels, axis titles and legend of Figure 5 (caption excluded)
    clip = fitz.Rect(305, 205, 556, 340)
    img = render(page, clip)
    ext = [clip.x0, clip.x1, clip.y1, clip.y0]

    def pos(rows_, key="y"):
        return [r["x"] for r in rows_], [r[key] for r in rows_]

    w_in = 8.0
    h_in = w_in * clip.height / clip.width + 0.9
    scale_pt = w_in * 72 / clip.width            # figure points per PDF point of the crop
    ring_s = (2 * 3.1 * scale_pt) ** 2           # ring radius 3.1 PDF points
    plus_s = (2 * 2.3 * scale_pt) ** 2           # cross arms 2.3 PDF points

    fig, axes = plt.subplots(1, 2, figsize=(2 * w_in, h_in), dpi=110)
    for ax in axes:
        ax.imshow(img, extent=ext, interpolation="lanczos")
        ax.set_xlim(clip.x0, clip.x1)
        ax.set_ylim(clip.y1, clip.y0)
        ax.axis("off")
    axes[0].set_title("Figure 5 as published", fontsize=12)
    axes[1].set_title(f"Figure 5: {len(sim)} of {len(recs)} points reproduced by "
                      "NumPy np.random.seed(42); uniform(-4.5, 4.5)", fontsize=12)
    ax = axes[1]
    if other:
        ax.scatter(*pos(other), s=ring_s, facecolors="none", edgecolors=GREY, linewidths=1.0)
    ax.scatter(*pos(sim), s=ring_s, facecolors="none", edgecolors=RED, linewidths=1.2)
    ax.scatter(*pos(sim, "y_gen"), s=plus_s, marker="+", color="black", linewidths=1.0)

    # labels in the empty upper part of the plot (MAE 42-60): stream positions and bases
    lx = 338.0
    ytop = y60 + 3.2
    ax.text(lx, ytop, "value = base + np.random.uniform(-4.5, 4.5), rounded to 2 decimals; "
            "integer bases per length bin:", fontsize=6.3, color=RED, ha="left", va="top")
    for k in range(9):
        col, row = divmod(k, 5)
        ax.text(lx + col * 84, ytop + 5.2 + row * 5.0, label_for(k), fontsize=6.3, color=RED, ha="left",
                va="top")

    handles = [
        Line2D([], [], ls="", marker="o", mfc="none", mec=RED, ms=9, label="published point, reproduced"),
        Line2D([], [], ls="", marker="+", color="black", ms=9, label="generated value"),
    ]
    if other:
        handles.append(Line2D([], [], ls="", marker="o", mfc="none", mec=GREY, ms=9,
                              label="published point, not reproduced"))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=len(handles), fontsize=11, frameon=False)
    fig.text(0.5, 0.075, f"largest |published - generated| in this figure: "
             f"{max(abs(r['diff']) for r in sim):.5f} MAE units", ha="center", fontsize=10, color="0.3")
    fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.13, wspace=0.03)
    fig.savefig(OUT / "figure_5_overlay.png")
    plt.close(fig)

    # close-up of the crowded lower part (Delta, Chi, Epsilon, Beta), bins 1-3 to show the + sits in each ring
    zc = fitz.Rect(327, 254, 402, 308)
    zimg = render(page, zc)
    zscale = 7.0 * 72 / zc.width
    zring = (2 * 2.9 * zscale) ** 2
    zplus = (2 * 2.2 * zscale) ** 2
    zin = [r for r in sim if zc.x0 < r["x"] < zc.x1 and zc.y0 < r["y"] < zc.y1]
    fz, axz = plt.subplots(figsize=(7.0, 7.0 * zc.height / zc.width + 0.8), dpi=130)
    axz.imshow(zimg, extent=[zc.x0, zc.x1, zc.y1, zc.y0], interpolation="lanczos")
    axz.scatter(*pos(zin), s=zring, facecolors="none", edgecolors=RED, linewidths=1.3)
    axz.scatter(*pos(zin, "y_gen"), s=zplus, marker="+", color="black", linewidths=1.1)
    axz.set_xlim(zc.x0, zc.x1)
    axz.set_ylim(zc.y1, zc.y0)
    axz.axis("off")
    axz.set_title("Figure 5, close-up of the first four length bins (1-47 to 78-94)\n"
                  "red ring = published point, black + = generated value", fontsize=10)
    fz.tight_layout()
    fz.savefig(OUT / "figure_5_zoom_low_series.png")
    plt.close(fz)
    print("wrote", sorted(p.name for p in OUT.glob("*.png")), f"{len(sim)} of {len(recs)} reproduced")


if __name__ == "__main__":
    main()
