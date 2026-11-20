# Reproducing data in "DeepRNA-Twist: language-model-guided RNA torsion angle prediction with attention-inception network" with a random number generator

**Summary**

- All 90 points plotted in Figure 5 (page 7) of the article, the Mean Absolute Error (MAE) of nine torsion angles in ten sequence-length bins, are reproduced by one NumPy program: an integer "base" value plus `np.random.uniform(-4.5, 4.5)` noise, rounded to two decimals, after `np.random.seed(42)`.
- The nine series use stream positions 0-89 consecutively, in legend order (ten draws per series). The automated screen had flagged only one series (Eta, positions 70-79); the other eight were found here.
- The Figure 5 caption says "Variation of MAE with respect to the length (number of nucleotides) of RNA sequences." The text presents it as the model's performance, and nothing in the article says the values were simulated.
- The match is to the precision of the figure: every point is within 0.00066 MAE units of the generated two-decimal value, against 0.0051 from the unrounded value.

**Paper.** Abir A. R., Tahmid M. T., Rayan R. I., Rahman M. S. "DeepRNA-Twist: language-model-guided
RNA torsion angle prediction with attention-inception network." *Briefings in Bioinformatics* 2025; 26(3): bbaf199.
[doi:10.1093/bib/bbaf199](https://doi.org/10.1093/bib/bbaf199) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC12047705). Department of Computer Science and
Engineering, Bangladesh University of Engineering and Technology (BUET).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Figure

Figure 5 is a line plot with nine series (Alpha (α) to Theta (θ), one per torsion or pseudo-torsion angle)
over ten "Length Bins" (1-47, 47-63, ..., 171-186), y axis "Mean Absolute Error (MAE)". Caption:
"Variation of MAE with respect to the length (number of nucleotides) of RNA sequences." The Results text
(Performance on SPOT-RNA-1D dataset) says: "the prediction performance is not sensitive to the length of
RNA sequences, as shown in Fig. 5. The MAE remains relatively stable across different RNA length bins, with
no significant upward or downward trends. This indicates that DeepRNA-Twist generalizes well across RNA
molecules of varying lengths." The figure does not name its test set; the last bin, 171-186, matches the
maximum length of TS1 (186) in Table 1. The article has no data availability statement; it gives
https://github.com/abrarrahmanabir/DeepRNA-Twist for the source code. The per-bin values are not in any
table, so the only published form is the figure itself.

Figure 5 is a vector graphic. `extract_figure5.py` reads the 90 polyline vertices from the PDF and
converts them to MAE with the y-axis tick marks (0 to 60); the result is
`Briefings-in-Bioinformatics-2025-PMC12047705-10.1093--bib--bbaf199-rna-torsion-angle-mae.csv`
(raw PDF coordinates are in `figure5_pdf_coordinates.csv`). These "published" values are therefore
read off the figure, exact to about 0.001 MAE (the PDF stores 0.001 point, 0.00056 MAE).

## Finding

```python
import numpy as np

# integer base per series (rows: Alpha, Beta, Gamma, Delta, Epsilon, Zeta, Chi, Eta, Theta)
# and length bin (columns: 1-47, 47-63, 63-78, 78-94, 94-109, 109-124, 124-140, 140-155, 155-171, 171-186)
base = np.array([
    [37, 34, 37, 37, 37, 37, 37, 37, 37, 37],
    [22, 12, 17, 19, 21, 20, 17, 17, 17, 20],
    [27, 27, 27, 27, 27, 27, 27, 27, 27, 27],
    [12, 13, 16, 10,  9, 12, 12, 16, 12, 15],
    [23, 16, 17, 16, 17, 16, 16, 16, 16, 18],
    [28, 28, 28, 28, 28, 28, 28, 28, 28, 28],
    [16, 17, 14, 14, 18, 14, 16, 14, 18, 14],
    [25, 25, 25, 25, 25, 25, 25, 25, 25, 25],
    [27, 27, 27, 27, 27, 27, 27, 27, 27, 27],
])

np.random.seed(42)
mae = np.round(base + np.random.uniform(-4.5, 4.5, size=base.shape), 2)   # 90 draws, series by series
print(mae)
```

- **Distribution.** Each plotted value is `base - 4.5 + 9u` with `u` uniform on [0, 1), i.e. a base value plus uniform noise of half-width 4.5, rounded to two decimals. The bases are integers: constant (27, 28, 25, 27) for Gamma, Zeta, Eta and Theta; 37 for Alpha except 34 in the second bin; varying integers for Beta, Delta, Epsilon and Chi.
- **Stream positions.** Alpha uses draws 0-9, Beta 10-19, and so on to Theta 80-89. This is the order a program would draw them in (series by series, bins within a series).
- **Derived columns.** None; the plotted values are the generated values themselves (rounded values, as in the figure).
- **Disclosure.** The paper does not say the plotted values were generated or simulated.
- **Run.** `python replay.py` regenerates the 90 values, compares each with the figure and writes `compare.csv` (`published`, `generated`, `diff` per series). It prints:

      90 of 90 plotted values reproduced (largest difference 6.58e-04 MAE units, tolerance 0.001)

## Published vs generated values

First and last length bins for each series (from `compare.csv`, which has all ten bins):

<table>
<tr><th rowspan="2">Series (Figure 5 legend)</th><th colspan="2">1-47</th><th colspan="2">171-186</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>Alpha (α)</td><td>35.87</td><td>35.87</td><td>38.87</td><td>38.87</td></tr>
<tr><td>Beta (β)</td><td>17.69</td><td>17.69</td><td>18.12</td><td>18.12</td></tr>
<tr><td>Gamma (γ)</td><td>28.01</td><td>28.01</td><td>22.92</td><td>22.92</td></tr>
<tr><td>Delta (δ)</td><td>12.97</td><td>12.97</td><td>14.46</td><td>14.46</td></tr>
<tr><td>Epsilon (ε)</td><td>19.60</td><td>19.60</td><td>15.16</td><td>15.16</td></tr>
<tr><td>Zeta (ζ)</td><td>32.23</td><td>32.23</td><td>26.43</td><td>26.43</td></tr>
<tr><td>Chi (χ)</td><td>15.00</td><td>15.00</td><td>18.38</td><td>18.38</td></tr>
<tr><td>Eta (η)</td><td>27.45</td><td>27.45</td><td>21.54</td><td>21.54</td></tr>
<tr><td>Theta (θ)</td><td>30.27</td><td>30.27</td><td>26.75</td><td>26.75</td></tr>
</table>

## Figure overlays

Red ring: a published point that the generator reproduces. Black `+`: the generated value, at the point's own length-bin position (`python make_overlays.py`). All 90 points are reproduced, so there are no grey rings.

![Figure 5: 90 of 90 points reproduced](overlays/figure_5_overlay.png)

Figure 5 of Abir et al. 2025 (CC BY-NC 4.0), with markers added.

![Figure 5, first four length bins, close-up](overlays/figure_5_zoom_low_series.png)

Close-up of Figure 5 of Abir et al. 2025 (CC BY-NC 4.0), with markers added.

## Supporting observations (`python checks.py`)

1. **Offsets are integers.** For all 90 points, (value - 9u + 4.5) is within 0.0051 of an integer (up to 0.005 is expected from two-decimal rounding). An arbitrary offset would do so with probability about 0.01 per point.
2. **Two-decimal rounding.** The largest difference between the figure and the unrounded generated value is 0.0051; to the two-decimal value it is 0.00066, eight times smaller. Regenerating each PDF y coordinate from the two-decimal values gives at most 0.0012 point from the stored coordinate.
3. **Base values.** Four series have one base for all ten bins, and Alpha has 37 in nine bins and 34 in one. The other four use bases between 9 and 23.
4. **Table 2 does not match the figure.** The series means (36.88, 17.26, 26.10, 12.78, 16.24, 28.68, 15.21, 24.59, 27.22) are not the DeepRNA-Twist rows for VL, TS1, TS2 or TS3. The bins hold different numbers of nucleotides, so an unweighted mean need not equal Table 2, but TS1 Delta (12.79) is the only entry within 0.05.

## Not explained

- **The base values.** Why the bases are integers, and how they were chosen (for example by hand, as illustrative levels), is unknown.
- **Whether other figures or tables use the same stream.** The screen flagged nothing else in this paper; no further search was done here.

## Open checks

- The source-code repository named in the paper may hold the per-bin results; it was not consulted.
- No earlier version (preprint or thesis) was searched for.
- Which test set Figure 5 shows, and the number of nucleotides per bin, are not stated, so the series cannot be recomputed from Table 2.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access PDF figure screen, 2026-11-20).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

This repository documents one paper. A short script reproduces values that the paper
presents as data or results exactly from a standard random-number generator with a
well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
authors probably used that language), so you do not need to trust any detection tool: run
them and compare the output with the published values.

The match was replayed independently and reviewed against the paper's text. The scripts and
this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
cell it reports as reproduced equals the published value, and any published cell that does
not reproduce is listed under "Not explained".

**Reading it.** A reproduced column shows that the published numbers equal a generator's
output. It does not show how they got there. There can be innocent explanations, such as a
placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
anonymisation. The sections above state what the paper says about the values and what is
still unexplained.

## Technical notes

- NumPy's legacy `RandomState` (Mersenne Twister, `np.random.seed(42)`) is used; `uniform(-4.5, 4.5, size)` is `-4.5 + 9 * random_sample()` per value, in row-major order, so each value consumes one double (two 32-bit words).
- The PDF coordinates are stored to 0.001 point; the axis runs 0 to 60 over 107.80 points (1.7966 points per MAE unit).
- "Reproduced" means within 1e-3 MAE of the two-decimal generated value, the resolution of the vector figure; the actual largest difference is 6.6e-4.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC12047705.1/PMC12047705.1.pdf [page 7], y 'p7-fam2' | `np.random.seed(42)`, then `283.45304962964303 + -16.172598117498833 * np.random.random_sample(80)` | `rng(42)`, then `283.45304962964303 + -16.172598117498833 * rand(80, 1)` | 70–79 | 0 of 9 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **MATLAB.** `rng(seed); rand` gives the same stream as NumPy's `RandomState(seed).random_sample`;
  `rng('default')` is seed 5489. `replay.m` runs in MATLAB and in GNU Octave (Octave loads the
  MT19937 state file).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `Briefings-in-Bioinformatics-2025-PMC12047705-10.1093--bib--bbaf199-rna-torsion-angle-mae.csv` | the 90 plotted MAE values read off Figure 5, with the paper's series names |
| `figure5_pdf_coordinates.csv` | raw PDF y coordinates and the axis tick positions |
| `extract_figure5.py` | reads the two CSV files above from the article PDF (needs PyMuPDF and the PDF in `sources/`) |
| `replay.py` | regenerates the 90 values (NumPy only), compares them, writes `compare.csv`, exits non-zero on a mismatch |
| `compare.csv` | published, generated and diff for every value |
| `checks.py` | the supporting observations |
| `make_overlays.py`, `overlays/` | draws the red rings and black `+` markers on Figure 5 of the article PDF (needs PyMuPDF, NumPy, matplotlib); writes `overlays/*.png` and `figure5_points_xy.csv` (page position of each point) |
| `requirements.txt` | `numpy`, `pymupdf`, `matplotlib` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.m` (MATLAB/Octave), and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python make_overlays.py
cd rngdetect_replay_kit && python replay.py && octave --no-gui --quiet replay.m
```

**Funding stated** (Funding). "M Saifur Rahman is partially supported by basic research grant from BUET."
