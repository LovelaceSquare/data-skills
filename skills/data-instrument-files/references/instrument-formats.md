# Instrument export layouts and parsers

Contents: fluorescence EEM (matrix, paired columns, Hitachi) · UV-Vis · HPLC/GC chromatograms · FTIR/NIR JCAMP-DX · plate readers.

Layouts vary with software version and export options: always confirm against
the file's own first and last lines. Snippets assume `numpy as np`,
`pandas as pd`, `from pathlib import Path`.

## Fluorescence EEM

**Matrix layout (Aqualog-type "waterfall"/matrix exports, many generic
exports).** First row: a label then the excitation wavelengths (may be
descending); first column: emission; cells: intensity. Some exports are
transposed (excitation in rows): read the label cell and check which axis
matches the method's ranges.

```python
def read_matrix(p, sep="\t", decimal="."):
    m = pd.read_csv(p, sep=sep, decimal=decimal, index_col=0)
    ex = m.columns.astype(float).to_numpy()
    em = m.index.astype(float).to_numpy()
    I = m.to_numpy(float)                       # shape (em, ex)
    o_ex, o_em = np.argsort(ex), np.argsort(em)
    return em[o_em], ex[o_ex], I[np.ix_(o_em, o_ex)]
```

**Paired-column layout (Cary Eclipse-type CSV).** Row 1: one title per
excitation (`Ex 250`), spanning two columns; row 2: `Wavelength (nm)`,
`Intensity` repeated; then data. Each pair is one emission scan; the
emission columns should be identical across pairs (check). The excitation
comes from the title, so parse it (`re.search(r"(\d+(\.\d+)?)", title)`).

```python
raw = pd.read_csv(p, sep=";", decimal=",", header=None, dtype=str)
titles = raw.iloc[0, ::2].tolist()
ex = np.array([float(re.search(r"\d+(?:[.,]\d+)?", t).group().replace(",", ".")) for t in titles])
body = raw.iloc[2:].apply(lambda c: pd.to_numeric(c.str.replace(",", "."), errors="coerce"))
body = body.dropna(how="all")                  # footer lines, if any, end as NaN rows
ems = body.iloc[:, ::2].to_numpy(); I = body.iloc[:, 1::2].to_numpy()
assert np.allclose(ems, ems[:, [0]]), "emission axes differ between scans"
em = ems[:, 0]
```

Cary exports can append method text after the data; trim it before `float`.
If pandas says "Expected N fields, saw M", a title row has fewer separators
than the data: read with `csv.reader` and pad the rows, don't drop lines.

**Hitachi (FL Solutions) text exports.** Usually a header of `key: value`
lines, then a line such as `Data Points` before a matrix. Find the line, read
from there, and confirm orientation from the header ranges.

**Every EEM:** record ex/em ranges and steps, slits, PMT voltage, integration
time and whether the software already applied corrections (inner filter,
blank, Raman normalisation, instrument correction): exports may say
"corrected" in a file name or header. Do not apply them at import.
A blank is labelled `type=blank` and stored like a sample.

Cube: `X[sample, em, ex]` only once all files share `em` and `ex`. If one
file's range is shorter on the same grid, keep every file at its native
range and offer the cube on the common range as a separate output, logging
the points dropped from each file (SKILL.md, Axes).

## UV-Vis

Common: one pair of columns per sample, a title row with sample names, a
second row `Wavelength (nm), Abs`, wavelengths high → low, and either a
metadata header or a method block after the data. Read the names from the
title row, check each pair's wavelength column, sort ascending, keep units
(Abs, %T, R%). Consecutive points at one identical maximum (a flat cap set
by the software or detector) and values above the linear range are flagged.

## HPLC / GC chromatograms

- **ASCII/CSV exports** (Agilent ChemStation/OpenLab and others): often
  UTF-16 LE with BOM, tab or comma separated, sometimes without a header.
  Time in minutes; signal in mAU (UV/DAD) or pA (FID). The signal
  description (`DAD1 A, Sig=273,4 Ref=360,100`) carries the wavelength,
  bandwidth and reference: keep it in the metadata. Note the decimal comma
  inside it is not a field separator.
- Several signals (DAD channels) come as separate files or columns: one
  column per signal in the long table with its wavelength.
- **Binary data folders** (`.D`): prefer an export from the vendor
  software or the AIA/ANDI netCDF format (`.cdf`, a netCDF-3 file
  `scipy.io.netcdf_file` can read; list `f.variables` to find the signal
  and sampling interval). Open-source readers for vendor binaries exist (e.g.
  the `rainbow-api` package); check that it supports the file's version and
  compare one trace with an ASCII export.
- Flag clipped peaks (flat top at the detector maximum) and say which
  retention times are affected.

## FTIR / NIR — JCAMP-DX

Labelled records (`##KEY=value`) then data. In `##XYDATA=(X++(Y..Y))` each
line starts with an X then several Y values, x stepping by `DELTAX`.

```python
def read_jcamp_affn(p):
    h, ys, x_line = {}, [], []
    for line in Path(p).read_text(encoding="latin-1").splitlines():
        if line.startswith("##"):
            k, _, v = line[2:].partition("=")
            h[k.strip().upper()] = v.strip()
            continue
        if "XYDATA" in h and "END" not in h and line.strip():
            parts = line.replace(",", " ").split()
            x_line.append(float(parts[0])); ys += [float(v) for v in parts[1:]]
    n = int(h["NPOINTS"]); yf = float(h.get("YFACTOR", 1)); xf = float(h.get("XFACTOR", 1))
    x = np.linspace(float(h["FIRSTX"]), float(h["LASTX"]), n)
    y = np.array(ys) * yf
    assert len(y) == n, f"{len(y)} values, NPOINTS={n}"
    assert np.isclose(x_line[0] * xf, x[0]), "first X does not match FIRSTX"
    return x, y, h
```

- This handles plain numbers (AFFN) only. Compressed data (letters such as
  `@ A-I a-i J-R j-r S-Z s` in the Y values: SQZ/DIF/DUP forms) needs a
  parser: the `jcamp` package (`pip install jcamp`; check its function names
  with `python -c "import jcamp; print(dir(jcamp))"`), and compare its
  output length with NPOINTS.
- Multiply by `YFACTOR` (and `XFACTOR`); forgetting it gives values like
  9512 instead of 0.9512.
- `##YUNITS`: `TRANSMITTANCE` may be a fraction (0–1) or percent; check the
  values. Absorbance = −log10(T) with T as a fraction, only if the owner
  wants absorbance, and logged.
- `##XUNITS=1/CM` with x descending is normal; sort ascending for arrays.
- NIR instruments may export `MICROMETERS` or `NANOMETERS`; convert to one
  axis for all files.

## Plate readers

Typical CSV: metadata lines (reader, read mode, wavelength, date,
temperature), then grids with column numbers on top (1–12 for 96 wells,
1–24 for 384) and row letters on the left (A–H, A–P), sometimes one grid per
read or wavelength, and an optional layout grid with well contents. Block
titles and separators vary by software and language: find the grids by
their shape, not by a title.

```python
import csv, re
def is_head(r):                                # a row of column numbers 1..N
    nums = [c.strip() for c in r[1:] if c.strip()]
    return len(nums) >= 12 and nums == [str(i) for i in range(1, len(nums) + 1)]
lines = Path(p).read_text(encoding="utf-8-sig").splitlines()
# the separator is the one that turns some line into a 1..N header
sep = next(d for d in (";", "	", ",") if any(is_head(r) for r in csv.reader(lines, delimiter=d)))
rows = list(csv.reader(lines, delimiter=sep))
grids = []
for i, r in enumerate(rows):
    if not is_head(r):
        continue
    title = next((rows[j][0] for j in range(i - 1, -1, -1) if any(rows[j])), "")
    body = []
    for r2 in rows[i + 1:]:
        if not r2 or not re.fullmatch(r"[A-P]", r2[0].strip()):
            break
        body.append(r2)
    grids.append((title, {(b[0].strip(), c + 1): v.strip()
                          for b in body for c, v in enumerate(b[1:len(r)])}))
for title, g in grids:                          # show, then decide which is which
    print(title, len(g), "wells")
```

Then decide which grid holds values and which holds contents (numbers vs
labels), and build one row per well: `well, row, col, content, raw, value,
flag` (`value` = `raw` with the decimal mark fixed, NaN for text flags,
`flag` = the text). Check that every grid has the same wells.

Report wells read (96, 384), flags per content, replicates per sample, and
samples whose replicates are all flagged.
