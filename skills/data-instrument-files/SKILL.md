---
name: data-instrument-files
description: Use to open lab instrument files and extract their data (spectra, chromatograms, XRD, microscopy, plates). Not preprocessing or models.
---

# Importing lab instrument exports

From the files an instrument writes to a clean table and the matrix or cube a
model needs, with nothing lost or changed on the way. Neighbours:
preprocessing (blank subtraction, scatter removal, SNV, baselines,
Savitzky-Golay) and modelling are separate tasks; generic CSV, Excel and .mat
reading is `python-data-files` / `matlab-data-files`; general messy
tables (surveys, field sheets) are `data-cleaning`.

## Every answer, in short

1. Establish what the person will do with the data, where they will use it
   and what they need delivered. Ask only for missing decisions that matter.
2. Identify the format and choose how to open it. Use the usual reader for
   familiar formats; for unfamiliar or instrument-specific files, follow
   the compatibility checks below.
3. Read metadata and map the contents provisionally. Test the proposed
   interpretation on a sample of each relevant kind of sheet, block or
   acquisition before planning the full extraction.
4. Plan what goes into the output and how to verify it: source locations,
   values, axes, labels, units and the mapping from input to output.
5. Check axes of comparable files against each other. A different range or
   step is reported, never interpolated silently. Flags such as
   `OVRFLW`, `Saturated`, clipped flat tops and over-range
   absorbances are marked, not turned into 0, NaN without a note, or the max.
6. Extract and verify the full set. Deliver the agreed format and an import
   log. Keep metadata and axes with the data or in clearly linked files.
7. The reply itself names every flag found (kind, where, how many) and what
   it means for using the data: a sample whose replicates are all flagged
   cannot be quantified as measured. It also gives the metadata that affects
   comparability (dates read, units, settings that differ).

Steps 3–6 run as two verification loops: first on one sample of each kind,
then on the full set. The output is never delivered until the checks agree.

```mermaid
flowchart TD
  goal[1. Goal and delivery format] --> id[2. Identify format: signature, not suffix]
  id --> q{Bundled reader in the catalogue?}
  q -- yes --> rd[Run the bundled reader in scripts/]
  q -- no --> alt[Usual reader, text layout or source export]
  rd --> map[3. Metadata and provisional map]
  alt --> map
  subgraph A[Loop A: one sample of each kind]
    exA[Extract sample] --> chk[Checks: counts vs header, 3 hand values,
    paired export, physical sense, quick plot]
    chk --> okA{All agree?}
    okA -- no --> diag[Find the cause: byte order, scale,
    reversed axis, units, skipped records]
    diag --> fix[Fix the reading, never the output]
    fix --> n{3 tries failed?}
    n -- no --> exA
  end
  map --> exA
  n -- yes --> block[Stop: report the blocker and the export or sample needed]
  okA -- yes --> exB
  subgraph B[Loop B: full set]
    exB[Extract all] --> chkB[Same checks + files read = files found]
    chkB --> okB{All agree?}
  end
  okB -- no --> diag
  okB -- yes --> out[Deliver data, metadata and import log:
  verified / internal only / not read, per file]
  rd -. limits .-> prov[(references/reader-provenance.md)]
  q -. formats .-> cat[(references/scientific-format-catalogue.md)]
```

## Ground rules

- The raw folder is read-only: copy or read in place, write elsewhere
  (`data/import/`). Keep the raw files' names in the outputs.
- Import is not preprocessing: no blank subtraction, smoothing, scatter
  removal, normalisation or averaging of replicates unless the owner asks,
  and then as a separate, logged step after the import is verified.
- Sample identity comes from an explicit mapping, never from guessing.

## 1. Establish the goal and open the files

Record the intended use and the delivery format or application, such as
an Excel workbook, a CSV table or a MATLAB array with labelled axes. Ask
about the programming language when the person needs to reuse the script.
For a plain text file or workbook, start with a reader that can inspect it
without modifying the file. For an unfamiliar file, identify the actual
format using the signature or internal structure, instrument, software
and version when available. Treat the suffix as a clue; preserve any
companion files and whole acquisition folders.

Use [the scientific format catalogue](references/scientific-format-catalogue.md)
to choose a reader and check exactly what it supports. If a reader cannot
recover everything needed, try an export from the source software on one
representative acquisition. Specify the axes, units, coordinates, labels or
metadata that export needs to preserve. If neither route is available,
report the blocker and the exact export or sample you need. Keep partial
recoveries labelled as such.

### Inspect and test the structure

For text, inspect raw bytes and representative sections of each layout.
For a workbook, inventory sheets, tables, used ranges, merged headers,
hidden rows and formula cells as relevant. Use a visual preview of the
ambiguous area when layout, formatting or labels may carry meaning.
Distinguish observed facts from your interpretation of them. Read a small
sample from each relevant layout and compare its structure with the source.

```bash
head -c 64 file | od -c | head      # BOM? \377\376 = UTF-16 LE, 357 273 277 = UTF-8 BOM
head -n 15 file; tail -n 15 file    # header, footer, separators, decimal mark
```

In PowerShell: `Get-Content -LiteralPath file -TotalCount 15` and
`Get-Content -LiteralPath file -Tail 15` once it is known to be text.
For a binary header, read only the bytes you need.

- Chromatography and some instrument software export **UTF-16**: pandas
  then fails or reads `\x00` between letters. Open with
  `encoding="utf-16"` (it reads the BOM).
- Decimal comma with `;` separator (Spanish Windows locale): `sep=";",
  decimal=","`. A decimal comma *and* comma separator in one file cannot be
  parsed safely: ask for a re-export.
- Count header lines instead of guessing `skiprows`; find the data start by
  the first line that parses as numbers. Some exports put method details
  after the data (UV-Vis software often does): stop at the first blank or
  non-numeric line.
- Several blocks in one file (plate results then layout; one block per
  sample): split on the block titles.

## 2. Metadata

Parse `key: value` lines into a dict per file and save
`import/metadata.csv` (one row per file, raw text kept). Check what matters
for comparability across files: same instrument, slits/SBW, integration
time, PMT voltage, detector wavelength, units (Abs vs %T, a.u. vs counts).
A date like `12/11/2026` is ambiguous: decide from the software's locale or
an unambiguous date in the same files, state the reading and keep the raw
string.

Before full extraction, record which files, sheets or blocks will be read,
what each row or array dimension means, which fields and units are carried
through, and what checks will confirm that the output is complete. For a
map, retain the acquisition order and the coordinate attached to each
measurement. Ask when unresolved interpretations would change the result.

## 3. Sample names and mapping

- Extract the ID from the file name with an explicit pattern written for
  that folder's naming (`re.fullmatch(r"(?P<id>[A-Za-z]+\d+)_.*\.\w+", name)`,
  adapted), not by position; list the names the pattern does not match.
- Join file list and mapping table with an outer join and report three
  lists: mapped, files without a mapping row, mapping rows without a file.
  A near miss (zero padding, case, separator: `S7` vs `S07`) is proposed,
  not applied.
- Columns for every sample: `sample`, `type` (sample / blank / standard /
  QC), `replicate`, `file`. Blanks and replicates are labelled, not merged.

## 4. Axes

- Read the axis from each file. Check shapes and units, then compare exactly
  (`np.array_equal`) or with a stated tolerance (e.g.
  `np.allclose(a, b, atol=1e-6, rtol=0)` for an absolute tolerance).
- Sort to ascending when a file stores it descending (UV-Vis scans from high
  to low, Aqualog-type excitation headers, wavenumbers 4000→400), and sort
  the values with it.
- Different range, same step and grid: offer a separate common-range array
  and log how many points it omits from each original series. Different
  step or shifted grid: keep each native axis; ask before interpolation and
  record the method if requested.
- Units: nm vs cm⁻¹ (ν̃ = 10⁷ / λ), min vs s, %T vs transmittance fraction.

## 5. Signal flags

- Text flags (`OVRFLW`, `OVER`, `Sat`, `*****`, `>4.000`): value NaN +
  `flag="overflow"`; count them per file and per sample; if every replicate
  of a sample is flagged, say it cannot be quantified (re-run diluted).
- Flag suspected clipped peaks when consecutive points form a plateau at
  the detector limit. If the limit is unknown, record the plateau as a
  candidate and keep the values.
- Absorbance above the instrument's linear range (often quoted around 2–3 AU;
  check the instrument's specification) is flagged as over range, not
  trusted.
- Negative intensities below the excitation line or after blank correction
  are kept as they are; note them.

## 6. Outputs

- For a long table, use `import/long.csv` or the agreed equivalent:
  `sample, type, replicate, file,` axis
  columns (`ex_nm, em_nm` / `wavelength_nm` / `time_min` / `well`), `value`,
  `flag`. One row per measured point.
- For modelling: `X` (samples × variables) with an axis vector, or an EEM cube
  `X[sample, em, ex]` with `em` and `ex` vectors; state the dimension order
  in the file (PARAFAC tools differ). Save with axes and sample IDs:
  `np.savez("eem_cube.npz", X=X, em=em, ex=ex, samples=ids)` or
  `scipy.io.savemat("eem_cube.mat", {...})` for MATLAB.
- `import/import_log.md`: files found/read/skipped, format detected per
  file, encoding, header lines, axis ranges and points, crops, flags with
  counts, mapping problems, and the exact versions of the parsers used.

Per-instrument layouts and parsers: `references/instrument-formats.md`.

## Verify in a loop

Verification is a loop, not a final step. Run it first on one sample of
each kind of file (loop A), then on the full set (loop B). A bundled reader
goes through the same loop: the tests cannot cover every variant.

Checks on every pass:

- **Counts.** Points, spectra, planes, channels or records match what the
  header declares. In loop B, files in folder = files read + files skipped
  (with reason). Shapes printed and explained: every dimension
  named, and any crop given as points before → after, per file.
- **Hand values.** Trace at least three values from the source to the
  output (first, a peak or feature, last), read directly from the bytes or
  text, including a decimal-comma value where applicable.
- **Paired export.** When an export of the same measurement exists (source
  software, trusted viewer, independent reader), compare point by point with
  a stated tolerance. A mismatch may also mean the pair is not the same
  measurement (e.g. reprocessed after export): check before blaming the
  reader.
- **Physical sense.** Axes monotonic and in plausible units, totals agree
  with header sums, no unexplained NaN, metadata table with one row per file
  and units that agree or a reported difference.
- **Quick plot.** One per file type (spectrum, contour of an EEM,
  chromatogram) to catch transposed or reversed axes and absurd scales; show
  it in the reply when useful.

When a check fails:

1. Find the cause: byte order, scale factor, reversed or shifted axis,
   units, skipped records, encoding, wrong block.
2. Fix the reading (reader, parameters or mapping) and extract again. Never
   edit the output to make it agree.
3. After three failed attempts on the same problem, stop. Report what fails,
   what was tried and the export or sample that would settle it. Deliver
   nothing for that file as if it were verified.

Last check before replying: open the delivered files again and compare
each claim of the reply with them (units, axis direction, shape, flags, any
conversion said to be done). A claim the file does not show is corrected in
the file or removed from the reply.

Status per file in `import_log.md`: **verified** (agrees with a paired
export), **internal only** (counts, hand values and physical sense agree, no
export to compare) or **not read** (with the reason). Never call a file
verified without an export comparison.
