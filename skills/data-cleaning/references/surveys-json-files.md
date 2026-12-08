# Code for surveys, JSON exports and folders of files

Contents: many files into one table · multi-choice answers with commas inside options · Likert labels · nested JSON · writing outputs.

Snippets to adapt, not to paste blind: check every count they print.

## Many files into one table

```python
from pathlib import Path
import pandas as pd

RAW = Path("raw/forms")
files = sorted(RAW.glob("*.csv"))
print(len(files), "files")

def sniff(p):
    raw = p.read_bytes()
    enc = "utf-8-sig" if raw.startswith(b"\xef\xbb\xbf") else "utf-8"
    try:
        raw.decode(enc)                  # the whole file: cutting at a fixed byte
    except UnicodeDecodeError:           # count can split an "í" and fake cp1252
        enc = "cp1252"
    first = raw.decode(enc).splitlines()[0]
    sep = ";" if first.count(";") > first.count(",") else ","
    return enc, sep

frames, schema = [], {}
for p in files:
    enc, sep = sniff(p)
    df = pd.read_csv(p, sep=sep, encoding=enc, dtype=str, keep_default_na=False)
    schema[p.name] = list(df.columns)
    df["source_file"] = p.name
    df["source_row"] = range(2, len(df) + 2)   # line in the file, header = 1
    frames.append(df)

for name, cols in schema.items():           # compare before concatenating
    print(name, cols)
```

Then rename every file's headers to one schema with an explicit dict (also
long Google Forms questions → short names), and only then `pd.concat`.
After concatenating, `df.isna().sum()` per column must not show a column that
is empty for a whole file.

## Multi-choice answers with commas inside options

```python
OPTIONS = ["Python", "R", "Mapas (QGIS, ArcGIS)", "Ninguna"]

def split_choices(cell):
    rest, found = cell, []
    for opt in [o for o in OPTIONS if "," in o]:        # options with a comma first
        if opt in rest:
            found.append(opt)
            rest = rest.replace(opt, "")
    tokens = [x.strip() for x in rest.split(",") if x.strip()]
    found += [t for t in tokens if t in OPTIONS]        # whole-option match: "R" ≠ "RStudio"
    other = [t for t in tokens if t not in OPTIONS]
    return found, other

parts = df[q].fillna("").map(split_choices)
for opt in OPTIONS:
    df[f"uses_{opt}"] = parts.map(lambda f: int(opt in f[0])).astype("Int64")
df["uses_other_text"] = parts.map(lambda f: "; ".join(f[1]))
df.loc[df[q].str.strip() == "", [f"uses_{o}" for o in OPTIONS]] = pd.NA  # no answer ≠ 0
# Int64 first: on plain int columns this line turns them into float64.
```

Take the option list from the form itself when available; otherwise from the
profile of the column (count every distinct fragment and look at it).

## Likert labels

```python
LIKERT = {"totalmente en desacuerdo": 1, "en desacuerdo": 2,
          "ni de acuerdo ni en desacuerdo": 3, "de acuerdo": 4,
          "totalmente de acuerdo": 5}
key = df[q].str.split().str.join(" ").str.casefold()   # strip + collapse inner spaces
df["agreement"] = key.map(LIKERT).astype("Int64")
unmapped = key[(key != "") & df["agreement"].isna()].value_counts()
print(unmapped)                              # must be empty or explained
```

Use `pd.Categorical(..., ordered=True)` with the labels when the analysis
needs labels; the numeric code is for ordinal statistics, not means, unless
the owner says so. A numeric form version (1–5) is mapped by its header's
anchors; say which end is high.

## Nested JSON

```python
import json
doc = json.load(open("export.json", encoding="utf-8"))
rows = doc["rows"] if isinstance(doc, dict) else doc
for r in rows:
    r.setdefault("items", [])                 # a missing list raises KeyError below
orders = pd.json_normalize(rows, sep="_", max_level=2)
orders = orders.drop(columns=["items"], errors="ignore")
items = pd.json_normalize(rows, record_path="items", meta=["id"],
                          meta_prefix="order_")
print(len(rows), len(orders), len(items))
```

- `record_path` drops parents whose list is empty (a record without the key
  at all raises `KeyError`, hence the `setdefault`). That is right for the child
  table, so the parent table must come from all records.
- A key missing in a record and a key set to `null` both end as NaN; when
  the difference matters, record it (`"address" in r`).
- A nested object set to `null` (`"address": null`) gives NaN in every
  `address_*` column for that row and adds a column `address` of its own (all
  NaN); drop it after checking. If every record has `null` there, only
  `address` appears.
- Numbers stored as strings (`"qty": "2"`) → `pd.to_numeric(errors="coerce")` and
  count failures. Timestamps with mixed offsets raise `Mixed timezones
  detected` → `pd.to_datetime(col, utc=True)`; keep the original string if
  local time matters.
- Large exports: `pd.read_json(p, lines=True, chunksize=...)` for JSON Lines.

## Writing outputs

```python
OUT = Path("clean"); OUT.mkdir(exist_ok=True)
df.to_csv(OUT / "responses_clean.csv", index=False, encoding="utf-8-sig")
df.to_parquet(OUT / "responses_clean.parquet")   # keeps types; needs pyarrow
```

For Excel readers in Spain, a CSV with `;` and decimal comma, or an .xlsx
(the `ofimatica-spreadsheet-data` skill has the details).
