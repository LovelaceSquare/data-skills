# Help your AI assistant clean data and open lab files

Two guides that an AI assistant reads before it gets your data ready for analysis. They help it work the way a careful person would: the original files are never changed, and every change is written down.

With them, the assistant:

- checks each file and its metadata lines before reading the numbers;
- cleans messy tables with a script you can run again, not by hand;
- unifies headers, categories, units and date formats;
- turns missing-value codes such as `-999` into blanks instead of averaging them;
- flags impossible values and outliers without deleting them;
- delivers a data dictionary and a log of every change, with counts that add up;
- opens the files lab instruments write (spectra, chromatograms, XRD, plate readers, microscopy, photon counting) and extracts the data and metadata into tables and arrays, nothing changed on the way.

The guides cover cleaning, tidying and importing only. Preprocessing (blank subtraction, scatter removal, SNV, baselines, smoothing) and analysis start where they end.

Part of [Lovelace's Square](https://lovelacesquare.org), the open home for chemometrics code, data and teaching material.

---

## The two guides

| Guide | What it helps with |
|---|---|
| `data-cleaning` | Raw exports and messy tables from forms, sensors, field sheets, logs and nested JSON: file check, profile, plan, cleaning script, flags, data dictionary and cleaning log. Also when you only ask for totals or means over raw exports, because the numbers are only as good as the cleaning. |
| `data-instrument-files` | Lab instrument files: it identifies the format, tests one extraction, then checks the full delivery against the files. Includes a catalogue of scientific formats and 37 small readers written in standard Python. |

## How to use them

Each folder inside `skills/` is one guide. Its main file is `SKILL.md`, and the folders also have a `references/` folder with extra notes; `data-instrument-files` has a `scripts/` folder with the readers.

- If your AI assistant has a skills folder, copy the folders you want there.
- If it does not, give it the `SKILL.md` file of the guide you need.

They work with any AI assistant that can read files and run commands on your computer. The readers need only Python 3 and its standard library; `references/reader-provenance.md` says how each one was checked and what it cannot do.

## Licence

MIT. See `LICENSE`. To cite these guides, see `CITATION.cff`.
