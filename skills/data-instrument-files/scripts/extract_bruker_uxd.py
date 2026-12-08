# SPDX-License-Identifier: MIT
"""Extract one-dimensional patterns from Bruker DIFFRACplus UXD text files (_FILEVERSION 2).

Supported variants
------------------
* ``content-of``: first line ``;content of <path> ...`` (DIFFRACplus export), spaces around ``=``.
* ``content-of-file``: first line ``; (content of file <path>)``.
* ``no-comment-line``: first line ``_FILEVERSION=2`` with no leading comment (tab-padded,
  quoted values, the "SAG-free" style).

Each range starts with ``_DRIVE`` (optionally preceded by a ``; (Data for Range number N)``
comment) and ends its header with a data keyword:

* ``_2THETACOUNTS``: one ``angle count`` pair per line; both are read as written.
* ``_COUNTS``: counts only, any number per line; the 2theta axis is computed as
  ``_START + index * _STEPSIZE`` and the metadata says so.  Only ``_DRIVE = COUPLED`` is accepted
  for this layout, because the axis meaning of other drives was not verified.

Headerless numeric XY files that merely carry a ``.uxd`` extension are REJECTED: without a
header there is no unit, drive, step or wavelength, and nothing shows the second column is
counts.  Other data keywords (for example ``_CPS``, ``_2THETACPS``), other file versions and
``_COUNTS``/``_2THETACOUNTS`` values other than 1 are rejected instead of guessed.

Basis of the reverse engineering
--------------------------------
Original work from public sample files: ``XRD_Before reaction.uxd`` was checked header key by
header key and point by point against the RAW1.01 file it was exported from; the other two
variants were read by hand and checked for internal consistency.
"""

import argparse
import csv
import hashlib
import json
import re
import sys
from decimal import Decimal, DecimalException
from pathlib import Path

SIZE_LIMIT = 64 * 1024 * 1024
DATA_KEYS = {"_2THETACOUNTS", "_COUNTS"}
KNOWN_DATA_LIKE = re.compile(r"^_(2THETA|THETA)?(COUNTS|CPS)\w*$")
RANGE_COMMENT = re.compile(r"^;\s*\(?\s*data for range\s+(number\s+)?\d+", re.IGNORECASE)
NUMBER = re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$")


def _value(text):
    """Strip surrounding quotes from a UXD value.

    >>> _value("'COUPLED'")
    'COUPLED'
    >>> _value('"Gabriel Peris"')
    'Gabriel Peris'
    """
    text = text.strip()
    if len(text) >= 2 and text[0] == text[-1] and text[0] in "'\"":
        return text[1:-1]
    return text


def _number(text, what):
    if not NUMBER.match(text):
        raise ValueError(f"Expected a number for {what}, found {text!r}")
    value = Decimal(text)
    if not value.is_finite():
        raise ValueError(f"Non-finite number for {what}")
    return value


def _decode(data):
    try:
        return data.decode("utf-8"), "utf-8"
    except UnicodeDecodeError:
        return data.decode("cp1252", errors="strict"), "cp1252"


def read_uxd(source):
    """Read a Bruker UXD (_FILEVERSION 2) text file.

    Parameters
    ----------
    source : str or Path
        Path to the ``.uxd`` file.

    Returns
    -------
    tuple of (dict, dict)
        Metadata and the CSV columns (``two_theta_deg``, ``intensity_counts`` and, for
        several ranges, ``range``) with the values as written in the file.

    Raises
    ------
    ValueError
        For headerless or unknown variants, unsupported data blocks or malformed lines.
    """
    with Path(source).open("rb") as stream:
        data = stream.read(SIZE_LIMIT + 1)
    if len(data) > SIZE_LIMIT:
        raise ValueError(f"File exceeds the {SIZE_LIMIT}-byte limit for this reader (--max-bytes)")
    if b"\0" in data:
        raise ValueError("Binary content (NUL bytes): not a UXD text file")
    text, encoding = _decode(data.removeprefix(b"\xef\xbb\xbf"))
    lines = text.splitlines()
    first = next((line.strip() for line in lines if line.strip()), "")
    if first.lower().startswith(";content of"):
        variant = "content-of"
    elif first.lower().startswith("; (content of file"):
        variant = "content-of-file"
    elif first.replace(" ", "").startswith("_FILEVERSION="):
        variant = "no-comment-line"
    elif first and all(NUMBER.match(part) for part in first.split()):
        raise ValueError("No UXD header: this is a headerless numeric XY file, not a UXD "
                         "file (no units, drive, step or wavelength); rejected by policy")
    else:
        raise ValueError(f"Unknown UXD variant: first line {first[:60]!r}")

    header_items = []
    global_keys = {}
    ranges = []
    current = None
    in_data = False
    for number, raw_line in enumerate(lines, 1):
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(";"):
            if RANGE_COMMENT.match(line):
                current = {"keys": {}, "data_key": None, "rows": [], "comment": line}
                ranges.append(current)
                in_data = False
            header_items.append({"line": number, "range": len(ranges) or None, "text": raw_line})
            continue
        if line.startswith("_"):
            key, separator, value = line.partition("=")
            key = key.strip()
            if not re.fullmatch(r"_\+?\w+", key):
                raise ValueError(f"Line {number}: malformed key {key!r}")
            header_items.append({"line": number, "range": len(ranges) or None, "key": key,
                                 "value": _value(value) if separator else None,
                                 "text": raw_line})
            if key == "_DRIVE" and (current is None or current["keys"] or current["rows"]):
                current = {"keys": {}, "data_key": None, "rows": [], "comment": None}
                ranges.append(current)
                header_items[-1]["range"] = len(ranges)
            target = global_keys if current is None else current["keys"]
            if key in DATA_KEYS or KNOWN_DATA_LIKE.match(key):
                if key not in DATA_KEYS:
                    raise ValueError(f"Line {number}: unsupported data block {key}")
                if current is None or current["data_key"] is not None:
                    raise ValueError(f"Line {number}: {key} outside a range header")
                if separator and _value(value) != "1":
                    raise ValueError(f"Line {number}: unsupported {key} = {value.strip()}")
                current["data_key"] = key
                in_data = True
                continue
            if in_data:
                raise ValueError(f"Line {number}: header key {key} after data without _DRIVE")
            if key in target:
                raise ValueError(f"Line {number}: duplicate key {key}")
            target[key] = _value(value) if separator else None
            continue
        if not in_data:
            raise ValueError(f"Line {number}: data or text outside a data block: {line[:40]!r}")
        current["rows"].append((number, line.split()))

    if global_keys.get("_FILEVERSION") != "2":
        raise ValueError(f"Unsupported _FILEVERSION {global_keys.get('_FILEVERSION')!r}")
    if not ranges:
        raise ValueError("No data range found")

    columns = {"range": [], "two_theta_deg": [], "intensity_counts": []}
    range_info = []
    for index, block in enumerate(ranges, 1):
        keys = block["keys"]
        if block["data_key"] is None or not block["rows"]:
            raise ValueError(f"Range {index} has no data")
        drive = keys.get("_DRIVE")
        info = {"range": index, "data_keyword": block["data_key"], "drive": drive,
                "keys": keys}
        if block["data_key"] == "_2THETACOUNTS":
            angles, counts = [], []
            for line_number, parts in block["rows"]:
                if len(parts) != 2:
                    raise ValueError(f"Line {line_number}: expected 'angle count'")
                angles.append(_number(parts[0], f"angle on line {line_number}"))
                counts.append(_number(parts[1], f"count on line {line_number}"))
            info["axis_encoding"] = "explicit (first column of each data line)"
        else:
            if drive != "COUPLED":
                raise ValueError(f"Range {index}: _COUNTS layout with _DRIVE {drive!r} "
                                 "is not supported (only COUPLED is verified)")
            for name in ("_START", "_STEPSIZE"):
                if name not in keys:
                    raise ValueError(f"Range {index}: missing {name} for a _COUNTS block")
            start = _number(keys["_START"], "_START")
            step = _number(keys["_STEPSIZE"], "_STEPSIZE")
            if step <= 0:
                raise ValueError(f"Range {index}: _STEPSIZE must be positive")
            counts = [_number(part, f"count on line {line_number}")
                      for line_number, parts in block["rows"] for part in parts]
            angles = [start + step * position for position in range(len(counts))]
            info["axis_encoding"] = "computed: _START + index * _STEPSIZE"
        if any(value < 0 for value in counts):
            raise ValueError(f"Range {index}: negative counts")
        info["points"] = len(counts)
        info["first_two_theta_deg"] = str(angles[0])
        info["last_two_theta_deg"] = str(angles[-1])
        columns["range"] += [index] * len(counts)
        columns["two_theta_deg"] += angles
        columns["intensity_counts"] += counts
        range_info.append(info)
    if len(ranges) == 1:
        del columns["range"]

    first_keys = ranges[0]["keys"]
    metadata = {
        "source_file": Path(source).name,
        "source_sha256": hashlib.sha256(data).hexdigest(),
        "format": "Bruker UXD",
        "version": "_FILEVERSION 2",
        "variant": variant,
        "encoding": encoding,
        "points": len(columns["intensity_counts"]),
        "axes": {"two_theta_deg": {"unit": "deg",
                                   "encoding": [r["axis_encoding"] for r in range_info]}},
        "signal": {"column": "intensity_counts", "unit": "counts",
                   "meaning": "Counts as written in the file"},
        "conditions": {
            "anode": global_keys.get("_ANODE"),
            "wavelengths_angstrom": {name: global_keys.get(key) for name, key in
                                     (("alpha1", "_WL1"), ("alpha2", "_WL2"),
                                      ("beta", "_WL3"), ("alpha2_alpha1_ratio", "_WLRATIO"))},
            "kv": first_keys.get("_KV"), "ma": first_keys.get("_MA"),
            "steptime_s": first_keys.get("_STEPTIME"),
        },
        "global_keys": global_keys,
        "ranges": range_info,
        "header_items": header_items,
    }
    if "range" in columns:
        metadata["axes"]["range"] = {"unit": "1", "meaning": "1-based range number"}
    return metadata, columns


def main():
    global SIZE_LIMIT  # the --max-bytes option overrides the module limit
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("source", type=Path)
    parser.add_argument("--output", type=Path, help="New directory for <name>.csv and metadata.json")
    parser.add_argument("--force", action="store_true", help="Reuse the directory and overwrite")
    parser.add_argument("--max-bytes", type=int, default=SIZE_LIMIT,
                        help=f"refuse inputs larger than this (default {SIZE_LIMIT})")
    sys.stdout.reconfigure(encoding="utf-8")  # JSON on stdout is UTF-8, whatever the console
    args = parser.parse_args()
    SIZE_LIMIT = args.max_bytes
    try:
        metadata, columns = read_uxd(args.source)
        metadata_json = json.dumps(metadata, ensure_ascii=False, indent=2) + "\n"
        if args.output is None:
            print(metadata_json, end="")
            return
        args.output.mkdir(exist_ok=args.force)
        mode = "w" if args.force else "x"
        with (args.output / f"{args.source.stem}.csv").open(mode, encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(columns)
            writer.writerows(zip(*columns.values(), strict=True))
        with (args.output / "metadata.json").open(mode, encoding="utf-8") as stream:
            stream.write(metadata_json)
    except FileExistsError as exc:
        parser.exit(2, f"{parser.prog}: output already exists: {exc.filename} (use --force)\n")
    except (ValueError, OSError, DecimalException) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
