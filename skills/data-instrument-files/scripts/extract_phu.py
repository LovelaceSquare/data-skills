# SPDX-License-Identifier: MIT
"""Probe light-measurement files and export 32-bit PicoQuant PHU histograms."""

import argparse
import base64
import csv
import hashlib
import json
import math
import os
import struct
import sys
from pathlib import Path

PHU_MAGIC = b"PQHISTO\0"
PTU_MAGIC = b"PQTTTR\0\0"
TAG = struct.Struct("<32siI8s")
INT = 0x10000008
FLOAT = 0x20000008
EMPTY = 0xFFFF0008
TYPES = {
    EMPTY: "Empty8",
    0x00000008: "Bool8",
    INT: "Int8",
    0x11000008: "BitSet64",
    0x12000008: "Color8",
    FLOAT: "Float8",
    0x21000008: "TDateTime",
    0x2001FFFF: "Float8Array",
    0x4001FFFF: "AnsiString",
    0x4002FFFF: "WideString",
    0xFFFFFFFF: "BinaryBlob",
}
MAX_HEADER = 64 * 1024**2
MAX_TEXT_TAG = 128 * 1024
CURVE_TAGS = (
    "HistResDscr_HistogramBins",
    "HistResDscr_DataOffset",
    "HistResDscr_MDescResolution",
)
PREFIX_LIMIT = 8192
SIZE_LIMIT = 256 * 1024**2


def read_exact(handle, count, label):
    value = handle.read(count)
    if len(value) != count:
        raise ValueError(f"truncated {label}")
    return value


def probe(source):
    with source.open("rb") as handle:
        prefix = handle.read(PREFIX_LIMIT)
    if prefix.startswith(PHU_MAGIC):
        kind = "picoquant-phu-signature"
    elif prefix.startswith(PTU_MAGIC):
        kind = "picoquant-ptu-signature"
    elif prefix:
        encoding = "utf-8-sig"
        for bom, candidate in (
            (b"\xff\xfe\0\0", "utf-32-le"),
            (b"\0\0\xfe\xff", "utf-32-be"),
            (b"\xff\xfe", "utf-16-le"),
            (b"\xfe\xff", "utf-16-be"),
        ):
            if prefix.startswith(bom):
                encoding = candidate
                break
        import codecs
        try:
            preview = codecs.getincrementaldecoder(encoding)().decode(
                prefix, final=len(prefix) < PREFIX_LIMIT
            ).lstrip("\ufeff")
        except UnicodeError:
            preview = ""
        if preview and all(char.isprintable() or char in "\n\r\t" for char in preview):
            kind = f"text-like-prefix ({encoding})"
        else:
            kind = "unknown-signature"
    else:
        kind = "empty"
    return {"kind": kind, "bytes_sampled": len(prefix), "first_16_bytes_hex": prefix[:16].hex()}


def scalar(kind, slot):
    if kind == EMPTY:
        return None
    if kind == 0x00000008:
        return any(slot)
    if kind in (0x11000008, 0x12000008):
        return "0x" + format(int.from_bytes(slot, "little"), "016x")
    if kind in (FLOAT, 0x21000008):
        value = struct.unpack("<d", slot)[0]
        if math.isfinite(value):
            return value
        return {"non_finite_slot_hex": slot.hex()}
    return struct.unpack("<q", slot)[0]


def variable_value(handle, kind, length, limit):
    offset = handle.tell()
    if not 0 <= length <= limit - offset:
        raise ValueError("tag payload extends past the permitted header or file")
    if kind == 0x2001FFFF and length % 8:
        raise ValueError("float-array tag size is not a multiple of eight")
    if kind == 0x4002FFFF and length % 2:
        raise ValueError("UTF-16 tag size is not a multiple of two")
    if kind in (0x4001FFFF, 0x4002FFFF) and length <= MAX_TEXT_TAG:
        raw = read_exact(handle, length, "text tag")
        try:
            return raw.decode("utf-16-le" if kind == 0x4002FFFF else "utf-8").rstrip("\0")
        except UnicodeError:
            return {"bytes_base64": base64.b64encode(raw).decode("ascii")}
    handle.seek(length, os.SEEK_CUR)
    return {"source_offset": offset, "size_bytes": length}


def _escaped(raw_name):
    """Return a printable form of a raw tag name for reports.

    >>> _escaped(b"\\x02Tag")
    '\\\\x02Tag'
    """
    return raw_name.decode("latin-1").encode("unicode_escape").decode("ascii")


def read_header(handle, file_size, *, expected_magic=PHU_MAGIC, anomalies=None):
    """Read a PicoQuant tag header and return version, tags and data offset.

    With ``anomalies=None`` the reader is strict. When a list is given, two
    quirks seen in real SymPhoTime files are accepted and appended to it:
    a tag name with control bytes (kept under its escaped name) and an
    exact repetition of an earlier tag (first copy kept). A repeated tag
    with a different type or value is always refused.
    """
    if read_exact(handle, 8, "file magic") != expected_magic:
        family = "PTU" if expected_magic == PTU_MAGIC else "PHU"
        raise ValueError(f"expected the PicoQuant {family} signature; run with --probe")
    content_version = read_exact(handle, 8, "content version").rstrip(b"\0").decode("ascii")
    if not content_version:
        raise ValueError("empty PicoQuant content version")
    limit = min(file_size, MAX_HEADER)
    tags = {}
    while handle.tell() + TAG.size <= limit:
        field, index, kind, slot = TAG.unpack(read_exact(handle, TAG.size, "tag header"))
        tag_offset = handle.tell() - TAG.size
        raw_name = field.split(b"\0", 1)[0]
        name = _escaped(raw_name)
        key = (name, index)
        clean = raw_name.isascii() and raw_name.decode("ascii").isprintable()
        if index < -1 or not raw_name or (anomalies is None and (not clean or key in tags)):
            raise ValueError(f"invalid or duplicate tag {key!r}")
        if not clean:
            anomalies.append({"kind": "non_printable_tag_name", "name": name,
                              "index": index, "offset": tag_offset})
        if kind not in TYPES:
            raise ValueError(f"unknown tag type 0x{kind:08x} at {name!r}")
        if name == "Header_End":
            if index != -1 or kind != EMPTY:
                raise ValueError("malformed Header_End tag")
            return content_version, tags, handle.tell()
        if kind & 0xFFFF == 0xFFFF:
            value = variable_value(handle, kind, struct.unpack("<q", slot)[0], limit)
        else:
            value = scalar(kind, slot)
        if key in tags:
            if tags[key] != (kind, value):
                raise ValueError(f"conflicting duplicate tag {key!r}")
            anomalies.append({"kind": "duplicate_tag_identical_value", "name": name,
                              "index": index, "offset": tag_offset})
            continue
        tags[key] = (kind, value)
    raise ValueError("no complete Header_End within the permitted header or file")


def required(tags, name, index, kind):
    entry = tags.get((name, index))
    if entry is None or entry[0] != kind:
        raise ValueError(f"missing or wrongly typed {name!r} for index {index}")
    return entry[1]


def describe_curves(tags, data_start, file_size):
    bits = required(tags, "HistoResult_BitsPerBin", -1, INT)
    if bits != 32:
        raise ValueError(f"{bits}-bit bins are outside this reader's 32-bit subset")
    curve_count = required(tags, "HistoResult_NumberOfCurves", -1, INT)
    expected_indices = range(curve_count)
    for name in CURVE_TAGS:
        indices = sorted(index for tag, index in tags if tag == name)
        if len(indices) != curve_count or any(index != i for i, index in enumerate(indices)):
            raise ValueError(f"{name!r} indices do not match the declared curve count")

    curves = []
    for index in expected_indices:
        bins, offset, step = (
            required(tags, name, index, kind)
            for name, kind in zip(CURVE_TAGS, (INT, INT, FLOAT))
        )
        if bins <= 0 or not data_start <= offset <= file_size - bins * 4:
            raise ValueError(f"curve {index} points outside the histogram data")
        if not isinstance(step, float) or step <= 0 or not math.isfinite(step * (bins - 1)):
            raise ValueError(f"curve {index} has invalid time resolution")
        curve_index = tags.get(("HistResDscr_CurveIndex", index), (None, None))[1]
        curves.append({
            "tag_index": index, "curve_index_tag": curve_index, "bins": bins,
            "resolution_s": step, "source_offset": offset,
        })
    previous_end = data_start
    for curve in sorted(curves, key=lambda curve: curve["source_offset"]):
        offset = curve["source_offset"]
        if offset < previous_end:
            raise ValueError("histogram payloads overlap")
        previous_end = offset + curve["bins"] * 4
    return curves


def write_curves(handle, curves, target, mode="x"):
    with target.open(mode, encoding="utf-8", newline="") as csvfile:
        rows = csv.writer(csvfile)
        rows.writerow(("tag_index", "bin_index", "relative_time_s", "counts"))
        for curve in curves:
            handle.seek(curve["source_offset"])
            step = curve["resolution_s"]
            total = 0
            for first in range(0, curve["bins"], 65536):
                length = min(65536, curve["bins"] - first)
                block = read_exact(handle, length * 4, "histogram bins")
                for index, (count,) in enumerate(struct.iter_unpack("<I", block), first):
                    rows.writerow((curve["tag_index"], index, index * step, count))
                    total += count
            curve["sum_of_bins"] = total


def extract(source, output, force=False, size_limit=SIZE_LIMIT):
    """Write histograms.csv and metadata.json for a PHU file into ``output``."""
    source, output = Path(source), Path(output)
    if output.exists() and not force:
        raise ValueError(f"{output} already exists; use --force to reuse it")
    with source.open("rb") as handle:
        file_size = os.fstat(handle.fileno()).st_size
        if file_size > size_limit:
            raise ValueError(f"{source.name} has {file_size} bytes; limit is {size_limit}")
        digest = hashlib.sha256()
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
        handle.seek(0)
        version, tags, data_start = read_header(handle, file_size)
        curves = describe_curves(tags, data_start, file_size)
        if not curves:
            raise ValueError("this PHU contains no curves")
        metadata = {
            "source": source.name,
            "source_sha256": digest.hexdigest(),
            "content_version": version,
            "file_size_bytes": file_size,
            "histogram_data_start": data_start,
            "time_coordinate": "Bin left edge relative to first stored bin, in seconds",
            "curves": curves,
            "tags": [
                {"name": name, "index": index, "type": TYPES[kind], "value": value}
                for (name, index), (kind, value) in tags.items()
            ],
        }

        output.mkdir(parents=True, exist_ok=force)
        mode = "w" if force else "x"
        csv_path = output / "histograms.csv"
        json_path = output / "metadata.json"
        try:
            write_curves(handle, curves, csv_path, mode)
            with json_path.open(mode, encoding="utf-8") as target:
                json.dump(metadata, target, indent=2, ensure_ascii=False, allow_nan=False)
                target.write("\n")
        except BaseException:
            csv_path.unlink(missing_ok=True)
            json_path.unlink(missing_ok=True)
            if not force:
                output.rmdir()
            raise
    return {"curves": len(curves), "bins": sum(curve["bins"] for curve in curves)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--probe", action="store_true", help="show the bounded signature check")
    modes.add_argument("--output", type=Path, help="new output directory for CSV and JSON")
    parser.add_argument("--force", action="store_true", help="reuse an existing output folder")
    parser.add_argument("--max-bytes", type=int, default=SIZE_LIMIT,
                        help="refuse inputs larger than this (default: %(default)s)")
    args = parser.parse_args()
    try:
        summary = (probe(args.source) if args.probe
                   else extract(args.source, args.output, args.force, args.max_bytes))
    except (OSError, ValueError) as error:
        print(f"{parser.prog}: {error}", file=sys.stderr)
        return 2
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
