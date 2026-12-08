#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Inspect and extract Agilent/Varian Cary WinUV binary files (.DSW, .BSW, .BSK).

Layout worked out from the bytes of the local samples and their WinUV CSV
exports (no vendor documentation, no third-party reader code):

* 62-byte header: a Pascal string ``"\\x11Varian UV-VIS-NIR"`` padded with zeros.
* A chain of stores. Each store is ``uint32 name length, class name (ASCII),
  uint32 record size`` (counted from the name-length field) and a body.
* The last 4 bytes are the byte sum of everything before them (mod 2**32).
* ``TContinuumStore`` (sample traces) and ``TBaselineStore`` (baseline) share
  one body layout: ``uint32 version (300 or 500), uint32 kind 149, float32
  x min, x max, y min, y max, uint32 points, uint32 text count``; the trace
  name at body offset 0x304; ``points`` interleaved float32 (x, y) pairs at
  body offset 0x404; then ``text count`` length-prefixed strings (name,
  collection time, operator, software, parameter list, method log, and
  ``<Key> , value`` or ``[Time] , value`` lines); then bytes not decoded.

Values are exported as stored: float32 widened to Python floats, original
point order (descending wavelength in the samples), no interpolation.

Author: Ada (assistant of A. Gomez Sanchez), 2026. Licence: MIT.
"""

import argparse
import csv
import hashlib
import json
import math
import re
import shutil
import struct
import sys
from pathlib import Path

SIGNATURE = b"\x11Varian UV-VIS-NIR"
HEADER_SIZE = 0x3E
TRACE_KIND = 149
TRACE_VERSIONS = {300, 500}
TRACE_STORES = {"TContinuumStore": "sample", "TBaselineStore": "baseline"}
TRACE_HEADER = struct.Struct("<II4fII")
NAME_OFFSET = 0x304
NAME_FIELD_SIZE = 0x100
DATA_OFFSET = 0x404
MAX_CLASS_NAME = 64
MAX_STRING = 65536
MAX_POINTS = 1_000_000
DEFAULT_MAX_BYTES = 64 * 1024 * 1024
X_MODES = {"Nanometers": "nm"}
TEXT_ENCODING = "cp1252"


class CaryError(ValueError):
    """Malformed data or an unsupported Cary WinUV variant."""


def check_signature(data):
    """Raise CaryError unless `data` starts with the WinUV header.

    Parameters
    ----------
    data : bytes
        At least the first 62 bytes of the file.

    Raises
    ------
    CaryError
        If the Pascal string or its zero padding is missing.

    Examples
    --------
    >>> check_signature(b"\\x11Varian UV-VIS-NIR" + bytes(44))
    >>> check_signature(b"PK\\x03\\x04" + bytes(58))
    Traceback (most recent call last):
    ...
    extract_cary.CaryError: Not a Cary WinUV file: missing the '\\x11Varian UV-VIS-NIR' header.
    """
    if len(data) < HEADER_SIZE or not data.startswith(SIGNATURE):
        raise CaryError("Not a Cary WinUV file: missing the '\\x11Varian UV-VIS-NIR' header.")
    if any(data[len(SIGNATURE):HEADER_SIZE]):
        raise CaryError("Unexpected non-zero bytes in the Cary header padding.")


def split_stores(data):
    """Return the store list and verify the byte-sum trailer.

    Parameters
    ----------
    data : bytes
        Whole file content.

    Returns
    -------
    list of tuple (str, int, int, int)
        ``(class_name, record_offset, record_size, body_offset)`` in file order.

    Raises
    ------
    CaryError
        On a broken chain, truncation or a checksum mismatch.
    """
    check_signature(data)
    if len(data) < HEADER_SIZE + 4:
        raise CaryError("File too short for a Cary store chain.")
    end = len(data) - 4
    stored_sum, = struct.unpack_from("<I", data, end)
    if sum(data[:end]) & 0xFFFFFFFF != stored_sum:
        raise CaryError("Checksum mismatch: the file is truncated or corrupted.")
    stores = []
    offset = HEADER_SIZE
    while offset < end:
        if offset + 4 > end:
            raise CaryError(f"Truncated store header at byte {offset}.")
        name_length, = struct.unpack_from("<I", data, offset)
        if not 0 < name_length <= MAX_CLASS_NAME or offset + 8 + name_length > end:
            raise CaryError(f"Invalid store class name length at byte {offset}.")
        raw_name = data[offset + 4:offset + 4 + name_length]
        if not re.fullmatch(rb"T[A-Za-z0-9]+", raw_name):
            raise CaryError(f"Invalid store class name at byte {offset}.")
        size, = struct.unpack_from("<I", data, offset + 4 + name_length)
        body = offset + 8 + name_length
        if size < 8 + name_length or offset + size > end:
            raise CaryError(f"Invalid size for store {raw_name.decode()} at byte {offset}.")
        stores.append((raw_name.decode("ascii"), offset, size, body))
        offset += size
    if offset != end:
        raise CaryError("Store chain does not end at the checksum trailer.")
    return stores


def read_strings(data, offset, count, limit):
    """Read `count` uint32-length-prefixed strings starting at `offset`."""
    texts = []
    for index in range(count):
        if offset + 4 > limit:
            raise CaryError(f"Text {index} runs past the end of its store.")
        length, = struct.unpack_from("<I", data, offset)
        if length > MAX_STRING or offset + 4 + length > limit:
            raise CaryError(f"Text {index} has an invalid length.")
        raw = data[offset + 4:offset + 4 + length]
        texts.append(raw.decode(TEXT_ENCODING, errors="replace"))
        offset += 4 + length
    return texts, offset


def parse_texts(texts):
    """Split a trace's text lines into labelled parts.

    Parameters
    ----------
    texts : list of str
        Strings stored after the data, first one the trace name.

    Returns
    -------
    dict
        Keys ``name``, ``collection_time``, ``operator``, ``software``,
        ``parameters`` (dict), ``parameter_lines``, ``method_log`` and
        ``extras`` (``<Key> , value`` and ``[Key] , value`` lines).

    Examples
    --------
    >>> info = parse_texts(["A1", "Collection Time: 1/2/2024 3:04:05 PM",
    ...     "Operator Name  : ", "Scan Version 5.0", "Parameter List : ",
    ...     "  X Mode  Nanometers", "Method Log     :", "[Time] , 2.000"])
    >>> info["parameters"]["X Mode"], info["extras"]["[Time]"], info["collection_time"]
    ('Nanometers', '2.000', '1/2/2024 3:04:05 PM')
    """
    info = {"name": texts[0] if texts else "", "collection_time": None, "operator": None,
            "software": None, "parameters": {}, "parameter_lines": [], "method_log": [],
            "extras": {}}
    section = None
    for line in texts[1:]:
        stripped = line.strip()
        extra = re.fullmatch(r"(<[^>]*>|\[[^\]]*\])\s*,\s*(.*)", stripped)
        if extra:
            info["extras"][extra.group(1)] = extra.group(2).strip()
        elif line.startswith("Collection Time:"):
            info["collection_time"] = line.split(":", 1)[1].strip()
        elif line.startswith("Operator Name"):
            info["operator"] = line.split(":", 1)[1].strip()
        elif line.startswith("Parameter List"):
            section = "parameters"
        elif line.startswith("Method Log"):
            section = "method"
            info["method_log"].append(line.rstrip())
        elif section == "parameters":
            if stripped:
                info["parameter_lines"].append(line.rstrip())
                key, *values = re.split(r"\s{2,}", stripped)
                info["parameters"][key] = " ".join(values)
        elif section == "method":
            info["method_log"].append(line.rstrip())
        elif info["software"] is None and stripped:
            info["software"] = stripped
    return info


def x_unit_of(info):
    """Return (unit, evidence) for the x axis, or (None, reason)."""
    mode = info["parameters"].get("X Mode")
    if mode is not None:
        if mode in X_MODES:
            return X_MODES[mode], f"parameter 'X Mode' = {mode!r}"
        return None, f"parameter 'X Mode' = {mode!r} is not a mode this reader maps"
    log = " ".join(info["method_log"])
    if "X Start nm" in log or "X Stop nm" in log:
        return "nm", "method log entries 'X Start nm' / 'X Stop nm' (no 'X Mode' parameter)"
    return None, "no 'X Mode' parameter and no wavelength unit in the method log"


def read_trace(data, store, offset, size, body):
    """Decode one TContinuumStore or TBaselineStore record."""
    end = offset + size
    if body + DATA_OFFSET > end:
        raise CaryError(f"{store} at byte {offset} is too short for a trace.")
    version, kind, x_min, x_max, y_min, y_max, points, text_count = TRACE_HEADER.unpack_from(data, body)
    if kind != TRACE_KIND or version not in TRACE_VERSIONS:
        raise CaryError(f"{store} at byte {offset}: unsupported version {version} / kind {kind}.")
    if not 0 < points <= MAX_POINTS or body + DATA_OFFSET + 8 * points > end:
        raise CaryError(f"{store} at byte {offset}: invalid point count {points}.")
    pairs = struct.unpack_from(f"<{2 * points}f", data, body + DATA_OFFSET)
    x_values, y_values = list(pairs[0::2]), list(pairs[1::2])
    if not all(math.isfinite(value) for value in pairs):
        raise CaryError(f"{store} at byte {offset}: non-finite values in the data block.")
    # The header repeats the data range: a cheap proof that the layout was read right.
    if (min(x_values), max(x_values), min(y_values), max(y_values)) != tuple(
            struct.unpack_from("<4f", data, body + 8)):
        raise CaryError(f"{store} at byte {offset}: header range disagrees with the data block.")
    texts, text_end = read_strings(data, body + DATA_OFFSET + 8 * points, text_count, end)
    info = parse_texts(texts)
    fixed_name = data[body + NAME_OFFSET:body + NAME_OFFSET + NAME_FIELD_SIZE].split(b"\0", 1)[0]
    unit, unit_evidence = x_unit_of(info)
    y_mode = info["parameters"].get("Y Mode") or info["parameters"].get("Ordinate mode")
    warnings = []
    if fixed_name.decode(TEXT_ENCODING, errors="replace") != info["name"]:
        warnings.append("The fixed name field differs from the first text line.")
    if unit is None:
        warnings.append(f"X unit unknown: {unit_evidence}.")
    elif "method log" in unit_evidence:
        warnings.append(f"X unit inferred as {unit} from the {unit_evidence}.")
    if y_mode is None:
        warnings.append("No 'Y Mode' or 'Ordinate mode' parameter: ordinate unit unknown.")
    time_text = info["extras"].get("[Time]")
    trace = {
        "store": store,
        "role": TRACE_STORES[store],
        "record_offset": offset,
        "store_version": version,
        "name": info["name"],
        "points": points,
        "x_unit": unit,
        "x_unit_source": unit_evidence,
        "y_mode": y_mode,
        "header_x_min": x_min,
        "header_x_max": x_max,
        "header_y_min": y_min,
        "header_y_max": y_max,
        "collection_time": info["collection_time"],
        "operator": info["operator"],
        "software": info["software"],
        "kinetics_time": float(time_text) if time_text is not None else None,
        "kinetics_time_text": time_text,
        "parameters": info["parameters"],
        "parameter_lines": info["parameter_lines"],
        "method_log": info["method_log"],
        "extras": info["extras"],
        "undecoded_tail_bytes": end - text_end,
        "warnings": warnings,
    }
    return trace, x_values, y_values


class CaryReader:
    """Read every trace stored in a Cary WinUV .DSW/.BSW/.BSK file.

    Parameters
    ----------
    path : str or pathlib.Path
        Input file.
    max_bytes : int, default 64 MiB
        Refuse larger files.

    Attributes
    ----------
    traces : list of dict
        Per-trace metadata, file order.
    data : list of tuple (list of float, list of float)
        Raw (x, y) values per trace, original order.
    metadata : dict
        Everything written to metadata.json.
    """

    def __init__(self, path, max_bytes=DEFAULT_MAX_BYTES):
        self.path = Path(path)
        size = self.path.stat().st_size
        if size > max_bytes:
            raise CaryError(f"File is {size} bytes, above the {max_bytes}-byte limit (--max-bytes).")
        raw = self.path.read_bytes()
        stores = split_stores(raw)
        self.traces, self.data = [], []
        objects = []
        report = None
        for store, offset, size, body in stores:
            exported = store in TRACE_STORES
            objects.append({"class": store, "offset": offset, "size": size, "exported": exported})
            if exported:
                trace, x_values, y_values = read_trace(raw, store, offset, size, body)
                self.traces.append(trace)
                self.data.append((x_values, y_values))
            elif store == "TReportStore" and raw[body + 8:body + 13] == b"{\\rtf":
                report = raw[body + 8:offset + size].rstrip(b"\0")
                objects[-1]["exported"] = True
        if not self.traces:
            raise CaryError("No TContinuumStore or TBaselineStore trace in the file.")
        self.report_rtf = report
        software = self.traces[0]["software"] or ""
        variant = "Scanning Kinetics" if software.startswith("Scanning Kinetics") else "Scan"
        warnings = sorted({w for trace in self.traces for w in trace["warnings"]})
        if variant == "Scanning Kinetics":
            warnings.append("Kinetics times are the '[Time] , value' lines; unit taken as min from "
                            "the 'Cycle Time(min)' parameter wording.")
        self.metadata = {
            "source_file": self.path.name,
            "source_sha256": hashlib.sha256(raw).hexdigest(),
            "source_bytes": len(raw),
            "format": "Agilent/Varian Cary WinUV binary",
            "extension": self.path.suffix.upper(),
            "variant": variant,
            "checksum": "byte sum trailer verified",
            "spectra": len(self.traces),
            "stores": objects,
            "traces": [{k: v for k, v in trace.items() if k != "warnings"} for trace in self.traces],
            "kinetics_time_unit": "min" if variant == "Scanning Kinetics" else None,
            "point_order": "as stored (x, y float32 pairs); no sorting or interpolation",
            "warnings": warnings,
        }


def write_outputs(reader, destination, force=False):
    """Write CSV files and metadata.json into a new folder.

    One trace gives ``spectrum.csv``; several give ``spectra.csv`` (long
    format) and ``spectra_index.csv``. A WinUV report is kept as
    ``report.rtf``. An existing folder is replaced only with ``force``.
    """
    destination = Path(destination)
    if destination.exists():
        if not force:
            raise FileExistsError(f"{destination} exists; use --force to replace it.")
        if not destination.is_dir():
            raise FileExistsError(f"{destination} is not a folder.")
        shutil.rmtree(destination)
    destination.mkdir(parents=True)
    try:
        if len(reader.traces) == 1:
            trace = reader.traces[0]
            x_name = f"wavelength_{trace['x_unit']}" if trace["x_unit"] else "x_unknown_unit"
            with (destination / "spectrum.csv").open("x", encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow((x_name, trace["y_mode"] or "y_unknown_unit"))
                writer.writerows(zip(*reader.data[0], strict=True))
        else:
            with (destination / "spectra.csv").open("x", encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(("spectrum_index", "point_index", "x", "y"))
                for index, (x_values, y_values) in enumerate(reader.data):
                    writer.writerows((index, point, x, y) for point, (x, y) in
                                     enumerate(zip(x_values, y_values, strict=True)))
            with (destination / "spectra_index.csv").open("x", encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(("spectrum_index", "role", "name", "collection_time", "kinetics_time",
                                 "points", "x_unit", "y_mode"))
                for index, trace in enumerate(reader.traces):
                    writer.writerow((index, trace["role"], trace["name"], trace["collection_time"],
                                     trace["kinetics_time_text"] or "", trace["points"],
                                     trace["x_unit"] or "", trace["y_mode"] or ""))
        if reader.report_rtf is not None:
            (destination / "report.rtf").write_bytes(reader.report_rtf)
        with (destination / "metadata.json").open("x", encoding="utf-8") as stream:
            json.dump(reader.metadata, stream, indent=2, ensure_ascii=False, allow_nan=False)
            stream.write("\n")
    except (OSError, ValueError, KeyboardInterrupt):
        shutil.rmtree(destination, ignore_errors=True)
        raise


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("input", type=Path)
    parser.add_argument("--output", type=Path, help="New folder for CSV data and metadata. Omit to inspect.")
    parser.add_argument("--force", action="store_true", help="Replace an existing output folder.")
    parser.add_argument("--max-bytes", type=int, default=DEFAULT_MAX_BYTES,
                        help=f"Refuse inputs larger than this (default {DEFAULT_MAX_BYTES}).")
    sys.stdout.reconfigure(encoding="utf-8")  # JSON on stdout is UTF-8, whatever the console
    args = parser.parse_args(argv)
    try:
        reader = CaryReader(args.input, args.max_bytes)
        if args.output is None:
            print(json.dumps(reader.metadata, indent=2, ensure_ascii=False, allow_nan=False))
        else:
            write_outputs(reader, args.output, args.force)
            print(f"Extracted {len(reader.traces)} trace(s) to {args.output}")
            for warning in reader.metadata["warnings"]:
                print(warning, file=sys.stderr)
    except (OSError, CaryError) as error:
        parser.exit(2, f"Cannot extract Cary file: {error}\n")


if __name__ == "__main__":
    main()
