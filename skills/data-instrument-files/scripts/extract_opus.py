# SPDX-License-Identifier: MIT
"""Inspect and extract Bruker OPUS binary spectrum files (.0, .1, .0000 ...).

The layout was worked out from the sample files and their DPT, JCAMP-DX and
SPC exports only (see REPORT-section.md); no third-party reader was used.

File layout as read here (all little endian):

* 24-byte header: magic ``0A 0A FE FE``, float64 format version (920622 in
  every sample), int32 directory offset, int32 directory capacity, int32
  number of directory entries.
* Directory: entries of three uint32 (block type, length in 4-byte words,
  byte offset).
* Parameter blocks: records of a 3-letter name + NUL, uint16 value type
  (0 int32, 1 float64, 2 string, 3 and 4 enumerated strings), uint16 value
  length in 2-byte words, then the value; the list ends with ``END``.
* Data blocks: float32 values (DPF = 1), described by the parameter block
  whose type is the data type with bit 0x10 set in its lowest byte
  (NPT points from FXV to LXV, unit DXU, scale CSF, MXY/MNY extremes).

Values are exported exactly as stored: no CSF scaling (files with CSF other
than 1 are refused, as no sample showed what OPUS does with it), no
resampling, original point order (usually high to low wavenumber).

Author: Ada (Ada Essential Commons), 2026. Licence: MIT.
"""

import argparse
import csv
import hashlib
import itertools
import json
import math
import shutil
import struct
import sys
from array import array
from dataclasses import dataclass, field
from pathlib import Path

MAGIC = b"\x0a\x0a\xfe\xfe"
HEADER = struct.Struct("<4sdiii")
DIR_ENTRY = struct.Struct("<III")
PARAM_HEAD = struct.Struct("<4sHH")
SUPPORTED_VERSIONS = {920622.0}
DEFAULT_MAX_BYTES = 256 * 1024 * 1024
MAX_DIRECTORY_ENTRIES = 4096
MAX_PARAMETERS_PER_BLOCK = 10_000
TEXT_ENCODING = "cp1252"

DIRECTORY_TYPE = 0x00003400
HISTORY_BYTE = 0x68
REPORT_BYTE = 0x10
# Lowest type byte of parameter groups, named from the parameters they hold.
PARAMETER_GROUPS = {
    0x20: "instrument",
    0x28: "instrument_reference",
    0x30: "acquisition",
    0x38: "acquisition_reference",
    0x40: "fourier_transform",
    0x48: "fourier_transform_reference",
    0x60: "optics",
    0x68: "optics_reference",
    0xA0: "sample",
}
# Second type byte of data blocks. Only codes seen in the samples are named;
# 0x48 held ATR data, before or after OPUS's ATR -> AriTR conversion.
DATA_KINDS = {0x04: "Sc", 0x10: "AB", 0x14: "TR", 0x48: "ATR"}
CHANNELS = {1: "Sm", 2: "Rf", 3: ""}
AXIS_UNITS = {"WN": "cm^-1 (wavenumber)"}
SIGNALS = {
    "Sc": "single-channel intensity (arbitrary units)",
    "AB": "absorbance",
    "TR": "transmittance (fraction)",
    "ATR": "ATR spectrum (ATR or AriTR; check the history)",
}
# Report columns: OPUS type code -> (struct code, byte size).
REPORT_TYPES = {4: ("i", 4), 5: ("f", 4), 6: ("d", 8)}


class OpusError(ValueError):
    """Malformed data or an unsupported OPUS variant."""


@dataclass(frozen=True)
class Entry:
    index: int
    type_code: int
    offset: int
    size: int

    @property
    def end(self):
        return self.offset + self.size

    @property
    def type_hex(self):
        return f"0x{self.type_code:08x}"


@dataclass
class DataBlock:
    block_id: str
    entry: Entry
    parameter_entry: Entry
    parameters: dict
    x: list
    values: array
    trailing_words: int
    warnings: list = field(default_factory=list)


def decode_text(raw):
    """Return the text before the first NUL, decoded as Windows-1252.

    >>> decode_text(b"KBr\\x00junk")
    'KBr'
    """
    return raw.split(b"\0", 1)[0].decode(TEXT_ENCODING, errors="replace")


def parse_parameters(data, start, end):
    """Parse one OPUS parameter list.

    Parameters
    ----------
    data : bytes
        Whole file content.
    start, end : int
        Byte range of the list (the block).

    Returns
    -------
    tuple (dict, int)
        Parameters in file order (name -> value; int, float or str; values
        of unknown types as ``{"type": t, "hex": ...}``) and the byte
        offset just after ``END``.

    Raises
    ------
    OpusError
        If a record overruns the block, a name repeats or ``END`` is missing.

    Examples
    --------
    >>> raw = b"NPT\\0" + struct.pack("<HHi", 0, 2, 5) + b"END\\0" + bytes(4)
    >>> parse_parameters(raw, 0, len(raw))
    ({'NPT': 5}, 20)
    """
    parameters = {}
    position = start
    for _ in range(MAX_PARAMETERS_PER_BLOCK):
        # Some converted files end the block right after "END\0" (U5-W.0).
        if position + 4 <= end and data[position:position + 4] == b"END\0":
            return parameters, min(position + PARAM_HEAD.size, end)
        if position + PARAM_HEAD.size > end:
            break
        raw_name, value_type, words = PARAM_HEAD.unpack_from(data, position)
        name = raw_name.rstrip(b"\0").decode("ascii", errors="replace")
        if len(name) != 3 or not name.isalnum():
            raise OpusError(f"Invalid parameter name {raw_name!r} at byte {position}.")
        value_start = position + PARAM_HEAD.size
        value_end = value_start + 2 * words
        if value_end > end:
            raise OpusError(f"Parameter {name} at byte {position} overruns its block.")
        raw = data[value_start:value_end]
        if value_type == 0 and words == 2:
            value = struct.unpack("<i", raw)[0]
        elif value_type == 1 and words == 4:
            value = struct.unpack("<d", raw)[0]
            if not math.isfinite(value):
                raise OpusError(f"Parameter {name} is not a finite number.")
        elif value_type in (2, 3, 4):
            value = decode_text(raw)
        else:
            value = {"type": value_type, "hex": raw.hex()}
        if name in parameters:
            raise OpusError(f"Parameter {name} repeats in the block at byte {start}.")
        parameters[name] = value
        position = value_end
    raise OpusError(f"Parameter list at byte {start} has no END record.")


def read_directory(data):
    """Check the header and return (version, directory entries)."""
    if len(data) < HEADER.size or data[:4] != MAGIC:
        raise OpusError("Not an OPUS file: the first bytes are not 0A 0A FE FE.")
    _, version, directory_offset, capacity, count = HEADER.unpack_from(data)
    if version not in SUPPORTED_VERSIONS:
        raise OpusError(f"Unsupported OPUS header version {version!r}.")
    if not 0 < count <= capacity <= MAX_DIRECTORY_ENTRIES:
        raise OpusError(f"Invalid directory size: {count} entries, capacity {capacity}.")
    if directory_offset < HEADER.size or directory_offset + DIR_ENTRY.size * capacity > len(data):
        raise OpusError("The block directory lies outside the file (truncated file?).")
    entries = []
    for index in range(count):
        type_code, words, offset = DIR_ENTRY.unpack_from(data, directory_offset + index * DIR_ENTRY.size)
        entry = Entry(index, type_code, offset, 4 * words)
        if offset < HEADER.size or entry.end > len(data):
            raise OpusError(f"Block {index} ({entry.type_hex}) ends beyond the file (truncated file?).")
        entries.append(entry)
    if entries[0].type_code != DIRECTORY_TYPE or entries[0].offset != directory_offset:
        raise OpusError("The first directory entry does not describe the directory itself.")
    used = sorted((e for e in entries if e.type_code), key=lambda e: e.offset)
    for before, after in itertools.pairwise(used):
        if after.offset < before.end:
            raise OpusError(f"Blocks {before.index} and {after.index} overlap.")
    return version, entries


def data_block_name(type_code):
    """Name a data block from its type code, e.g. 0x0407 -> 'ScSm'.

    >>> data_block_name(0x0407), data_block_name(0x140F), data_block_name(0x4000100F)
    ('ScSm', 'TR', 'AB')
    """
    kind = (type_code >> 8) & 0xFF
    channel = CHANNELS.get((type_code >> 2) & 0x3, "?")
    return DATA_KINDS.get(kind, f"unknown_0x{kind:02x}") + channel


def is_data_type(type_code):
    low = type_code & 0xFF
    return low & 0x3 == 3 and low & 0xF0 == 0 and (type_code >> 16) & 0xFF == 0


def read_report(data, entry):
    """Decode a report block (OPUS peak table) into metadata and rows."""
    header = struct.unpack_from("<3i", data, entry.offset)
    params, _ = parse_parameters(data, entry.offset + 12, entry.end)
    tables = []
    for number in range(int(params.get("NRP", 0))):
        start = params.get(f"F{number:02d}")
        size = params.get(f"Z{number:02d}")
        if not isinstance(start, int) or not isinstance(size, int):
            raise OpusError(f"Report block {entry.type_hex} lacks the offset of table {number}.")
        table_start = entry.offset + start
        table_end = table_start + size
        if table_end > entry.end:
            raise OpusError(f"Report table {number} overruns block {entry.type_hex}.")
        table, _ = parse_parameters(data, table_start, table_end)
        columns = table.get("NCO")
        rows = table.get("NLN")
        row_size = table.get("SRC")
        area = table.get("SIZ")
        if not all(isinstance(v, int) and v >= 0 for v in (columns, rows, row_size, area)):
            raise OpusError(f"Report table {number} lacks NCO, NLN, SRC or SIZ.")
        layout = []
        for column in range(columns):
            code = table.get(f"T{column:02d}")
            offset = table.get(f"F{column:02d}")
            if code not in REPORT_TYPES or not isinstance(offset, int):
                raise OpusError(f"Unsupported column type {code!r} in report table {number}.")
            fmt, width = REPORT_TYPES[code]
            if offset + width > row_size:
                raise OpusError(f"Column {column} of report table {number} overruns its row.")
            layout.append((table.get(f"S{column:02d}", f"column_{column}"), fmt, offset))
        rows_start = table_start + area
        if rows_start + rows * row_size > table_end:
            raise OpusError(f"Rows of report table {number} overrun the table.")
        values = []
        for row in range(rows):
            base = rows_start + row * row_size
            values.append([struct.unpack_from("<" + fmt, data, base + off)[0] for _, fmt, off in layout])
        tables.append({"parameters": table, "columns": [name for name, _, _ in layout], "rows": values})
    return {"header_int32": list(header), "parameters": params, "tables": tables}


class OpusReader:
    """Read every block of one OPUS file.

    Parameters
    ----------
    path : str or Path
        The OPUS file.
    max_bytes : int
        Refuse larger files.

    Attributes
    ----------
    blocks : list of DataBlock
        Spectra in directory order, values as stored (float32).
    metadata : dict
        Everything else that was read (see ``describe``).
    """

    def __init__(self, path, max_bytes=DEFAULT_MAX_BYTES):
        self.path = Path(path)
        size = self.path.stat().st_size
        if size > max_bytes:
            raise OpusError(f"File is {size} bytes, above the {max_bytes}-byte limit.")
        data = self.path.read_bytes()
        self.version, self.entries = read_directory(data)
        by_type = {}
        for entry in self.entries:
            if entry.type_code and entry.type_code in by_type:
                raise OpusError(f"Block type {entry.type_hex} appears twice; ambiguous for this reader.")
            by_type[entry.type_code] = entry
        warnings = []
        groups = {}
        reports = []
        history = []
        unassigned = []
        unrecognized = []
        status_types = set()
        self.blocks = []
        for entry in self.entries:
            code = entry.type_code
            low, kind, third, top = code & 0xFF, (code >> 8) & 0xFF, (code >> 16) & 0xFF, code >> 24
            if code == DIRECTORY_TYPE:
                continue
            if code == 0:
                unassigned.append({"index": entry.index, "offset": entry.offset, "bytes": entry.size})
            elif low == 0 and kind == 0 and third == HISTORY_BYTE:
                text = data[entry.offset:entry.end].decode(TEXT_ENCODING, errors="replace")
                history.append({"type": entry.type_hex, "text": text.strip("\0")})
            elif low in PARAMETER_GROUPS and kind == 0 and third == 0:
                name = PARAMETER_GROUPS[low] + ("" if top == 0 else f"@0x{top:02x}")
                groups[name] = {"type": entry.type_hex, **parse_parameters(data, entry.offset, entry.end)[0]}
            elif third == REPORT_BYTE and low & 0x3 == 3:
                report = read_report(data, entry)
                target = report["parameters"].get("BID")
                reports.append({"type": entry.type_hex, "about_block": data_block_name(code & 0xFF00FFFF),
                                "bid": f"0x{target:08x}" if isinstance(target, int) else target, **report})
            elif is_data_type(code):
                self.blocks.append(self._read_data(data, entry, by_type))
                status_types.add(code | 0x10)
            elif is_data_type(code & ~0x10) and low & 0x10:
                continue  # data-status parameters, read with their data block
            else:
                unrecognized.append({"index": entry.index, "type": entry.type_hex, "bytes": entry.size})
        for entry in self.entries:
            if is_data_type(entry.type_code & ~0x10) and entry.type_code & 0x10 and entry.type_code not in status_types:
                unrecognized.append({"index": entry.index, "type": entry.type_hex, "bytes": entry.size,
                                     "note": "data parameters without a data block"})
        if not self.blocks:
            raise OpusError("The file holds no data block this reader can decode.")
        if unrecognized:
            warnings.append("Some blocks have an unrecognized type and were not decoded (see unrecognized_blocks).")
        for block in self.blocks:
            warnings.extend(f"{block.block_id}: {text}" for text in block.warnings)
        digest = hashlib.sha256(data).hexdigest()
        self.reports = reports
        self.history = history
        self.metadata = {
            "source_file": self.path.name,
            "source_sha256": digest,
            "source_bytes": size,
            "format": "Bruker OPUS binary",
            "header_version": self.version,
            "directory": [{"index": e.index, "type": e.type_hex, "offset": e.offset, "bytes": e.size}
                          for e in self.entries],
            "data_blocks": [self.describe(block) for block in self.blocks],
            "parameter_groups": groups,
            "reports": reports,
            "history": history,
            "unassigned_blocks": unassigned,
            "unrecognized_blocks": unrecognized,
            "text_encoding": TEXT_ENCODING,
            "value_policy": "float32 values as stored; no CSF scaling, no sorting or interpolation",
            "warnings": warnings,
        }

    @staticmethod
    def _read_data(data, entry, by_type):
        name = data_block_name(entry.type_code)
        block_id = name if entry.type_code >> 24 == 0 else f"{name}@0x{entry.type_code >> 24:02x}"
        status = by_type.get(entry.type_code | 0x10)
        if status is None:
            raise OpusError(f"Data block {entry.type_hex} has no parameter block (NPT, FXV, LXV).")
        params, _ = parse_parameters(data, status.offset, status.end)
        for key in ("DPF", "NPT", "FXV", "LXV"):
            if key not in params:
                raise OpusError(f"Parameters of {block_id} lack {key}.")
        if params["DPF"] != 1:
            raise OpusError(f"{block_id}: data format DPF={params['DPF']} is unsupported (only 1, float32).")
        points = params["NPT"]
        if not isinstance(points, int) or points < 1 or 4 * points > entry.size:
            raise OpusError(f"{block_id}: NPT={points} does not fit in a {entry.size}-byte block.")
        scale = params.get("CSF", 1.0)
        if scale != 1.0:
            raise OpusError(f"{block_id}: CSF={scale} is unsupported (scaling not verified on any sample).")
        values = array("f")
        values.frombytes(data[entry.offset:entry.offset + 4 * points])
        if sys.byteorder != "little":
            values.byteswap()
        if any(not math.isfinite(v) for v in values):
            raise OpusError(f"{block_id} contains a non-finite value.")
        first, last = params["FXV"], params["LXV"]
        step = (last - first) / (points - 1) if points > 1 else 0.0
        x = [first + index * step for index in range(points)]
        warnings = []
        if params.get("DXU") not in AXIS_UNITS:
            warnings.append(f"Axis unit code DXU={params.get('DXU')!r} is not one verified by this reader.")
        for key, extreme in (("MXY", max), ("MNY", min)):
            if key in params and not math.isclose(params[key], extreme(values), rel_tol=0, abs_tol=1e-7):
                warnings.append(f"{key}={params[key]!r} differs from the stored {extreme.__name__} value.")
        if name.startswith("unknown"):
            warnings.append("Data type code not seen in the samples: values decoded, meaning unknown.")
        return DataBlock(block_id, entry, status, params, x, values, entry.size // 4 - points, warnings)

    @staticmethod
    def describe(block):
        """Metadata of one data block (JSON-ready dict)."""
        kind = block.block_id.split("@")[0]
        signal = next((text for key, text in SIGNALS.items() if kind.startswith(key)), None)
        return {
            "block_id": block.block_id,
            "type": block.entry.type_hex,
            "parameter_block_type": block.parameter_entry.type_hex,
            "offset": block.entry.offset,
            "points": len(block.values),
            "trailing_words_ignored": block.trailing_words,
            "first_x": block.parameters["FXV"],
            "last_x": block.parameters["LXV"],
            "x_unit_code": block.parameters.get("DXU"),
            "x_unit": AXIS_UNITS.get(block.parameters.get("DXU")),
            "signal": signal,
            "parameters": block.parameters,
        }


def write_outputs(reader, destination, force=False):
    """Write CSV files, history and metadata.json into a new folder.

    One data block gives ``spectrum.csv`` (x, value). Several give
    ``spectra_long.csv`` (block_id, point_index, x, value) and
    ``blocks.csv``. Report tables go to ``peak_tables.csv`` (long form).
    """
    if destination.exists():
        if not force:
            raise OpusError(f"Output folder {destination} exists; pass --force to replace it.")
        shutil.rmtree(destination)
    destination.mkdir(parents=True)
    try:
        if len(reader.blocks) == 1:
            block = reader.blocks[0]
            unit = "cm-1" if block.parameters.get("DXU") == "WN" else str(block.parameters.get("DXU"))
            with (destination / "spectrum.csv").open("x", encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow((f"x_{unit}", block.block_id))
                writer.writerows((repr(x), repr(v)) for x, v in zip(block.x, block.values))
        else:
            with (destination / "spectra_long.csv").open("x", encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(("block_id", "point_index", "x", "value"))
                for block in reader.blocks:
                    writer.writerows((block.block_id, index, repr(x), repr(v))
                                     for index, (x, v) in enumerate(zip(block.x, block.values)))
            with (destination / "blocks.csv").open("x", encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(("block_id", "type", "points", "first_x", "last_x", "x_unit_code", "signal"))
                for item in reader.metadata["data_blocks"]:
                    writer.writerow((item["block_id"], item["type"], item["points"], repr(item["first_x"]),
                                     repr(item["last_x"]), item["x_unit_code"], item["signal"]))
        if reader.reports:
            with (destination / "peak_tables.csv").open("x", encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(("report_type", "about_block", "table", "row", "column", "value"))
                for report in reader.reports:
                    for number, table in enumerate(report["tables"]):
                        for row_index, row in enumerate(table["rows"]):
                            writer.writerows((report["type"], report["about_block"], number, row_index, name, repr(v))
                                             for name, v in zip(table["columns"], row))
        if reader.history:
            text = "\n\n".join(item["text"].replace("\0", "\n") for item in reader.history)
            (destination / "history.txt").write_text(text, encoding="utf-8")
        metadata = dict(reader.metadata, reports=[{k: v for k, v in r.items() if k != "tables"}
                                                  | {"tables": len(r["tables"])} for r in reader.reports],
                        history=[{"type": h["type"], "characters": len(h["text"])} for h in reader.history])
        (destination / "metadata.json").write_text(
            json.dumps(metadata, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    except (OSError, ValueError, KeyboardInterrupt):
        shutil.rmtree(destination, ignore_errors=True)
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("input", type=Path)
    parser.add_argument("--output", type=Path, help="New folder for CSV data and metadata. Omit to inspect.")
    parser.add_argument("--force", action="store_true", help="Replace an existing output folder.")
    parser.add_argument("--max-bytes", type=int, default=DEFAULT_MAX_BYTES, help="Refuse larger inputs.")
    sys.stdout.reconfigure(encoding="utf-8")  # JSON on stdout is UTF-8, whatever the console
    args = parser.parse_args()
    try:
        reader = OpusReader(args.input, args.max_bytes)
        if args.output is None:
            print(json.dumps(reader.metadata, ensure_ascii=False, indent=2, allow_nan=False))
            return
        write_outputs(reader, args.output, args.force)
        summary = ", ".join(f"{b.block_id} ({len(b.values)})" for b in reader.blocks)
        print(f"Extracted {summary} to {args.output}")
        for warning in reader.metadata["warnings"]:
            print(warning, file=sys.stderr)
    except (OSError, OpusError) as error:
        parser.exit(2, f"Cannot extract OPUS: {error}\n")


if __name__ == "__main__":
    main()
