# SPDX-License-Identifier: MIT
"""Inspect and extract Thermo OMNIC .spa spectra and .spg spectrum groups.

The layout was worked out from the bytes of public sample files and checked
point by point against OMNIC CSV exports of the same spectra; see
REPORT-section.md next to the test results. Only the variant seen in those
samples is read: a "Spectral Data File" header, a directory of 16-byte
entries at byte 0x130, float32 data with data-type code 3, an evenly
spaced x axis in cm^-1 and y in absorbance or %T. Anything else is refused.

Author: Ada (assistant of A. Gomez-Sanchez), 2026. Licence: MIT.
"""

import argparse
import csv
import datetime
import hashlib
import json
import math
import shutil
import struct
import sys
from dataclasses import dataclass
from pathlib import Path

SIGNATURE = b"Spectral Data File\r\n"
TITLE_SLICE = slice(0x1E, 0x11E)
FILE_FIELDS = struct.Struct("<5HII")  # 0x11E: five uint16, then time and one uint32
DIRECTORY_OFFSET = 0x130
ENTRY = struct.Struct("<HIIHHH")
SPECTRUM_HEADER = struct.Struct("<4I2f")
SPECTRUM_HEADER_SIZE = 140
TITLE_RECORD_SIZE = 264  # group block 107: 256-byte title, uint32 time, uint32

# Block type codes seen in the samples (directory entry field 0).
HEADER_BLOCK = 2
DATA_BLOCK = 3
HISTORY_BLOCK = 27
GROUP_TITLE_BLOCK = 107
PARAMETER_BLOCK = 130
AUX_ARRAY_BLOCKS = {103: 101, 102: 100}  # float32 array -> its 24-byte header
LAYOUTS = {1: "single spectrum (SPA)", 10: "spectrum group (SPG)"}

DATA_TYPE_FLOAT32 = 3
X_UNITS = {1: ("wavenumber", "cm^-1")}
Y_UNITS = {16: ("transmittance", "%T"), 17: ("absorbance", "absorbance units")}
# OMNIC stores times as seconds since 1899-12-31 00:00 UTC (checked against the
# local times with GMT offsets written in the history and title text).
EPOCH = datetime.datetime(1899, 12, 31, tzinfo=datetime.UTC)

DEFAULT_MAX_BYTES = 64 * 1024 * 1024
MAX_ENTRIES = 100_000
MAX_POINTS = 10_000_000


class OmnicError(ValueError):
    """Malformed data or an OMNIC variant this reader does not support."""


@dataclass(frozen=True)
class Entry:
    block_type: int
    offset: int
    size: int
    spectrum: int
    sub_index: int


def omnic_time(seconds):
    """Convert an OMNIC timestamp to an ISO 8601 UTC string.

    Parameters
    ----------
    seconds : int
        Unsigned seconds since 1899-12-31 00:00 UTC, as stored in the file.

    Returns
    -------
    str or None
        ISO 8601 text with a +00:00 offset, or None for a zero timestamp.

    Examples
    --------
    >>> omnic_time(0xEAB1156E)
    '2024-10-08T14:45:02+00:00'
    >>> omnic_time(0) is None
    True
    """
    if not seconds:
        return None
    return (EPOCH + datetime.timedelta(seconds=seconds)).isoformat()


def evenly_spaced(first, last, count):
    """Return `count` axis values from `first` to `last`, ends included.

    Parameters
    ----------
    first, last : float
        Axis values of the first and last stored point, in file order.
    count : int
        Number of points, at least 1.

    Returns
    -------
    list of float
        Values in stored order; the step is (last - first) / (count - 1).

    Examples
    --------
    >>> evenly_spaced(4.0, 1.0, 4)
    [4.0, 3.0, 2.0, 1.0]
    """
    if count < 1:
        raise OmnicError(f"Axis needs at least one point, got {count}")
    if count == 1:
        return [first]
    step = (last - first) / (count - 1)
    return [first + index * step for index in range(count - 1)] + [last]


def decode_text(raw, encoding):
    """Decode a NUL-terminated text block; return (text, had_undecodable)."""
    raw = raw.split(b"\0", 1)[0]
    text = raw.decode(encoding, errors="replace")
    return text, "�" in text


def printable_strings(raw, minimum=4, encoding="cp1252"):
    """Return runs of printable bytes (length >= minimum) from a binary block."""
    runs, current = [], bytearray()
    for byte in raw + b"\0":
        if byte >= 0x20 or byte in (9, 10, 13):
            current.append(byte)
            continue
        if len(current) >= minimum:
            runs.append(current.decode(encoding, errors="replace").strip())
        current = bytearray()
    return [run for run in runs if run]


class OmnicReader:
    """Read the directory, spectra and metadata of one .spa or .spg file.

    Parameters
    ----------
    path : str or Path
        Input file.
    max_bytes : int, default 64 MiB
        Files above this size are refused before reading.
    text_encoding : str, default "cp1252"
        Code page of the history and title text (OMNIC writes the Windows
        ANSI code page of the collecting PC; e.g. "gbk" for Chinese).
    allow_unknown_units : bool, default False
        Export spectra whose unit codes are not in the verified tables,
        keeping only the numeric codes, instead of refusing them.

    Raises
    ------
    OmnicError
        Wrong signature, truncated file or unsupported variant.
    """

    def __init__(self, path, max_bytes=DEFAULT_MAX_BYTES, text_encoding="cp1252",
                 allow_unknown_units=False):
        self.path = Path(path)
        size = self.path.stat().st_size
        if size > max_bytes:
            raise OmnicError(f"File is {size} bytes, above the {max_bytes}-byte limit (--max-bytes)")
        self.raw = self.path.read_bytes()
        "".encode(text_encoding)  # LookupError at the door for an unknown codec
        self.encoding = text_encoding
        self.allow_unknown_units = allow_unknown_units
        self.warnings = []
        self._parse()

    def _parse(self):
        raw = self.raw
        if not raw.startswith(SIGNATURE):
            raise OmnicError("Missing 'Spectral Data File' signature: not an OMNIC .spa/.spg file")
        if len(raw) < DIRECTORY_OFFSET:
            raise OmnicError("File ends inside the OMNIC file header")
        fields = FILE_FIELDS.unpack_from(raw, 0x11E)
        layout_code, entry_count = fields[1], fields[4]
        if layout_code not in LAYOUTS:
            raise OmnicError(f"Unsupported OMNIC layout code {layout_code} at byte 0x120 (known: 1, 10)")
        if not 0 < entry_count <= MAX_ENTRIES:
            raise OmnicError(f"Implausible directory entry count {entry_count}")
        directory_end = DIRECTORY_OFFSET + ENTRY.size * entry_count
        if directory_end > len(raw):
            raise OmnicError("File ends inside the block directory (truncated)")
        self.layout = LAYOUTS[layout_code]
        group = layout_code == 10
        self.entries = []
        for index in range(entry_count):
            block_type, offset, size, field_a, field_b, _ = ENTRY.unpack_from(
                raw, DIRECTORY_OFFSET + index * ENTRY.size)
            if offset < directory_end or offset + size > len(raw):
                raise OmnicError(
                    f"Block {index} (type {block_type}) at byte {offset} with {size} bytes "
                    f"lies outside the file of {len(raw)} bytes (truncated?)")
            spectrum, sub_index = (field_a, field_b) if group else (0, field_a)
            self.entries.append(Entry(block_type, offset, size, spectrum, sub_index))
        self.file_header = {
            "u16_at_0x11E": fields[0],
            "layout_code_at_0x120": layout_code,
            "u16_at_0x122": fields[2],
            "u16_at_0x124": fields[3],
            "directory_entries": entry_count,
            "time_utc": omnic_time(fields[5]),
            "time_raw": fields[5],
            "u32_after_time": fields[6],
        }
        title, bad = decode_text(raw[TITLE_SLICE], self.encoding)
        self.title = title
        if bad:
            self.warnings.append(f"File title has bytes undecodable as {self.encoding}.")

        indexes = sorted({entry.spectrum for entry in self.entries})
        if indexes != list(range(len(indexes))):
            raise OmnicError(f"Spectrum indexes are not contiguous from 0: {indexes}")
        if not group and indexes != [0]:
            raise OmnicError("Single-spectrum layout with more than one spectrum")
        if fields[3] != len(indexes):
            self.warnings.append(
                f"Header field at 0x124 is {fields[3]} but the directory holds {len(indexes)} "
                "spectra; the directory was used.")
        self.spectra = [self._spectrum(index, group) for index in indexes]

    def _blocks(self, spectrum, block_type):
        return [entry for entry in self.entries
                if entry.spectrum == spectrum and entry.block_type == block_type]

    def _one(self, spectrum, block_type, required=True):
        found = self._blocks(spectrum, block_type)
        if len(found) > 1:
            raise OmnicError(f"Spectrum {spectrum} has {len(found)} blocks of type {block_type}")
        if not found and required:
            raise OmnicError(f"Spectrum {spectrum} has no block of type {block_type}")
        return found[0] if found else None

    def _spectrum(self, index, group):
        raw = self.raw
        header_entry = self._one(index, HEADER_BLOCK)
        if header_entry.size != SPECTRUM_HEADER_SIZE:
            raise OmnicError(f"Spectrum {index}: header block has {header_entry.size} bytes, expected 140")
        data_type, points, x_code, y_code, first_x, last_x = SPECTRUM_HEADER.unpack_from(
            raw, header_entry.offset)
        if data_type != DATA_TYPE_FLOAT32:
            raise OmnicError(f"Spectrum {index}: unsupported data type code {data_type} (only 3, float32)")
        if not 0 < points <= MAX_POINTS:
            raise OmnicError(f"Spectrum {index}: implausible point count {points}")
        if not (math.isfinite(first_x) and math.isfinite(last_x)) or (points > 1 and first_x == last_x):
            raise OmnicError(f"Spectrum {index}: invalid axis limits {first_x}, {last_x}")
        for code, table, name in ((x_code, X_UNITS, "x"), (y_code, Y_UNITS, "y")):
            if code not in table:
                message = f"Spectrum {index}: unknown {name} unit code {code}"
                if not self.allow_unknown_units:
                    raise OmnicError(message + " (use --allow-unknown-units to export with the code only)")
                self.warnings.append(message + "; exported with the numeric code only.")
        data_entry = self._one(index, DATA_BLOCK)
        if data_entry.size != 4 * points:
            raise OmnicError(
                f"Spectrum {index}: data block has {data_entry.size} bytes, header says {points} float32")
        values = struct.unpack_from(f"<{points}f", raw, data_entry.offset)
        header_words = struct.unpack_from("<35I", raw, header_entry.offset)

        if group:
            title_entry = self._one(index, GROUP_TITLE_BLOCK)
            if title_entry.size != TITLE_RECORD_SIZE:
                raise OmnicError(f"Spectrum {index}: title block has {title_entry.size} bytes, expected 264")
            title, bad = decode_text(raw[title_entry.offset:title_entry.offset + 256], self.encoding)
            time_raw, after_time = struct.unpack_from("<II", raw, title_entry.offset + 256)
        else:
            title, bad = self.title, False
            time_raw, after_time = self.file_header["time_raw"], self.file_header["u32_after_time"]
        if bad:
            self.warnings.append(f"Spectrum {index}: title has bytes undecodable as {self.encoding}.")

        history = []
        for entry in self._blocks(index, HISTORY_BLOCK):
            text, bad = decode_text(raw[entry.offset:entry.offset + entry.size], self.encoding)
            history.append(text)
            if bad:
                self.warnings.append(
                    f"Spectrum {index}: history has bytes undecodable as {self.encoding} "
                    "(try --text-encoding).")
        parameters = [
            {"sub_index": entry.sub_index, "bytes": entry.size,
             "strings": printable_strings(raw[entry.offset:entry.offset + entry.size],
                                          encoding=self.encoding)}
            for entry in self._blocks(index, PARAMETER_BLOCK)
        ]
        auxiliary = []
        for array_type, header_type in AUX_ARRAY_BLOCKS.items():
            array_entry = self._one(index, array_type, required=False)
            if array_entry is None:
                continue
            if array_entry.size % 4:
                raise OmnicError(f"Spectrum {index}: block {array_type} is not a whole number of float32")
            aux_header = self._one(index, header_type, required=False)
            words = None
            if aux_header is not None and aux_header.size == 24:
                words = list(struct.unpack_from("<6I", raw, aux_header.offset))
            auxiliary.append({
                "block_type": array_type,
                "header_block_type": header_type if aux_header else None,
                "header_u32": words,
                "header_f32": None if aux_header is None or aux_header.size != 24
                else list(struct.unpack_from("<6f", raw, aux_header.offset)),
                "points": array_entry.size // 4,
                "offset": array_entry.offset,
            })
        x_name, x_unit = X_UNITS.get(x_code, (None, None))
        y_name, y_unit = Y_UNITS.get(y_code, (None, None))
        known = {HEADER_BLOCK, DATA_BLOCK, HISTORY_BLOCK, GROUP_TITLE_BLOCK, PARAMETER_BLOCK,
                 *AUX_ARRAY_BLOCKS, *AUX_ARRAY_BLOCKS.values()}
        other = [
            {"block_type": entry.block_type, "sub_index": entry.sub_index, "bytes": entry.size,
             "hex": raw[entry.offset:entry.offset + min(entry.size, 512)].hex()}
            for entry in self.entries if entry.spectrum == index and entry.block_type not in known
        ]
        return {
            "index": index,
            "title": title,
            "time_utc": omnic_time(time_raw),
            "time_raw": time_raw,
            "u32_after_time": after_time,
            "points": points,
            "data_type_code": data_type,
            "x": {"quantity": x_name, "unit": x_unit, "unit_code": x_code,
                  "first": first_x, "last": last_x,
                  "spacing": "even; x[i] = first + i*(last-first)/(points-1), stored order"},
            "y": {"quantity": y_name, "unit": y_unit, "unit_code": y_code},
            "reference_laser_wavenumber_cm-1": struct.unpack_from("<f", raw, header_entry.offset + 80)[0],
            "header_u32": list(header_words),
            "history": history,
            "parameter_blocks": parameters,
            "auxiliary_arrays": auxiliary,
            "other_blocks": other,
            "_values": values,
        }

    def axis(self, spectrum):
        """Return the x values of one spectrum (list of float, stored order)."""
        return evenly_spaced(spectrum["x"]["first"], spectrum["x"]["last"], spectrum["points"])

    def auxiliary_values(self, item):
        """Return one auxiliary float32 array (tuple, stored order)."""
        return struct.unpack_from(f"<{item['points']}f", self.raw, item["offset"])

    @property
    def metadata(self):
        """Metadata dictionary for metadata.json (no data values)."""
        spectra = []
        for spectrum in self.spectra:
            item = {key: value for key, value in spectrum.items() if not key.startswith("_")}
            item["auxiliary_arrays"] = [
                {key: value for key, value in aux.items() if key != "offset"}
                for aux in spectrum["auxiliary_arrays"]]
            spectra.append(item)
        return {
            "source_file": self.path.name,
            "source_sha256": hashlib.sha256(self.raw).hexdigest(),
            "source_bytes": len(self.raw),
            "format": "Thermo OMNIC",
            "variant": self.layout,
            "file_title": self.title,
            "file_header": self.file_header,
            "text_encoding": self.encoding,
            "spectrum_count": len(self.spectra),
            "spectra": spectra,
            "auxiliary_array_note": (
                "Blocks 103 and 102 are float32 arrays with their 24-byte headers 101 and 100. "
                "In the samples they peak at the middle index (interferogram-like); which one is "
                "sample or background is not established. Exported raw, by index only."),
            "value_note": "y values are the stored float32 values in stored order; nothing is sorted, "
                          "interpolated or converted.",
            "warnings": list(self.warnings),
        }


def column_name(spectrum, axis):
    """CSV column name for the x or y quantity of a spectrum."""
    info = spectrum[axis]
    if info["quantity"] is None:
        return f"{axis}_unit_code_{info['unit_code']}"
    unit = info["unit"].replace(" ", "_")
    return info["quantity"] if info["quantity"] == "absorbance" else f"{info['quantity']}_{unit}"


def export(reader, destination, force=False):
    """Write CSV files and metadata.json into a new folder.

    Parameters
    ----------
    reader : OmnicReader
    destination : Path
        Folder to create. It must not exist unless `force` is True, in which
        case the existing folder is removed first.
    force : bool, default False

    Returns
    -------
    list of Path
        Files written.
    """
    destination = Path(destination)
    if destination.exists():
        if not force:
            raise FileExistsError(f"{destination} exists; use --force to replace it")
        if not destination.is_dir():
            raise FileExistsError(f"{destination} exists and is not a folder")
        shutil.rmtree(destination)
    destination.mkdir(parents=True)
    written = []

    def open_new(name):
        path = destination / name
        written.append(path)
        return path.open("x", encoding="utf-8", newline="")

    try:
        if len(reader.spectra) == 1:
            spectrum = reader.spectra[0]
            with open_new("spectrum.csv") as stream:
                writer = csv.writer(stream)
                writer.writerow(("point_index", column_name(spectrum, "x"), column_name(spectrum, "y")))
                writer.writerows(zip(range(spectrum["points"]), map(repr, reader.axis(spectrum)),
                                     map(repr, spectrum["_values"])))
        else:
            with open_new("spectra.csv") as stream:
                writer = csv.writer(stream)
                writer.writerow(("spectrum_index", "point_index", "x", "y"))
                for spectrum in reader.spectra:
                    writer.writerows(
                        (spectrum["index"], point, repr(x), repr(y)) for point, (x, y) in
                        enumerate(zip(reader.axis(spectrum), spectrum["_values"])))
            with open_new("spectra_index.csv") as stream:
                writer = csv.writer(stream)
                writer.writerow(("spectrum_index", "title", "time_utc", "points", "x_quantity", "x_unit",
                                 "x_first", "x_last", "y_quantity", "y_unit"))
                for spectrum in reader.spectra:
                    writer.writerow((spectrum["index"], spectrum["title"], spectrum["time_utc"],
                                     spectrum["points"], spectrum["x"]["quantity"], spectrum["x"]["unit"],
                                     repr(spectrum["x"]["first"]), repr(spectrum["x"]["last"]),
                                     spectrum["y"]["quantity"], spectrum["y"]["unit"]))
        if any(spectrum["auxiliary_arrays"] for spectrum in reader.spectra):
            with open_new("auxiliary_arrays.csv") as stream:
                writer = csv.writer(stream)
                writer.writerow(("spectrum_index", "block_type", "point_index", "value"))
                for spectrum in reader.spectra:
                    for item in spectrum["auxiliary_arrays"]:
                        writer.writerows(
                            (spectrum["index"], item["block_type"], point, repr(value))
                            for point, value in enumerate(reader.auxiliary_values(item)))
        with open_new("metadata.json") as stream:
            json.dump(reader.metadata, stream, ensure_ascii=False, indent=2, allow_nan=False)
            stream.write("\n")
    except (OSError, ValueError, KeyboardInterrupt):
        shutil.rmtree(destination, ignore_errors=True)
        raise
    return written


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("input", type=Path, help="OMNIC .spa or .spg file")
    parser.add_argument("--output", type=Path, help="New folder for CSV data and metadata. Omit to inspect.")
    parser.add_argument("--force", action="store_true", help="Replace the output folder if it exists")
    parser.add_argument("--max-bytes", type=int, default=DEFAULT_MAX_BYTES,
                        help=f"Refuse larger inputs (default {DEFAULT_MAX_BYTES})")
    parser.add_argument("--text-encoding", default="cp1252",
                        help="Code page of title/history text (default cp1252; e.g. gbk)")
    parser.add_argument("--allow-unknown-units", action="store_true",
                        help="Export spectra with unverified unit codes, keeping the codes only")
    sys.stdout.reconfigure(encoding="utf-8")  # JSON on stdout is UTF-8, whatever the console
    args = parser.parse_args(argv)
    try:
        reader = OmnicReader(args.input, args.max_bytes, args.text_encoding, args.allow_unknown_units)
        if args.output is None:
            if hasattr(sys.stdout, "reconfigure"):
                sys.stdout.reconfigure(encoding="utf-8")  # titles may be outside the console code page
            print(json.dumps(reader.metadata, ensure_ascii=False, indent=2, allow_nan=False))
            return
        export(reader, args.output, args.force)
        points = sum(spectrum["points"] for spectrum in reader.spectra)
        print(f"Extracted {len(reader.spectra)} spectra, {points} points, to {args.output}")
        for warning in reader.warnings:
            print(warning, file=sys.stderr)
    except (OSError, OmnicError, LookupError) as error:
        parser.exit(2, f"Cannot extract OMNIC file: {error}\n")


if __name__ == "__main__":
    main()
