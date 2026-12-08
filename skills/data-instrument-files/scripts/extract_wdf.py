# SPDX-License-Identifier: MIT
"""Inspect and extract ordinary single-track Renishaw WiRE WDF1 files."""

import argparse
import csv
import json
import math
import os
import struct
import sys
from array import array
from dataclasses import dataclass
from pathlib import Path

BLOCK_HEADER = struct.Struct("<4sIQ")
ORIGIN_HEADER = struct.Struct("<II16s")
MAP_AREA = struct.Struct("<I4x3f3f4I")
POSITION_TYPES = {3: "x", 4: "y", 5: "z", 24: "z_actual", 25: "z_error"}
UNITS = {
    1: "cm^-1 (Raman shift)",
    2: "cm^-1 (wavenumber)",
    3: "nm",
    4: "eV",
    5: "um",
    6: "counts",
    7: "electrons",
    8: "mm",
    9: "m",
    12: "s",
    24: "FILETIME ticks (100 ns since 1601-01-01 UTC)",
}
REPORTED_BLOCKS = {"WDF1", "DATA", "XLST", "ORGN", "WMAP"}
MAX_POINTS_PER_SPECTRUM = 1_000_000
MAX_BLOCK_COUNT = 100_000
MAX_ORIGIN_COUNT = 1024


class WdfError(ValueError):
    """Malformed data or an unsupported format variant."""


@dataclass(frozen=True)
class Block:
    name: str
    uid: int
    offset: int
    size: int


@dataclass(frozen=True)
class Origin:
    label: str
    type_code: int
    unit_code: int
    primary: bool
    offset: int
    column: str | None

    def describe(self):
        return {
            "label": self.label,
            "type_code": self.type_code,
            "unit_code": self.unit_code,
            "unit": UNITS.get(self.unit_code),
            "primary": self.primary,
            "export_column": self.column,
        }


def decode_label(raw):
    return raw.split(b"\0", 1)[0].decode("utf-8", errors="replace")


def exact_read(source, length):
    data = source.read(length)
    if len(data) != length:
        raise WdfError(f"Unexpected end of input at byte {source.tell()}.")
    return data


def scan_blocks(source):
    size = os.fstat(source.fileno()).st_size
    offset = 0
    blocks = []
    while offset < size:
        source.seek(offset)
        tag, uid, length = BLOCK_HEADER.unpack(exact_read(source, BLOCK_HEADER.size))
        if not blocks and (tag, uid, length) != (b"WDF1", 1, 512):
            raise WdfError("Expected a 512-byte WDF1 version 1 header.")
        if length < BLOCK_HEADER.size or offset + length > size:
            raise WdfError(f"Invalid WDF block length at byte {offset}.")
        if len(blocks) == MAX_BLOCK_COUNT:
            raise WdfError("Block count exceeds the supported limit.")
        blocks.append(Block(tag.decode("ascii", errors="replace"), uid, offset + 16, length - 16))
        offset += length
    return blocks


def find_block(blocks, name, required=True):
    matches = [block for block in blocks if block.name == name]
    if len(matches) > 1:
        raise WdfError(f"Multiple {name} blocks have ambiguous meaning for this reader.")
    if required and not matches:
        raise WdfError(f"Missing required {name} block.")
    return matches[0] if matches else None


def read_float32(source, count):
    values = array("f")
    if values.itemsize != 4:
        raise WdfError("This Python runtime does not use 4-byte array floats.")
    values.frombytes(exact_read(source, 4 * count))
    if sys.byteorder != "little":
        values.byteswap()
    return values


class WdfReader:
    def __init__(self, path):
        self.path = Path(path)
        with self.path.open("rb") as source:
            blocks = scan_blocks(source)
            header_block = find_block(blocks, "WDF1")
            self.data = find_block(blocks, "DATA")
            x_axis = find_block(blocks, "XLST")
            source.seek(header_block.offset - BLOCK_HEADER.size)
            header = exact_read(source, 512)
            flags, = struct.unpack_from("<Q", header, 16)
            tracks, = struct.unpack_from("<I", header, 52)
            points, capacity, count, accumulations, _, x_count, origin_count = struct.unpack_from(
                "<IQQ4I", header, 60
            )
            if flags & (1 | 8) or tracks > 1:
                raise WdfError("Interleaved XY or multitrack data is unsupported.")
            if not 0 < points <= MAX_POINTS_PER_SPECTRUM or not 0 < count <= capacity:
                raise WdfError("Empty or unsupported spectrum dimensions.")
            if self.data.size not in (4 * points * count, 4 * points * capacity):
                raise WdfError("DATA size disagrees with the reported number of spectra and points.")
            if x_count != points or x_axis.size != 8 + 4 * points:
                raise WdfError("XLST is incompatible with a single shared spectral axis.")
            source.seek(x_axis.offset)
            axis_type, axis_unit = struct.unpack("<II", exact_read(source, 8))
            self.axis = read_float32(source, points)
            if any(not math.isfinite(value) for value in self.axis):
                raise WdfError("XLST contains a nonfinite axis value.")
            self.count = count
            self.points = points
            self.origins = self._read_origins(source, find_block(blocks, "ORGN", False), capacity, origin_count)
            self.map_area = self._read_map(source, find_block(blocks, "WMAP", False))

        scan_type, measurement_type, start, end, intensity_unit, laser = struct.unpack_from(
            "<IIQQIf", header, 128
        )
        warnings = []
        if count < capacity:
            warnings.append("Only the recorded spectra are exported. The file reports unused capacity.")
        if axis_unit not in UNITS:
            warnings.append("The spectral axis unit is unknown. Read its original unit code.")
        if intensity_unit not in UNITS:
            warnings.append("The intensity unit is unknown. Read its original unit code.")
        if measurement_type == 3 or self.map_area:
            columns = {origin.column for origin in self.origins}
            if not {"x", "y"} <= columns:
                warnings.append("The input does not have both measured X and Y position columns.")
            if any(item.column in ("x", "y", "z") and item.unit_code not in (3, 5, 8, 9) for item in self.origins):
                warnings.append("A spatial position has an unrecognized length unit. No conversion was applied.")
        self.metadata = {
            "source_file": self.path.name,
            "format": "Renishaw WiRE WDF1",
            "wire_application": decode_label(header[96:120]),
            "wire_version": ".".join(map(str, struct.unpack_from("<4H", header, 120))),
            "title": decode_label(header[240:400]),
            "header_flags": flags,
            "scan_type_code": scan_type,
            "measurement_type_code": measurement_type,
            "start_filetime": start or None,
            "end_filetime": end or None,
            "accumulations": accumulations,
            "laser_wavenumber_cm-1": laser if math.isfinite(laser) and laser > 0 else None,
            "spectra": count,
            "spectrum_capacity": capacity,
            "spectral_points": points,
            "axis": {"type_code": axis_type, "unit_code": axis_unit, "unit": UNITS.get(axis_unit)},
            "intensity": {"unit_code": intensity_unit, "unit": UNITS.get(intensity_unit)},
            "origins": [origin.describe() for origin in self.origins],
            "map_area": self.map_area,
            "unexported_blocks": sorted({block.name for block in blocks} - REPORTED_BLOCKS),
            "warnings": warnings,
            "spectrum_order": "DATA and ORGN index, zero based; no sorting or interpolation",
        }

    @staticmethod
    def _read_origins(source, block, capacity, expected_count):
        if not block:
            if expected_count:
                raise WdfError("Missing ORGN block despite nonzero origin count.")
            return []
        if block.size < 4:
            raise WdfError("Missing ORGN list count.")
        source.seek(block.offset)
        count, = struct.unpack("<I", exact_read(source, 4))
        stride = ORIGIN_HEADER.size + capacity * 8
        if count != expected_count or count > MAX_ORIGIN_COUNT or block.size != 4 + count * stride:
            raise WdfError("ORGN block size or list count is incompatible with this reader.")
        origins = []
        columns = set()
        for index in range(count):
            source.seek(block.offset + 4 + index * stride)
            raw_type, unit, label = ORIGIN_HEADER.unpack(exact_read(source, ORIGIN_HEADER.size))
            type_code = raw_type & 0x7FFFFFFF
            column = "time_filetime" if (type_code, unit) == (11, 24) else POSITION_TYPES.get(type_code)
            if column in columns:
                raise WdfError(f"Ambiguous duplicate ORGN column: {column}")
            if column:
                columns.add(column)
            origins.append(Origin(decode_label(label), type_code, unit, bool(raw_type >> 31), source.tell(), column))
        return origins

    @staticmethod
    def _read_map(source, block):
        if not block:
            return None
        if block.size != MAP_AREA.size:
            raise WdfError("Unexpected WMAP block size.")
        source.seek(block.offset)
        flags, *values = MAP_AREA.unpack(exact_read(source, MAP_AREA.size))
        if not all(math.isfinite(value) for value in values[:6]):
            raise WdfError("WMAP contains a nonfinite start or step.")
        return {
            "flags": flags,
            "start_xyz": values[:3],
            "step_xyz": values[3:6],
            "count_xyz": values[6:9],
            "line_focus_count": values[9],
            "unit": "um",
        }

    def spectra(self):
        """Yield one unmodified float32 spectrum at a time in file order."""
        with self.path.open("rb") as source:
            source.seek(self.data.offset)
            for _ in range(self.count):
                yield read_float32(source, self.points)

    def positions(self):
        """Yield spatial coordinates and FILETIME values in matching file order."""
        selected = [origin for origin in self.origins if origin.column]
        if not selected:
            return
        with self.path.open("rb") as source:
            for start in range(0, self.count, 4096):
                count = min(4096, self.count - start)
                columns = []
                for origin in selected:
                    source.seek(origin.offset + start * 8)
                    number_format = "Q" if origin.column == "time_filetime" else "d"
                    columns.append(struct.unpack(f"<{count}{number_format}", exact_read(source, count * 8)))
                yield from zip(*columns, strict=True)


def export_csv(reader, destination):
    destination.mkdir()
    created = []
    try:
        for name in ("axis.csv", "spectra.csv", "positions.csv", "metadata.json"):
            if name == "positions.csv" and not any(origin.column for origin in reader.origins):
                continue
            path = destination / name
            with path.open("x", encoding="utf-8", newline="") as output:
                created.append(path)
                if name == "metadata.json":
                    json.dump(reader.metadata, output, indent=2, allow_nan=False)
                    output.write("\n")
                    continue
                writer = csv.writer(output)
                if name == "axis.csv":
                    writer.writerow(("point_index", "axis_value"))
                    writer.writerows(enumerate(reader.axis))
                elif name == "spectra.csv":
                    writer.writerow(("spectrum_index", *[f"i{point}" for point in range(reader.points)]))
                    writer.writerows((index, *spectrum) for index, spectrum in enumerate(reader.spectra()))
                else:
                    columns = (origin.column for origin in reader.origins if origin.column)
                    writer.writerow(("spectrum_index", *columns))
                    writer.writerows((index, *row) for index, row in enumerate(reader.positions()))
    except (OSError, ValueError, KeyboardInterrupt):
        for path in created:
            path.unlink()
        destination.rmdir()
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--output", type=Path, help="New folder for CSV data and metadata. Omit to inspect.")
    args = parser.parse_args()
    try:
        reader = WdfReader(args.input)
        if args.output is None:
            print(json.dumps(reader.metadata, indent=2, allow_nan=False))
        else:
            export_csv(reader, args.output)
            print(f"Extracted {reader.count} spectra x {reader.points} points to {args.output}")
            for warning in reader.metadata["warnings"]:
                print(warning, file=sys.stderr)
    except (OSError, WdfError) as error:
        parser.exit(2, f"Cannot extract WDF: {error}\n")


if __name__ == "__main__":
    main()
