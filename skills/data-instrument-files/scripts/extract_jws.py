# SPDX-License-Identifier: MIT
"""Inspect and extract single-channel JASCO Spectra Manager JWS spectra.

A JWS file is an OLE2 Compound File (CFB). This reader contains its own
minimal CFB parser (standard library only) and decodes the streams seen in
JASCO FT/IR-4700 files written by Spectra Manager:

* ``DataInfo``: point count, first and last X, X interval, display range.
* ``Y-Data``: little-endian float32 ordinates, one per point.
* ``MeasParam``: typed list of measurement parameters (kept raw by id).
* ``BaseInfo``, ``SampleInfo``, ``UserInfo``, ``ModuleInfo``, ``Histories``:
  original path, dates, user strings, instrument and processing history.

Reverse engineered from the four public samples and from the JASCO TXT export
paired with one of them (Zenodo 13347737). Only the DataInfo layout seen in
those samples (one channel, X in wavenumbers, Y in percent transmittance) is
accepted; any other layout is refused instead of guessed.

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
from array import array
from pathlib import Path

CFB_SIGNATURE = bytes.fromhex("d0cf11e0a1b11ae1")
FREE, END_OF_CHAIN, FAT_SECTOR, DIFAT_SECTOR = 0xFFFFFFFF, 0xFFFFFFFE, 0xFFFFFFFD, 0xFFFFFFFC
MAX_REGULAR_SECTOR = 0xFFFFFFFA
NO_STREAM = 0xFFFFFFFF
DEFAULT_MAX_BYTES = 64 * 1024 * 1024
MAX_POINTS = 10_000_000
REQUIRED_STREAMS = ("DataInfo", "Y-Data")
OLE_EPOCH = datetime.datetime(1899, 12, 30)

# DataInfo layout seen in every sample: version 3 and one channel.
SUPPORTED_DATAINFO_FLAGS = (3, 1, 0, 1, 1)
# Axis code pair seen in every sample; the paired TXT export shows that it
# means X = wavenumber (cm-1) and Y = transmittance (%T).
UNIT_CODES = {
    (0x10000100, 0, 0x10000100, 0): {
        "x": ("wavenumber", "cm-1"),
        "y": ("transmittance", "%T"),
    },
}
DATAINFO = struct.Struct("<6I3d4I4d")
# MeasParam value types: struct code per type id; 8 is a UTF-16 string.
PARAM_TYPES = {2: "h", 3: "i", 4: "f", 5: "d"}
PARAM_STRING = 8
# MeasParam ids whose meaning was confirmed against the paired TXT export.
PARAM_NAMES = {
    1: "accumulation",
    2: "resolution_cm-1",
    3: "aperture_mm",
    4: "scanning_speed_mm_per_s",
    6: "gain",
    12: "measurement_date_ole",
    21: "start_x_float32",
    22: "end_x_float32",
    32: "filter_hz",
}
USER_INFO_STRINGS = 15
USER_INFO_COMPANY_INDEX = 11  # matches "Company" in the paired export


class JwsError(ValueError):
    """Malformed data or an unsupported JWS/CFB variant."""


def ole_date(days):
    """Convert an OLE Automation date (days since 1899-12-30) to ISO text.

    Parameters
    ----------
    days : float
        Day count as stored by the file; no time zone is stored with it.

    Returns
    -------
    str or None
        ``YYYY-MM-DDTHH:MM:SS`` (naive, rounded to the second), or None
        when the value is zero or not finite.

    Examples
    --------
    >>> ole_date(44931.450532407405)
    '2023-01-05T10:48:46'
    >>> ole_date(0.0) is None
    True
    """
    if not math.isfinite(days) or days <= 0 or days > 2_958_465:
        return None
    moment = OLE_EPOCH + datetime.timedelta(days=days)
    return (moment + datetime.timedelta(microseconds=500_000)).replace(microsecond=0).isoformat()


class CompoundFile:
    """Minimal read-only OLE2 Compound File Binary reader.

    Parameters
    ----------
    data : bytes
        Whole file contents.

    Raises
    ------
    JwsError
        If the signature, header or sector chains are invalid or truncated.

    Examples
    --------
    >>> CompoundFile(b"not a compound file")
    Traceback (most recent call last):
    ...
    extract_jws.JwsError: Not an OLE2 compound file (wrong signature).
    """

    def __init__(self, data):
        if len(data) < 512 or data[:8] != CFB_SIGNATURE:
            raise JwsError("Not an OLE2 compound file (wrong signature).")
        if data[28:30] != b"\xfe\xff":
            raise JwsError("Unsupported CFB byte order.")
        sector_shift, mini_shift = struct.unpack_from("<HH", data, 30)
        if sector_shift not in (9, 12) or mini_shift != 6:
            raise JwsError("Unsupported CFB sector sizes.")
        self.data = data
        self.sector_size = 1 << sector_shift
        self.mini_size = 1 << mini_shift
        (fat_count, dir_start, _, self.cutoff, mini_fat_start, _mini_fat_count,
         difat_start, difat_count) = struct.unpack_from("<8I", data, 44)
        if self.cutoff != 4096:
            raise JwsError("Unsupported CFB mini-stream cutoff.")
        fat_sectors = [s for s in struct.unpack_from("<109I", data, 76) if s != FREE]
        seen = set()
        sector = difat_start
        for _ in range(difat_count):
            if sector >= MAX_REGULAR_SECTOR or sector in seen:
                raise JwsError("Broken CFB DIFAT chain.")
            seen.add(sector)
            words = struct.unpack(f"<{self.sector_size // 4}I", self._sector(sector))
            fat_sectors += [s for s in words[:-1] if s != FREE]
            sector = words[-1]
        if len(fat_sectors) != fat_count:
            raise JwsError("CFB FAT sector count disagrees with the header.")
        self.fat = []
        for sector in fat_sectors:
            self.fat += struct.unpack(f"<{self.sector_size // 4}I", self._sector(sector))
        directory = self._chain_bytes(dir_start)
        self.entries = []
        for offset in range(0, len(directory) - 127, 128):
            entry = directory[offset:offset + 128]
            name_length, = struct.unpack_from("<H", entry, 64)
            if name_length > 64 or name_length % 2:
                raise JwsError("Invalid CFB directory entry name length.")
            name = entry[:max(name_length - 2, 0)].decode("utf-16-le", errors="replace")
            left, right, child = struct.unpack_from("<3I", entry, 68)
            start, size = struct.unpack_from("<IQ", entry, 116)
            self.entries.append((name, entry[66], left, right, child, start, size))
        if not self.entries or self.entries[0][1] != 5:
            raise JwsError("CFB root entry is missing.")
        root = self.entries[0]
        self.mini_stream = self._chain_bytes(root[5])[:root[6]] if root[6] else b""
        self.mini_fat = []
        if mini_fat_start < MAX_REGULAR_SECTOR:
            raw = self._chain_bytes(mini_fat_start)
            self.mini_fat = list(struct.unpack(f"<{len(raw) // 4}I", raw))
        self.paths = {}
        self._walk(root[4], "", set())

    def _sector(self, index):
        start = (index + 1) * self.sector_size
        if index >= MAX_REGULAR_SECTOR or start + self.sector_size > len(self.data):
            raise JwsError("CFB sector lies outside the file (truncated file?).")
        return self.data[start:start + self.sector_size]

    def _chain(self, start, table):
        chain = []
        sector = start
        while sector != END_OF_CHAIN:
            if sector >= len(table) or len(chain) > len(table):
                raise JwsError("Broken CFB sector chain.")
            chain.append(sector)
            sector = table[sector]
        return chain

    def _chain_bytes(self, start):
        return b"".join(self._sector(s) for s in self._chain(start, self.fat))

    def _walk(self, index, prefix, seen):
        if index == NO_STREAM:
            return
        if index >= len(self.entries) or index in seen:
            raise JwsError("Broken CFB directory tree.")
        seen.add(index)
        name, kind, left, right, child, start, size = self.entries[index]
        self._walk(left, prefix, seen)
        self._walk(right, prefix, seen)
        path = prefix + name
        if kind == 2:
            self.paths[path] = (start, size)
        elif kind == 1:
            self._walk(child, path + "/", seen)

    def read(self, path):
        """Return the bytes of the stream at ``path`` (``storage/name``)."""
        if path not in self.paths:
            raise JwsError(f"Missing CFB stream: {path}")
        start, size = self.paths[path]
        if size >= self.cutoff:
            data = self._chain_bytes(start)
        else:
            parts = []
            for sector in self._chain(start, self.mini_fat):
                begin = sector * self.mini_size
                if begin + self.mini_size > len(self.mini_stream):
                    raise JwsError("CFB mini sector lies outside the mini stream.")
                parts.append(self.mini_stream[begin:begin + self.mini_size])
            data = b"".join(parts)
        if len(data) < size:
            raise JwsError(f"CFB stream {path} is shorter than its declared size.")
        return data[:size]


def read_utf16(raw, offset):
    """Read one u32-byte-length-prefixed UTF-16LE string; return (text, end)."""
    if offset + 4 > len(raw):
        raise JwsError("String length runs past the end of its stream.")
    length, = struct.unpack_from("<I", raw, offset)
    end = offset + 4 + length
    if length % 2 or end > len(raw):
        raise JwsError("Invalid UTF-16 string length.")
    return raw[offset + 4:end].decode("utf-16-le").rstrip("\0"), end


def parse_meas_param(raw):
    """Decode the MeasParam typed list into ``[{"id", "type", "value"}]``."""
    if len(raw) < 12:
        raise JwsError("MeasParam stream is too short.")
    version, block, count = struct.unpack_from("<3I", raw, 0)
    offset = 12
    params = []
    for _ in range(count):
        if offset + 6 > len(raw):
            raise JwsError("MeasParam list runs past the end of its stream.")
        ident, kind = struct.unpack_from("<IH", raw, offset)
        offset += 6
        if kind == PARAM_STRING:
            value, offset = read_utf16(raw, offset)
        elif kind in PARAM_TYPES:
            code = "<" + PARAM_TYPES[kind]
            if offset + struct.calcsize(code) > len(raw):
                raise JwsError("MeasParam value runs past the end of its stream.")
            value, = struct.unpack_from(code, raw, offset)
            offset += struct.calcsize(code)
            if isinstance(value, float) and not math.isfinite(value):
                value = None
        else:
            raise JwsError(f"Unknown MeasParam value type {kind} (id {ident}).")
        item = {"id": ident, "type": kind, "value": value}
        if ident in PARAM_NAMES:
            item["name"] = PARAM_NAMES[ident]
        params.append(item)
    return {"version": version, "block": block, "count": count, "params": params,
            "unparsed_trailing_bytes": len(raw) - offset}


def parse_strings(raw, offset, count):
    values = []
    for _ in range(count):
        text, offset = read_utf16(raw, offset)
        values.append(text)
    return values, offset


def parse_optional(cfb, warnings):
    """Decode the descriptive streams; problems become warnings, not errors."""
    info = {}
    decoders = {
        "BaseInfo": _base_info,
        "SampleInfo": _sample_info,
        "UserInfo": _user_info,
        "ModuleInfo": _module_info,
        "Histories": _histories,
        "MeasParam": parse_meas_param,
    }
    for name, decoder in decoders.items():
        if name not in cfb.paths:
            warnings.append(f"Stream {name} is absent.")
            continue
        try:
            info[name] = decoder(cfb.read(name))
        except (JwsError, struct.error, UnicodeDecodeError) as error:
            warnings.append(f"Stream {name} was not decoded: {error}")
    return info


def _base_info(raw):
    version, = struct.unpack_from("<I", raw, 0)
    guid = raw[4:20].hex()
    path, end = read_utf16(raw, 21)
    saved, created = struct.unpack_from("<2d", raw, end)
    return {"version": version, "guid_hex": guid, "original_path": path,
            "date_1_ole": saved, "date_1": ole_date(saved),
            "date_2_ole": created, "date_2": ole_date(created)}


def _sample_info(raw):
    days, = struct.unpack_from("<d", raw, 22)
    return {"raw_hex_0_22": raw[:22].hex(), "date_ole": days, "date": ole_date(days)}


def _user_info(raw):
    version, = struct.unpack_from("<I", raw, 0)
    strings, end = parse_strings(raw, 4, USER_INFO_STRINGS)
    if end != len(raw):
        raise JwsError("UserInfo has unexpected trailing bytes.")
    return {"version": version, "strings": strings,
            "company": strings[USER_INFO_COMPANY_INDEX]}


def _module_info(raw):
    version, _, code_a, code_b = struct.unpack_from("<2I2H", raw, 0)
    model, offset = read_utf16(raw, 12)
    serial, offset = read_utf16(raw, offset)
    _, offset = parse_strings(raw, offset, 12)
    accessory_count, = struct.unpack_from("<I", raw, offset)
    offset += 4
    accessories = []
    for _ in range(accessory_count):
        name, offset = read_utf16(raw, offset)
        accessory_serial, offset = read_utf16(raw, offset)
        accessories.append({"name": name, "serial": accessory_serial})
    return {"version": version, "codes": [code_a, code_b], "model": model,
            "serial": serial, "accessories": accessories,
            "unparsed_trailing_hex": raw[offset:].hex()}


def _histories(raw):
    version, count = struct.unpack_from("<2I", raw, 0)
    offset = 8
    steps = []
    for _ in range(count):
        header = raw[offset:offset + 16].hex()
        days, = struct.unpack_from("<d", raw, offset + 16)
        text, offset = read_utf16(raw, offset + 24)
        extra, offset = read_utf16(raw, offset)
        steps.append({"date": ole_date(days), "date_ole": days, "text": text,
                      "extra": extra, "header_hex": header})
    if offset != len(raw):
        raise JwsError("Histories has unexpected trailing bytes.")
    return {"version": version, "steps": steps}


def read_jws(path, max_bytes=DEFAULT_MAX_BYTES):
    """Read one JWS spectrum.

    Parameters
    ----------
    path : str or pathlib.Path
        The ``.jws`` file.
    max_bytes : int, default 64 MiB
        Files larger than this are refused before reading.

    Returns
    -------
    metadata : dict
        Header values, units, parameters, CFB stream list and warnings.
    x : list of float, length n
        X values computed as ``first_x + i * x_interval`` from the doubles in
        DataInfo (cm-1), in file order.
    y : array.array of float32 values, length n
        Ordinates exactly as stored in ``Y-Data``.

    Raises
    ------
    JwsError
        For a non-CFB file, a missing stream, a truncated file or an
        unsupported DataInfo layout.

    Examples
    --------
    >>> read_jws(__file__)
    Traceback (most recent call last):
    ...
    extract_jws.JwsError: Not an OLE2 compound file (wrong signature).
    """
    path = Path(path)
    size = path.stat().st_size
    if size > max_bytes:
        raise JwsError(f"File is {size} bytes, above the {max_bytes}-byte limit.")
    raw = path.read_bytes()
    cfb = CompoundFile(raw)
    for name in REQUIRED_STREAMS:
        if name not in cfb.paths:
            raise JwsError(f"Not a JWS spectrum: missing {name} stream.")
    info = cfb.read("DataInfo")
    if len(info) != DATAINFO.size:
        raise JwsError(f"DataInfo is {len(info)} bytes; only the {DATAINFO.size}-byte layout is supported.")
    fields = DATAINFO.unpack(info)
    flags, points = fields[:5], fields[5]
    first_x, last_x, step_x = fields[6:9]
    codes = fields[9:13]
    display = fields[13:17]
    if flags != SUPPORTED_DATAINFO_FLAGS:
        raise JwsError(f"Unsupported DataInfo layout {flags} (multi-channel or other variant).")
    if codes not in UNIT_CODES:
        raise JwsError(f"Unsupported DataInfo axis codes {[hex(c) for c in codes]}.")
    if not 1 < points <= MAX_POINTS:
        raise JwsError(f"Unsupported point count {points}.")
    if not all(math.isfinite(v) for v in (first_x, last_x, step_x)) or step_x == 0:
        raise JwsError("DataInfo X values are not finite or the interval is zero.")
    if not math.isclose((last_x - first_x) / (points - 1), step_x, rel_tol=1e-9):
        raise JwsError("DataInfo X interval disagrees with first X, last X and point count.")
    y_raw = cfb.read("Y-Data")
    if len(y_raw) != 4 * points:
        raise JwsError(f"Y-Data holds {len(y_raw)} bytes; expected {4 * points} for one float32 channel.")
    y = array("f")
    y.frombytes(y_raw)
    if sys.byteorder != "little":
        y.byteswap()
    x = [first_x + index * step_x for index in range(points)]

    warnings = []
    optional = parse_optional(cfb, warnings)
    units = UNIT_CODES[codes]
    if any(not math.isfinite(v) for v in y):
        warnings.append("Y-Data contains non-finite values; they are kept as stored.")
    steps = optional.get("Histories", {}).get("steps", [])
    if steps:
        warnings.append("The file records processing steps (see Histories): Y-Data is the processed spectrum.")
    params = {p["id"]: p["value"] for p in optional.get("MeasParam", {}).get("params", [])}
    for ident, value in ((21, first_x), (22, last_x)):
        if ident in params and not math.isclose(params[ident], value, abs_tol=abs(value) * 1e-6):
            warnings.append(f"MeasParam {ident} ({params[ident]}) disagrees with DataInfo ({value}).")
    warnings.append(
        "Y unit taken from the DataInfo code that the paired JASCO TXT export labels %T; "
        "this mapping was confirmed on one FT/IR-4700 file only."
    )
    metadata = {
        "source_file": path.name,
        "source_sha256": hashlib.sha256(raw).hexdigest(),
        "source_bytes": size,
        "format": "JASCO Spectra Manager JWS (OLE2 compound file)",
        "variant": "single channel, DataInfo v3, float32 Y-Data",
        "points": points,
        "x": {"quantity": units["x"][0], "unit": units["x"][1], "first": first_x,
              "last": last_x, "interval": step_x,
              "computation": "first + index * interval (float64); TXT export rounds a float32 axis"},
        "y": {"quantity": units["y"][0], "unit": units["y"][1], "storage": "float32 little-endian",
              "min": min(y), "max": max(y)},
        "datainfo": {"flags": list(flags), "axis_codes": [hex(c) for c in codes],
                     "display_range_x_y_x_y": list(display)},
        "cfb_streams": sorted(cfb.paths),
        **{key[0].lower() + key[1:]: value for key, value in optional.items()},
        "warnings": warnings,
        "point_order": "file order, no sorting or interpolation",
    }
    return metadata, x, y


def write_output(metadata, x, y, destination, force=False):
    """Write ``spectrum.csv`` and ``metadata.json`` to a new folder."""
    destination = Path(destination)
    if destination.exists():
        if not force:
            raise FileExistsError(f"{destination} exists; use --force to replace it.")
        if not destination.is_dir():
            raise FileExistsError(f"{destination} exists and is not a folder.")
        shutil.rmtree(destination)
    destination.mkdir(parents=True)
    x_name = f"{metadata['x']['quantity']}_{metadata['x']['unit']}"
    y_name = f"{metadata['y']['quantity']}_{metadata['y']['unit'].replace('%', 'percent_')}"
    with (destination / "spectrum.csv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow((x_name, y_name))
        writer.writerows((repr(a), repr(b)) for a, b in zip(x, y, strict=True))
    with (destination / "metadata.json").open("x", encoding="utf-8") as stream:
        json.dump(metadata, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("input", type=Path)
    parser.add_argument("--output", type=Path, help="New folder for spectrum.csv and metadata.json. Omit to inspect.")
    parser.add_argument("--force", action="store_true", help="Replace an existing output folder.")
    parser.add_argument("--max-bytes", type=int, default=DEFAULT_MAX_BYTES, help="Refuse larger input files.")
    sys.stdout.reconfigure(encoding="utf-8")  # JSON on stdout is UTF-8, whatever the console
    args = parser.parse_args()
    try:
        metadata, x, y = read_jws(args.input, args.max_bytes)
        if args.output is None:
            print(json.dumps(metadata, ensure_ascii=False, indent=2, allow_nan=False))
            return
        write_output(metadata, x, y, args.output, args.force)
        print(f"Extracted {metadata['points']} points to {args.output}")
        for warning in metadata["warnings"]:
            print(warning, file=sys.stderr)
    except (OSError, JwsError) as error:
        parser.exit(2, f"Cannot extract JWS: {error}\n")


if __name__ == "__main__":
    main()
