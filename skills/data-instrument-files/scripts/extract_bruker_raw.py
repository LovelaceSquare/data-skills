# SPDX-License-Identifier: MIT
"""Extract one-dimensional patterns from Bruker binary RAW files (RAW1.01 and RAW4.00).

Supported variants
------------------
* ``RAW1.01`` (DIFFRACplus): 712-byte file header, then one or more ranges, each with a
  304-byte range header, optional supplementary records and float32 counts.
* ``RAW4.00`` (DIFFRAC.SUITE): 61-byte file header, typed header records, one range with a
  160-byte range header, typed range records and float32 counts.

Basis of the reverse engineering
--------------------------------
Original work from the bytes of public sample files and their paired exports only:
``XRD_Before reaction.raw`` against its UXD export (every header key and every point),
``Eptachori.raw`` and ``RuO2.raw`` against the BRML measurements they were converted from,
and ``PPC17-12 2-0.5 Polytype.raw`` against its Sietronics CPI and Excel exports.  Fields whose
meaning could not be checked against an export are reported under ``unverified`` with their
raw value and are never used to build the data.  Other RAW versions, unknown record types,
scan types other than locked-coupled, value sizes other than four bytes and RAW4 files with
more than one range are rejected instead of guessed.

The 2theta axis is not stored per point: it is computed as ``start + index * step`` with
decimal arithmetic on the shortest decimal form of the stored doubles, as recorded in the
metadata.  Intensities are the stored float32 values, unchanged.
"""

import argparse
import csv
import hashlib
import json
import math
import struct
import sys
from decimal import Decimal, DecimalException
from pathlib import Path

SIZE_LIMIT = 64 * 1024 * 1024
RAW1_SIGNATURE = b"RAW1.01\0"
RAW4_SIGNATURE = b"RAW4.00\0"
RAW1_HEADER = 712
RAW1_RANGE_HEADER = 304
RAW4_HEADER = 61
RAW4_RANGE_HEADER = 160
RAW4_RECORD_SIZES = {30: 136, 50: 92, 110: 32, 610: 44}
RAW1_SUPPLEMENTARY_SIZES = {110: 40}
SCAN_NAME = "Locked Coupled"


def _double(value):
    """Return the shortest decimal form of a binary64 value.

    >>> _double(0.02)
    Decimal('0.02')
    """
    if not math.isfinite(value):
        raise ValueError(f"Non-finite number in header: {value!r}")
    return Decimal(repr(value))


def _single(value):
    """Return the shortest decimal form that round-trips a stored float32 value.

    >>> _single(struct.unpack("<f", struct.pack("<f", 0.592))[0])
    Decimal('0.592')
    >>> _single(1082.0)
    Decimal('1082')
    """
    if not math.isfinite(value):
        raise ValueError(f"Non-finite float32 value: {value!r}")
    if value.is_integer() and abs(value) < 2**53:
        return Decimal(int(value))
    for digits in range(1, 10):
        text = f"{value:.{digits}g}"
        if struct.unpack("<f", struct.pack("<f", float(text)))[0] == value:
            return Decimal(text)
    return Decimal(repr(value))


def _text(raw):
    """Decode a NUL-padded byte field (UTF-8 when valid, otherwise Latin-1).

    >>> _text(b"Cu\\0\\0")
    'Cu'
    """
    raw = raw.split(b"\0", 1)[0]
    try:
        return raw.decode("utf-8")
    except UnicodeDecodeError:
        return raw.decode("latin-1")


def _unpack(fmt, data, offset, what):
    size = struct.calcsize(fmt)
    if offset < 0 or offset + size > len(data):
        raise ValueError(f"Truncated file while reading {what} at byte {offset}")
    return struct.unpack_from(fmt, data, offset)


def _counts(data, offset, steps, what):
    if offset + 4 * steps > len(data):
        raise ValueError(f"Truncated file: {what} needs {4 * steps} bytes of counts "
                         f"at byte {offset}, only {len(data) - offset} left")
    values = struct.unpack_from(f"<{steps}f", data, offset)
    return [_single(value) for value in values]


def _axis(start, step, steps):
    return [start + step * index for index in range(steps)]


def _read_raw1(data):
    status, range_count = _unpack("<II", data, 8, "file header")
    if len(data) < RAW1_HEADER:
        raise ValueError("Truncated file: RAW1.01 header is 712 bytes")
    if range_count < 1:
        raise ValueError("RAW1.01 header declares no ranges")
    radius, divslit, sampleslit = struct.unpack_from("<3f", data, 0x234)
    detslit, antislit = struct.unpack_from("<2f", data, 0x248)
    average, alpha1, alpha2, beta, ratio = struct.unpack_from("<5d", data, 0x268)
    header = {
        "date_mm_dd_yy": _text(data[0x10:0x1A]),
        "time": _text(data[0x1A:0x24]),
        "user": _text(data[0x24:0x6C]),
        "site": _text(data[0x6C:0x146]),
        "sample": _text(data[0x146:0x182]),
        "goniometer_code": struct.unpack_from("<I", data, 0x224)[0],
        "stage_code": struct.unpack_from("<I", data, 0x228)[0],
        "sample_changer_code": struct.unpack_from("<I", data, 0x22C)[0],
        "attachments_code": struct.unpack_from("<I", data, 0x230)[0],
        "goniometer_radius_mm": str(_single(radius)),
        "fixed_divslit": str(_single(divslit)),
        "fixed_sampleslit": str(_single(sampleslit)),
        "fixed_detslit": str(_single(detslit)),
        "fixed_antislit": str(_single(antislit)),
        "anode": _text(data[0x260:0x264]),
        "wl1_angstrom": str(_double(alpha1)),
        "wl2_angstrom": str(_double(alpha2)),
        "wl3_angstrom": str(_double(beta)),
        "wl_ratio": str(_double(ratio)),
        "wl_unit": _text(data[0x290:0x294]),
    }
    unverified = {
        "file_status_u32_0x08": status,
        "average_wavelength_0x268": str(_double(average)),
        "text_0x182": _text(data[0x182:0x224]),
        "bytes_0x240_0x260": data[0x240:0x248].hex() + data[0x250:0x260].hex(),
        "bytes_0x294_0x2c8": data[0x294:0x2C8].hex(),
    }

    columns = {"range": [], "two_theta_deg": [], "intensity_counts": []}
    ranges = []
    position = RAW1_HEADER
    for number in range(1, range_count + 1):
        if position + RAW1_RANGE_HEADER > len(data):
            raise ValueError(f"Truncated file: range {number} header is missing")
        head = data[position:position + RAW1_RANGE_HEADER]
        length, steps = struct.unpack_from("<II", head, 0)
        if length != RAW1_RANGE_HEADER:
            raise ValueError(f"Range {number}: unsupported range header length {length}")
        if steps < 1:
            raise ValueError(f"Range {number}: no steps")
        mode_code = struct.unpack_from("<I", head, 0xA8)[0]
        if mode_code != 1:
            raise ValueError(f"Range {number}: unverified scan code {mode_code} at 0xA8 "
                             "(only 1, a coupled 2theta scan in the samples, is supported)")
        value_size, supplementary = struct.unpack_from("<II", head, 0xFC)
        if value_size != 4:
            raise ValueError(f"Range {number}: unsupported value size {value_size}")
        theta, two_theta, khi, phi, x, y, z = struct.unpack_from("<7d", head, 0x08)
        step = _double(struct.unpack_from("<d", head, 0xB0)[0])
        start = _double(two_theta)
        hv, gain, lld, uld = struct.unpack_from("<4f", head, 0x64)
        steptime = struct.unpack_from("<f", head, 0xC0)[0]
        time_started = struct.unpack_from("<f", head, 0xCC)[0]
        kv, ma = struct.unpack_from("<II", head, 0xE0)
        range_wl = struct.unpack_from("<d", head, 0xF0)[0]
        records = []
        cursor = position + RAW1_RANGE_HEADER
        end = cursor + supplementary
        if end > len(data):
            raise ValueError(f"Truncated file: range {number} supplementary records")
        while cursor < end:
            kind, size = _unpack("<II", data, cursor, "supplementary record")
            if kind not in RAW1_SUPPLEMENTARY_SIZES:
                raise ValueError(f"Range {number}: unknown supplementary record type {kind}")
            if size != RAW1_SUPPLEMENTARY_SIZES[kind] or cursor + size > end:
                raise ValueError(f"Range {number}: record type {kind} has length {size}")
            records.append({"type": kind, "length": size,
                            "body_hex": data[cursor + 8:cursor + size].hex()})
            cursor += size
        intensity = _counts(data, end, steps, f"range {number}")
        position = end + 4 * steps
        columns["range"] += [number] * steps
        columns["two_theta_deg"] += _axis(start, step, steps)
        columns["intensity_counts"] += intensity
        ranges.append({
            "range": number,
            "points": steps,
            "start_two_theta_deg": str(start),
            "step_deg": str(step),
            "header": {
                "theta_deg": str(_double(theta)), "two_theta_deg": str(start),
                "khi_deg": str(_double(khi)), "phi_deg": str(_double(phi)),
                "x": str(_double(x)), "y": str(_double(y)), "z": str(_double(z)),
                "detector_code": struct.unpack_from("<I", head, 0x60)[0],
                "hv": str(_single(hv)), "gain": str(_single(gain)),
                "lld": str(_single(lld)), "uld": str(_single(uld)),
                "detector_slit": _text(head[0x88:0x90]),
                "stepsize_deg": str(step), "steptime_s": str(_single(steptime)),
                "time_started_s": str(_single(time_started)),
                "kv": kv, "ma": ma, "range_wl_angstrom": str(_double(range_wl)),
            },
            "supplementary_records": records,
            "unverified": {
                "double_0x40": str(_double(struct.unpack_from("<d", head, 0x40)[0])),
                "scan_code_0xa8": mode_code,
                "float_0xc4_0xc8": [str(_single(v)) for v in struct.unpack_from("<2f", head, 0xC4)],
                "temperature_k_guess_0xd4": str(_single(struct.unpack_from("<f", head, 0xD4)[0])),
                "float_0xd8_0xdc": [str(_single(v)) for v in struct.unpack_from("<2f", head, 0xD8)],
            },
        })
    if position != len(data):
        raise ValueError(f"{len(data) - position} unexpected bytes after the last declared "
                         f"range ({range_count} ranges)")
    if range_count == 1:
        del columns["range"]
    first = ranges[0]["header"]
    metadata = {
        "format": "Bruker RAW",
        "version": "RAW1.01",
        "ranges": ranges,
        "conditions": {
            "anode": header["anode"],
            "wavelengths_angstrom": {"alpha1": header["wl1_angstrom"],
                                     "alpha2": header["wl2_angstrom"],
                                     "beta": header["wl3_angstrom"],
                                     "alpha2_alpha1_ratio": header["wl_ratio"]},
            "kv": first["kv"], "ma": first["ma"],
            "steptime_s": first["steptime_s"],
        },
        "header": header,
        "unverified": unverified,
    }
    return metadata, columns


def _raw4_records(data, start, end, where):
    records = []
    cursor = start
    if end > len(data):
        raise ValueError(f"Truncated file: {where} records end at byte {end}")
    while cursor < end:
        kind, size = _unpack("<II", data, cursor, f"{where} record")
        if size < 8 or cursor + size > end:
            raise ValueError(f"{where}: record type {kind} has invalid length {size}")
        body = data[cursor + 8:cursor + size]
        if kind == 10:
            if size < 36 or struct.unpack_from("<I", body, 0)[0] != 0:
                raise ValueError(f"{where}: malformed text record")
            records.append({"type": 10, "key": _text(body[4:28]),
                            "value": _text(body[28:])})
        elif kind in RAW4_RECORD_SIZES:
            if size != RAW4_RECORD_SIZES[kind]:
                raise ValueError(f"{where}: record type {kind} has length {size}, "
                                 f"expected {RAW4_RECORD_SIZES[kind]}")
            records.append({"type": kind, "body": body})
        else:
            raise ValueError(f"{where}: unknown record type {kind} at byte {cursor}")
        cursor += size
    return records


def _read_raw4(data):
    if len(data) < RAW4_HEADER:
        raise ValueError("Truncated file: RAW4.00 header is 61 bytes")
    extra = struct.unpack_from("<I", data, 0x38)[0]
    header_records = _raw4_records(data, RAW4_HEADER, RAW4_HEADER + extra, "file header")
    texts = {}
    tube = None
    for record in header_records:
        if record["type"] == 10:
            if record["key"] in texts:
                raise ValueError(f"Duplicate header key {record['key']!r}")
            texts[record["key"]] = record["value"]
        elif record["type"] == 30:
            if tube is not None:
                raise ValueError("More than one tube record (type 30)")
            body = record["body"]
            average, alpha1, alpha2, beta, ratio = struct.unpack_from("<5d", body, 0x40)
            tube = {"anode": _text(body[0x6C:0x70]),
                    "wavelength_unit": _text(body[0x70:0x74]),
                    "wavelengths_angstrom": {
                        "average": str(_double(average)), "alpha1": str(_double(alpha1)),
                        "alpha2": str(_double(alpha2)), "beta": str(_double(beta)),
                        "alpha2_alpha1_ratio": str(_double(ratio))},
                    "unverified_bytes_hex": body[:0x40].hex() + body[0x74:].hex()}
        else:
            raise ValueError(f"Record type {record['type']} is not expected in the file header")
    if tube is None:
        raise ValueError("Missing tube record (type 30)")

    position = RAW4_HEADER + extra
    if position + RAW4_RANGE_HEADER > len(data):
        raise ValueError("Truncated file: the range header is missing")
    head = data[position:position + RAW4_RANGE_HEADER]
    marker, steps, steps_again, drive_count = struct.unpack_from("<4I", head, 0)
    steps_third = struct.unpack_from("<I", head, 0x58)[0]
    if marker not in (0, RAW4_RANGE_HEADER):
        raise ValueError(f"Unexpected range header marker {marker}")
    if steps < 1 or steps != steps_again or steps != steps_third:
        raise ValueError(f"Inconsistent step counts {steps}, {steps_again}, {steps_third}")
    scan_name = _text(head[0x20:0x38])
    if scan_name != SCAN_NAME:
        raise ValueError(f"Unsupported scan type {scan_name!r} (only {SCAN_NAME!r} is verified)")
    value_size, range_extra = struct.unpack_from("<II", head, 0x88)
    if value_size != 4:
        raise ValueError(f"Unsupported value size {value_size}")
    start = _double(struct.unpack_from("<d", head, 0x48)[0])
    step = _double(struct.unpack_from("<d", head, 0x50)[0])
    time_per_step, unknown_60, kv, ma = struct.unpack_from("<4f", head, 0x5C)
    wavelength = struct.unpack_from("<d", head, 0x70)[0]
    cursor = position + RAW4_RANGE_HEADER
    range_records = _raw4_records(data, cursor, cursor + range_extra, "range")
    drives, range_texts, opaque = [], {}, []
    for record in range_records:
        if record["type"] == 50:
            body = record["body"]
            drives.append({"id": struct.unpack_from("<I", body, 0)[0],
                           "name": _text(body[4:44]),
                           "start": str(_double(struct.unpack_from("<d", body, 48)[0])),
                           "unverified_flag": struct.unpack_from("<I", body, 44)[0]})
        elif record["type"] == 10:
            range_texts[record["key"]] = record["value"]
        elif record["type"] in (110, 610):
            opaque.append({"type": record["type"], "body_hex": record["body"].hex()})
        else:
            raise ValueError(f"Record type {record['type']} is not expected in a range")
    if len(drives) != drive_count:
        raise ValueError(f"Range header declares {drive_count} drives, found {len(drives)}")
    two_theta = [drive for drive in drives if drive["name"] == "2Theta"]
    if len(two_theta) != 1 or Decimal(two_theta[0]["start"]) != start:
        raise ValueError("The 2Theta drive record does not match the range start")
    data_start = cursor + range_extra
    intensity = _counts(data, data_start, steps, "the range")
    end = data_start + 4 * steps
    if end != len(data):
        raise ValueError(f"{len(data) - end} bytes after the first range: multi-range RAW4 "
                         "files are not supported (no sample to verify them)")
    columns = {"two_theta_deg": _axis(start, step, steps), "intensity_counts": intensity}
    file_floats = struct.unpack_from("<2f", data, 0x30)
    metadata = {
        "format": "Bruker RAW",
        "version": "RAW4.00",
        "ranges": [{
            "range": 1, "points": steps, "scan": scan_name,
            "start_two_theta_deg": str(start), "step_deg": str(step),
            "drives": drives, "text_records": range_texts, "opaque_records": opaque,
            "unverified": {"marker_0x00": marker,
                           "float_0x60": str(_single(unknown_60)),
                           "bytes_0x10_0x20": head[0x10:0x20].hex(),
                           "bytes_0x38_0x48": head[0x38:0x48].hex(),
                           "bytes_0x78_0x88": head[0x78:0x88].hex()},
        }],
        "conditions": {
            "anode": tube["anode"],
            "wavelengths_angstrom": tube["wavelengths_angstrom"],
            "range_wavelength_angstrom": str(_double(wavelength)),
            "kv": str(_single(kv)), "ma": str(_single(ma)),
            "time_per_step_effective_s": str(_single(time_per_step)),
        },
        "header": {
            "date_mm_dd_yyyy": _text(data[0x0C:0x18]),
            "time": _text(data[0x18:0x24]),
            "text_records": texts,
            "tube_wavelength_unit": tube["wavelength_unit"],
        },
        "unverified": {
            "bytes_0x08_0x0c": data[0x08:0x0C].hex(),
            "u32_0x24_0x30": list(struct.unpack_from("<3I", data, 0x24)),
            "float_0x30_0x38": [str(_single(value)) for value in file_floats],
            "tube_record_other_bytes_hex": tube["unverified_bytes_hex"],
        },
    }
    return metadata, columns


def read_raw(source):
    """Read a Bruker RAW1.01 or RAW4.00 file.

    Parameters
    ----------
    source : str or Path
        Path to the ``.raw`` file.

    Returns
    -------
    tuple of (dict, dict)
        Metadata and the CSV columns (``two_theta_deg``, ``intensity_counts`` and, for
        several ranges, ``range``) as lists of ``Decimal``/``int`` in file order.

    Raises
    ------
    ValueError
        For other RAW versions, unknown records, inconsistent sizes or truncated files.
    """
    with Path(source).open("rb") as stream:
        data = stream.read(SIZE_LIMIT + 1)
    if len(data) > SIZE_LIMIT:
        raise ValueError(f"File exceeds the {SIZE_LIMIT}-byte limit for this reader (--max-bytes)")
    signature = data[:8]
    if signature == RAW1_SIGNATURE:
        metadata, columns = _read_raw1(data)
    elif signature == RAW4_SIGNATURE:
        metadata, columns = _read_raw4(data)
    elif data.startswith(b"RAW"):
        label = data[:8].split(b"\0", 1)[0].decode("latin-1", "replace")
        raise ValueError(f"Unsupported Bruker RAW version {label!r} "
                         "(only RAW1.01 and RAW4.00 are supported)")
    else:
        raise ValueError("Not a Bruker RAW file (missing RAW1.01/RAW4.00 signature)")
    points = len(columns["intensity_counts"])
    result = {
        "source_file": Path(source).name,
        "source_sha256": hashlib.sha256(data).hexdigest(),
        **metadata,
        "points": points,
        "axes": {"two_theta_deg": {"unit": "deg", "encoding": "computed",
                                   "formula": "start + index * step per range, decimal "
                                              "arithmetic on the stored binary64 values"}},
        "signal": {"column": "intensity_counts", "unit": "counts",
                   "meaning": "Stored float32 intensity per step, unchanged"},
    }
    if "range" in columns:
        result["axes"]["range"] = {"unit": "1", "meaning": "1-based range number"}
    return result, columns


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
        metadata, columns = read_raw(args.source)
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
