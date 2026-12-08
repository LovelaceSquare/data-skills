# SPDX-License-Identifier: MIT
"""Extract the one-dimensional scan stored in a Rigaku SmartLab Studio binary RAW file.

Supported variant
-----------------
Only the layout seen in every public sample: the file starts with the 16 bytes
``46 49 00 00 d8 00 00 00 0c 00 00 00 d0 07 01 00`` ("FI", then 216, 12 and 67536 as
little-endian uint32), has a 3154-byte header, then a uint32 point count N at offset 3154 and
N little-endian float32 intensities from offset 3158.  The file must end exactly there.
Any other first 16 bytes, a different size or a non-finite value is rejected.

What is decoded (offsets in bytes, little-endian)
-------------------------------------------------
Checked against the paired ``.rasx`` files of the same scans (BC, mos2cqd):

* 36 uint32: scan start time, seconds since 1970-01-01 UTC (equals ``StartTime``).
* 84, 104 (NUL-terminated text): operator and sample name.
* 228, 1132 (text): goniometer and detector unit names.
* 1212, 1220, 1228 float64: wavelengths K-alpha1, K-alpha2, K-beta in angstrom.
* 1236 uint16, 1238 (text): target atomic number and target name.
* 2950, 2952 uint16: tube voltage (kV) and current (mA).
* 2958, 2962, 2966, 2970 float32: speed (deg/min), start, stop and step (deg).

The file stores no angle values and no axis name.  The angle column is computed as
``start + index * step`` with the float32 start and step written as their shortest decimal
form, and the metadata says so.  The scan-axis name and the intensity unit (counts) are not
stored either; they are taken from the paired ``.rasx`` samples and declared as assumptions.
Other text found in the header is kept with its offset under ``other_header_text`` and the
whole header is kept as hexadecimal, because its meaning was not confirmed.

Basis of the reverse engineering
--------------------------------
Original work from the bytes of five public samples, comparing two of them with the
``.rasx`` (``Profile0.txt`` and ``MesurementConditions0.xml``) and ``.txt`` exports of the
same measurement.  No third-party reader code or online documentation was used.
"""

import argparse
import csv
import datetime
import hashlib
import json
import math
import struct
import sys
from decimal import Decimal
from pathlib import Path

SIZE_LIMIT = 64 * 1024 * 1024
SIGNATURE = bytes.fromhex("46490000d80000000c000000d0070100")
HEADER_SIZE = 3154
DATA_OFFSET = HEADER_SIZE + 4
TEXT_FIELDS = {
    "operator": (84, 20),
    "sample_name": (104, 20),
    "goniometer": (228, 80),
    "detector": (1132, 76),
    "target_name": (1238, 8),
}


def shortest_float32(value):
    """Return the shortest decimal that reads back as the same float32.

    >>> shortest_float32(struct.unpack("<f", struct.pack("<f", 0.01))[0])
    Decimal('0.01')
    >>> shortest_float32(80.0)
    Decimal('80')
    """
    if not math.isfinite(value):
        raise ValueError(f"Non-finite float32 value {value!r}")
    for digits in range(1, 10):
        text = f"{value:.{digits}g}"
        if struct.unpack("<f", struct.pack("<f", float(text)))[0] == value:
            return Decimal(format(Decimal(text), "f"))
    return Decimal(format(Decimal(repr(value)), "f"))


def _text(header, offset, length):
    raw = header[offset:offset + length].split(b"\0", 1)[0]
    try:
        return raw.decode("ascii")
    except UnicodeDecodeError:
        return "hex:" + raw.hex()


def _other_text(header):
    """Printable ASCII runs of 3+ bytes that start a NUL-padded slot, outside known fields."""
    known = {offset for offset, _ in TEXT_FIELDS.values()}
    found = {}
    start = None
    for index in range(40, len(header) + 1):
        byte = header[index] if index < len(header) else 0
        if 0x20 <= byte < 0x7F:
            if start is None:
                start = index
            continue
        if (start is not None and byte == 0 and index - start >= 3 and header[start - 1] == 0
                and start not in known):
            found[str(start)] = header[start:index].decode("ascii")
        start = None
    return found


def read_raw(source):
    """Read a Rigaku SmartLab Studio binary RAW file.

    Parameters
    ----------
    source : str or pathlib.Path
        Path to the ``.raw`` file.

    Returns
    -------
    tuple of (dict, dict)
        Metadata and columns ``two_theta_deg`` (computed) and ``intensity_counts`` (stored),
        each a list of ``Decimal``.

    Raises
    ------
    ValueError
        If the file is too large, is not this RAW variant or is truncated.

    Examples
    --------
    >>> import tempfile, os
    >>> body = bytearray(HEADER_SIZE); body[:16] = SIGNATURE
    >>> struct.pack_into("<4f", body, 2958, 1.0, 10.0, 10.02, 0.01)
    >>> body += struct.pack("<I3f", 3, 5.0, 6.5, 7.0)
    >>> with tempfile.TemporaryDirectory() as folder:
    ...     path = os.path.join(folder, "x.raw")
    ...     with open(path, "wb") as stream:
    ...         _ = stream.write(body)
    ...     metadata, columns = read_raw(path)
    >>> columns["two_theta_deg"], columns["intensity_counts"]
    ([Decimal('10.00'), Decimal('10.01'), Decimal('10.02')], [Decimal('5'), Decimal('6.5'), Decimal('7')])
    """
    path = Path(source)
    size = path.stat().st_size
    if size > SIZE_LIMIT:
        raise ValueError(f"{path.name} is {size} bytes, above the {SIZE_LIMIT}-byte limit")
    data = path.read_bytes()
    if data[:2] != b"FI":
        raise ValueError(f"{path.name} is not a Rigaku binary RAW file (no 'FI' signature)")
    if data[:16] != SIGNATURE:
        raise ValueError(f"Unsupported Rigaku RAW variant: first 16 bytes {data[:16].hex()}")
    if len(data) < DATA_OFFSET:
        raise ValueError(f"{path.name} is truncated: {len(data)} bytes, header needs {DATA_OFFSET}")
    count = struct.unpack_from("<I", data, HEADER_SIZE)[0]
    expected = DATA_OFFSET + 4 * count
    if len(data) != expected:
        raise ValueError(
            f"{path.name} has {len(data)} bytes but {count} points need exactly {expected}"
            + (" (file truncated)" if len(data) < expected else " (unexpected trailing bytes)")
        )
    if count == 0:
        raise ValueError(f"{path.name} holds no points")
    header = data[:HEADER_SIZE]
    speed, start, stop, step = struct.unpack_from("<4f", header, 2958)
    start_d, stop_d, step_d = (shortest_float32(value) for value in (start, stop, step))
    if step_d == 0:
        raise ValueError("Step is zero; cannot compute the angle axis")
    values = struct.unpack_from(f"<{count}f", data, DATA_OFFSET)
    intensity = [shortest_float32(value) for value in values]
    angle = [start_d + index * step_d for index in range(count)]
    wavelengths = struct.unpack_from("<3d", header, 1212)
    if not all(math.isfinite(value) for value in wavelengths):
        raise ValueError("Non-finite wavelength in header")
    start_time = struct.unpack_from("<I", header, 36)[0]
    texts = {name: _text(header, offset, length) for name, (offset, length) in TEXT_FIELDS.items()}
    metadata = {
        "source_file": path.name,
        "source_sha256": hashlib.sha256(data).hexdigest(),
        "format": "Rigaku SmartLab Studio binary RAW",
        "variant": "FI header 3154 bytes, float32 intensities",
        "points": count,
        "axes": {
            "two_theta_deg": {
                "unit": "deg",
                "stored": False,
                "computed_as": "start + index * step (float32 header values, shortest decimal form)",
                "axis_name_assumed": "TwoThetaTheta (not stored in the file; as in the paired .rasx samples)",
            },
        },
        "signal": {
            "name": "intensity_counts",
            "unit": "counts",
            "stored_as": "float32",
            "unit_assumed": "counts per step, as Profile0.txt of the paired .rasx samples (not stored)",
        },
        "conditions": {
            "start_time_utc": datetime.datetime.fromtimestamp(start_time, datetime.UTC)
            .isoformat()
            .replace("+00:00", "Z"),
            **{name: value for name, value in texts.items() if name != "target_name"},
            "target_name": texts["target_name"],
            "target_atomic_number": struct.unpack_from("<H", header, 1236)[0],
            "wavelength_kalpha1_angstrom": round(wavelengths[0], 7),
            "wavelength_kalpha2_angstrom": round(wavelengths[1], 7),
            "wavelength_kbeta_angstrom": round(wavelengths[2], 7),
            "voltage_kV": struct.unpack_from("<H", header, 2950)[0],
            "current_mA": struct.unpack_from("<H", header, 2952)[0],
            "scan_speed_deg_per_min": str(shortest_float32(speed)),
            "scan_start_deg": str(start_d),
            "scan_stop_deg": str(stop_d),
            "scan_step_deg": str(step_d),
        },
        "consistency": {
            "points_from_start_stop_step": round((stop_d - start_d) / step_d) + 1,
            "last_computed_angle_deg": str(angle[-1]),
        },
        "other_header_text": _other_text(header),
        "header_hex": header.hex(),
    }
    return metadata, {"two_theta_deg": angle, "intensity_counts": intensity}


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
    except (ValueError, OSError, struct.error) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
