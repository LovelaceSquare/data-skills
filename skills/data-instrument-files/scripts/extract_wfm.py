# SPDX-License-Identifier: MIT
"""Export one supported Tektronix WFM#003 oscilloscope file to CSV and JSON.

Supported subset (verified on one DPO7254C file, see REPORT.md, section WFM): little
endian, version ``:WFM#003``, one analog channel stored as signed 8-bit
codes, one explicit (vertical) and one implicit (horizontal) dimension, and
any number of FastFrame frames that share an identical curve layout.
Everything else is refused instead of guessed.

Layout used (byte offsets from the start of the file, little endian)::

    0    u16  byte-order mark, 0x0F0F
    2    8s   version string ':WFM#003'
    10   u8   digits in the "bytes remaining" count
    11   i32  bytes remaining after offset 15 (= file size - 15)
    15   u8   bytes per point
    16   u32  curve buffer offset
    72   u32  FastFrame frames minus one
    76   u16  size of the waveform header (760)
    78   waveform header (760 bytes): counters, explicit dim 1 at 0xA8
         and dim 2 (160 bytes each), implicit dim 1 at 0x1E8 and dim 2
         (136 bytes each), 24 bytes of time-base words, update spec of
         frame 0 (24 bytes), curve object of frame 0 (30 bytes)
    838  update specs of frames 1..N (24 bytes each), then curve objects of
         frames 1..N (30 bytes each); the curve buffer follows
"""

import argparse
import csv
import hashlib
import json
import math
import os
import re
import struct
import sys
from datetime import UTC, datetime
from pathlib import Path

SIZE_LIMIT = 256 * 1024 * 1024
BOM_LE = b"\x0f\x0f"
BOM_BE = b"\xf0\xf0"
VERSION = b":WFM#003"
STATIC_SIZE = 78
HEADER_SIZE = 760
UPDATE_SIZE = 24
CURVE_SIZE = 30
FORMAT_INT8 = 7
FORMAT_NAMES = {0: "int16", 1: "int32", 2: "uint32", 3: "uint64", 4: "float32",
                5: "float64", 6: "uint8", 7: "int8"}
MAX_FRAMES = 1_000_000

EXP1 = 0xA8        # explicit (vertical) dimension 1
EXP2 = EXP1 + 160
IMP1 = EXP2 + 160  # implicit (horizontal) dimension 1 = 0x1E8
IMP2 = IMP1 + 136
TIMEBASE = IMP2 + 136
UPDATE0 = TIMEBASE + 24
CURVE0 = UPDATE0 + UPDATE_SIZE
HEADER_END = STATIC_SIZE + HEADER_SIZE  # 838: first extra update spec


def _unpack(fmt, data, offset):
    return struct.unpack_from("<" + fmt, data, offset)


def _text(raw):
    """Decode a NUL-padded printable ASCII field.

    >>> _text(b"V\\x00\\x00\\x00")
    'V'
    """
    try:
        value = raw.split(b"\0", 1)[0].decode("ascii")
    except UnicodeDecodeError as exc:
        raise ValueError("non-ASCII text field in header") from exc
    if not value.isprintable():
        raise ValueError("text field contains control characters")
    return value


def decode_int8(chunk):
    """Convert bytes to signed 8-bit ADC codes.

    >>> decode_int8(b"\\xb5\\x5b\\x00\\x7f\\x80")
    [-75, 91, 0, 127, -128]
    """
    return [value - 256 if value > 127 else value for value in chunk]


def scale_codes(codes, scale, offset):
    """Return ``code * scale + offset`` for each raw ADC code.

    >>> scale_codes([0, 2], 0.5, 1.0)
    [1.0, 2.0]
    """
    return [code * scale + offset for code in codes]


def _explicit(data, base):
    scale, offset, size = _unpack("ddI", data, base)
    return {
        "scale": scale, "offset": offset, "size": size,
        "units": _text(data[base + 20:base + 40]),
        "format": _unpack("i", data, base + 72)[0],
        "storage_type": _unpack("i", data, base + 76)[0],
        "user_scale": _unpack("d", data, base + 100)[0],
        "user_units": _text(data[base + 108:base + 128]),
    }


def _implicit(data, base):
    scale, offset, size = _unpack("ddI", data, base)
    return {
        "scale": scale, "offset": offset, "size": size,
        "units": _text(data[base + 20:base + 40]),
        "extent_min": _unpack("d", data, base + 40)[0],
        "extent_max": _unpack("d", data, base + 48)[0],
        "resolution": _unpack("d", data, base + 56)[0],
        "user_scale": _unpack("d", data, base + 76)[0],
        "user_units": _text(data[base + 84:base + 104]),
        "href_percent": _unpack("d", data, base + 120)[0],
    }


def parse_header(data):
    """Parse and validate the headers of a WFM#003 file held in memory.

    Raises ``ValueError`` for anything outside the supported subset.

    >>> parse_header(b"")
    Traceback (most recent call last):
    ...
    ValueError: file shorter than the 78-byte static header
    >>> parse_header(b"\\xf0\\xf0" + bytes(80))
    Traceback (most recent call last):
    ...
    ValueError: big-endian WFM (0xF0F0) cannot be verified; refused
    """
    size = len(data)
    if size < STATIC_SIZE:
        raise ValueError(f"file shorter than the {STATIC_SIZE}-byte static header")
    if data[:2] == BOM_BE:
        raise ValueError("big-endian WFM (0xF0F0) cannot be verified; refused")
    if data[:2] != BOM_LE:
        raise ValueError(f"not a Tektronix WFM file: byte-order mark {data[:2].hex()}")
    if data[2:10] != VERSION:
        raise ValueError(f"unsupported WFM version {data[2:10]!r}; only {VERSION.decode()}")
    digits = data[10]
    remaining = _unpack("i", data, 11)[0]
    if remaining != size - 15 or digits != len(str(remaining)):
        raise ValueError(
            f"size fields disagree with the file (remaining={remaining}, digits={digits}, "
            f"file size={size}): truncated or corrupted")
    bytes_per_point = data[15]
    curve_offset = _unpack("I", data, 16)[0]
    frames = _unpack("I", data, 72)[0] + 1
    if _unpack("H", data, 76)[0] != HEADER_SIZE:
        raise ValueError("unsupported waveform header size")
    if not 1 <= frames <= MAX_FRAMES:
        raise ValueError(f"implausible frame count {frames}")
    expected_curve = HEADER_END + (frames - 1) * (UPDATE_SIZE + CURVE_SIZE)
    if curve_offset != expected_curve or curve_offset > size:
        raise ValueError(
            f"curve buffer offset {curve_offset} does not match the header layout "
            f"(expected {expected_curve} for {frames} frames)")
    if HEADER_END > size:
        raise ValueError("file ends inside the waveform header")

    set_type = _unpack("i", data, STATIC_SIZE)[0]
    update_count, imp_count, exp_count = _unpack("III", data, 0x6E)
    curve_count = _unpack("I", data, 0x8E)[0]
    acquired = _unpack("I", data, 0x96)[0]
    if (update_count, imp_count, exp_count, curve_count, acquired) != (frames, 1, 1, 1, frames):
        raise ValueError("frame/dimension counts in the header are inconsistent or unsupported")

    vertical = _explicit(data, EXP1)
    horizontal = _implicit(data, IMP1)
    if vertical["format"] != FORMAT_INT8 or bytes_per_point != 1:
        name = FORMAT_NAMES.get(vertical["format"], "unknown")
        raise ValueError(
            f"unsupported sample type: format {vertical['format']} ({name}), "
            f"{bytes_per_point} byte(s) per point; only signed 8-bit is supported")
    if vertical["storage_type"] != 0:
        raise ValueError("unsupported vertical storage type")
    if _unpack("I", data, EXP2 + 16)[0] or _unpack("I", data, IMP2 + 16)[0]:
        raise ValueError("second dimension in use (XY/mixed waveform): unsupported")
    if horizontal["units"] != "s":
        raise ValueError(f"horizontal unit {horizontal['units']!r} is not 's'")
    if not vertical["units"]:
        raise ValueError("empty vertical unit string")
    if not all(math.isfinite(value) for value in (
            vertical["scale"], vertical["offset"], horizontal["scale"], horizontal["offset"])):
        raise ValueError("non-finite dimension scale or offset")
    if horizontal["scale"] <= 0:
        raise ValueError("sample interval must be positive")

    layouts, updates = set(), []
    extra_curves = HEADER_END + (frames - 1) * UPDATE_SIZE
    for frame in range(frames):
        cbase = CURVE0 if frame == 0 else extra_curves + (frame - 1) * CURVE_SIZE
        ubase = UPDATE0 if frame == 0 else HEADER_END + (frame - 1) * UPDATE_SIZE
        _flags, _kind, _check, *offsets = _unpack("IIhIIIII", data, cbase)
        layouts.add(tuple(offsets))
        point_offset, trigger, fraction, seconds = _unpack("Iddi", data, ubase)
        if not (math.isfinite(trigger) and math.isfinite(fraction)):
            raise ValueError(f"non-finite trigger time in frame {frame}")
        updates.append({"real_point_offset": point_offset, "trigger_sample_fraction": trigger,
                        "fractional_seconds": fraction, "gmt_seconds": seconds})
    if len(layouts) != 1:
        raise ValueError("frames have different curve layouts: unsupported")
    pre, start, post, stop, end = layouts.pop()
    if pre != 0 or not start <= post <= stop <= end or start == post:
        raise ValueError("curve offsets are inconsistent (precharge/data/postcharge/end)")
    if horizontal["size"] != end:
        raise ValueError(f"horizontal size {horizontal['size']} differs from frame size {end}")
    needed = curve_offset + frames * end
    if needed > size:
        raise ValueError(f"truncated curve buffer: need {needed} bytes, file has {size}")
    return {
        "bytes_per_point": bytes_per_point, "curve_offset": curve_offset, "frames": frames,
        "set_type": set_type, "vertical": vertical, "horizontal": horizontal,
        "data_start": start, "frame_size": end, "record_length": post - start,
        "precharge_points": start - pre, "postcharge_points": stop - post,
        "trailing_bytes": size - needed, "updates": updates,
        "timebase_words": list(_unpack("6i", data, TIMEBASE)),
        "zoom": {"horizontal_scale": _unpack("i", data, 20)[0],
                 "horizontal_position": _unpack("f", data, 24)[0],
                 "vertical_scale": _unpack("f", data, 28)[0],
                 "vertical_position": _unpack("d", data, 32)[0]},
        "label": _text(data[40:72]),
    }


def frame_codes(data, info, frame):
    """Return the user-visible signed 8-bit codes of one frame."""
    base = info["curve_offset"] + frame * info["frame_size"] + info["data_start"]
    return decode_int8(data[base:base + info["record_length"]])


def read_wfm(source, limit=SIZE_LIMIT):
    """Read a file and return ``(bytes, header info)`` after validation."""
    with Path(source).open("rb") as handle:
        data = handle.read(limit + 1)
    if len(data) > limit:
        raise ValueError(f"file exceeds the {limit} byte limit")
    return data, parse_header(data)


def build_metadata(source, data, info, frames):
    vert, hor = info["vertical"], info["horizontal"]
    first = info["updates"][0]
    stamp = datetime.fromtimestamp(first["gmt_seconds"], UTC).isoformat()
    return {
        "source_file": Path(source).name,
        "source_sha256": hashlib.sha256(data).hexdigest(),
        "source_size_bytes": len(data),
        "format": "Tektronix WFM#003 (little endian)",
        "bytes_per_point": info["bytes_per_point"],
        "sample_type": "int8 (signed)",
        "curve_buffer_offset": info["curve_offset"],
        "frames_in_file": info["frames"],
        "frames_exported": frames,
        "record_length_per_frame": info["record_length"],
        "precharge_points_not_exported": info["precharge_points"],
        "postcharge_points_not_exported": info["postcharge_points"],
        "frame_stride_bytes": info["frame_size"],
        "trailing_bytes_after_last_frame": info["trailing_bytes"],
        "vertical": {
            "unit": vert["units"], "scale_per_code": vert["scale"], "offset": vert["offset"],
            "formula": "value = raw_code * scale_per_code + offset",
            "user_scale_per_division": vert["user_scale"],
        },
        "horizontal": {
            "unit": "s", "sample_interval_s": hor["scale"],
            "sample_rate_hz": 1.0 / hor["scale"], "t0_s": hor["offset"],
            "formula": "time_s = t0_s + index * sample_interval_s (index 0 = first user sample)",
            "record_span_s": hor["scale"] * info["record_length"],
            "trigger_position_percent": hor["href_percent"],
            "user_scale_per_division": hor["user_scale"],
        },
        "first_frame_timestamp_utc": stamp,
        "first_frame_fractional_seconds": first["fractional_seconds"],
        "frame_triggers": [{"frame": number, **item} for number, item in enumerate(info["updates"])],
        "zoom_fields_raw": info["zoom"],
        "label": info["label"],
        "timebase_words_raw_unverified": info["timebase_words"],
        "columns": {
            "frame": "FastFrame number, 0-based",
            "index": "sample index within the user record",
            "time_s": "seconds relative to the trigger point (see horizontal.formula)",
            "raw_code": "signed 8-bit ADC code as stored",
            "value_<unit>": "scaled value in the file's vertical unit (see vertical.formula)",
        },
    }


def _unit_column(unit):
    safe = re.sub(r"[^A-Za-z0-9]+", "_", unit).strip("_")
    return "value_" + (safe or "unit")


def extract(source, output, force=False, frame=None, limit=SIZE_LIMIT):
    """Write ``waveform.csv`` and ``metadata.json`` into ``output``."""
    data, info = read_wfm(source, limit)
    count = info["frames"]
    if frame is not None and not 0 <= frame < count:
        raise ValueError(f"frame {frame} out of range 0..{count - 1}")
    selected = list(range(count)) if frame is None else [frame]
    output = Path(output)
    if output.exists() and not output.is_dir():
        raise ValueError(f"{output} exists and is not a directory")
    if output.exists() and any(output.iterdir()) and not force:
        raise ValueError(f"{output} already exists and is not empty; use --force to overwrite")
    csv_path, json_path = output / "waveform.csv", output / "metadata.json"
    output.mkdir(parents=True, exist_ok=True)

    vert, hor = info["vertical"], info["horizontal"]
    metadata = build_metadata(source, data, info, f"{selected[0]}-{selected[-1]}")
    metadata["csv_columns"] = ["frame", "index", "time_s", "raw_code", _unit_column(vert["units"])]
    temp_csv, temp_json = output / "waveform.csv.tmp", output / "metadata.json.tmp"
    try:
        with temp_csv.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(metadata["csv_columns"])
            for number in selected:
                for index, code in enumerate(frame_codes(data, info, number)):
                    writer.writerow((number, index, hor["offset"] + index * hor["scale"],
                                     code, code * vert["scale"] + vert["offset"]))
        with temp_json.open("w", encoding="utf-8") as stream:
            json.dump(metadata, stream, indent=2, ensure_ascii=False, allow_nan=False)
            stream.write("\n")
        os.replace(temp_csv, csv_path)
        os.replace(temp_json, json_path)
    except BaseException:
        temp_csv.unlink(missing_ok=True)
        temp_json.unlink(missing_ok=True)
        raise
    return {"frames": len(selected), "points_per_frame": info["record_length"],
            "rows": len(selected) * info["record_length"], "output": str(output)}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("source", type=Path)
    parser.add_argument("--output", type=Path, required=True,
                        help="output folder for waveform.csv and metadata.json")
    parser.add_argument("--force", action="store_true", help="overwrite a non-empty output folder")
    parser.add_argument("--frame", type=int, default=None,
                        help="export only this 0-based FastFrame (default: all)")
    parser.add_argument("--max-bytes", type=int, default=SIZE_LIMIT,
                        help="refuse inputs larger than this (default: %(default)s)")
    args = parser.parse_args(argv)
    try:
        summary = extract(args.source, args.output, args.force, args.frame, args.max_bytes)
    except (OSError, ValueError, struct.error) as error:
        print(f"{parser.prog}: {error}", file=sys.stderr)
        return 2
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
