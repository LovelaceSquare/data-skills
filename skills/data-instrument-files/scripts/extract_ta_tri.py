# SPDX-License-Identifier: MIT
"""Extract measured signals and header metadata from TA Instruments TRIOS .tri files.

The .tri container is a tree of little-endian records.  Each record starts with
``u16 tag, u8 version, u32 length`` followed by ``length`` payload bytes; most
records are followed by the 16-bit value 1.  This reader follows one fixed path
through that tree::

    0x2500 root (v12, v14)
      0x2508 run header -> 0x2014 key/value strings (+ PNG thumbnail)
      experiment record (0x3500 DSC, 0x35F1 TGA, 0x2A00 rheometer)
        0x2102 run data
          0x2108 segment list -> 0x2103 segment
            0x2011 segment properties (segment name)
            0x2104 column set -> 0x2100 column -> 0x2110 float32 samples

Only columns stored with data are exported; the file keeps no signal names or
units next to the data, only a GUID per signal.  Names come from the header
key ``proceduresignals`` (in stored-column order) and, for a few GUIDs, from a
table built by matching values against TRIOS exports.  Units are listed only
where that matching confirmed them; the rest are marked as not stored.
Some columns carry a per-point uint32 status array; it is exported as an
extra ``<column> status`` column and the samples are left untouched (points
with bit 0x08000000 hold 0.0 and are the cells TRIOS leaves empty on export).

Basis of the reverse engineering: the bytes of three public sample files
(DSC 250, TGA 550, Discovery HR-2) and the CSV, TXT and XLS files exported by
TRIOS for two of them.  No third-party reader code or documentation was used.
"""
import argparse
import csv
import hashlib
import json
import struct
import sys
from pathlib import Path

SIZE_LIMIT = 64 * 1024 * 1024
ROOT_TAG = 0x2500
ROOT_VERSIONS = {12, 14}
ROOT_TRAILER_SIZE = 18
EXPERIMENTS = {
    (0x3500, 6): "DSC",
    (0x35F1, 6): "TGA",
    (0x2A00, 1): "rheometer",
}
RUN_DATA_CHILDREN = {0x21F2, 0x2011, 0x21F3, 0x3050, 0x2A01, 0x2A11, 0x2902, 0x2A03, 0x2108}
SEGMENT_NAME_PROPERTY = "d467abca-26c2-4afa-8ce7-23e95909709d"
STRING_TYPE = 4

# GUID -> (name, unit, how it was established).  Units are not stored in the
# file; these were confirmed by comparing every point with a TRIOS export.
KNOWN_SIGNALS = {
    "cbc6046f-49d7-415c-946e-7bfa2cd99287": ("Time", "s", "DSC CSV export in min (= s / 60)"),
    "f79c919e-6fa6-4856-92f8-6e5868f792f5": ("Temperature", "°C", "DSC CSV and rheometer TXT/XLS exports"),
    "a2b78e93-cf94-4a36-b738-3bed96e287e7": ("Heat Flow", "W",
                                             "DSC CSV Heat Flow (Normalized) in W/g = W / (samplesize mg / 1000)"),
    "fa189102-89f7-4723-860d-82df3fd58ce5": ("Angular frequency", "rad/s", "rheometer TXT/XLS exports"),
    "7b1a8875-39e5-4993-ae1d-67210ee57fb7": ("Step time", "s", "rheometer TXT/XLS exports"),
    "5051699d-7bbe-41e6-b9d9-540c57cc577e": ("Raw phase", "rad", "rheometer TXT/XLS exports in ° (= rad * 180 / pi)"),
    "360672f5-f937-414b-bd06-5b9d80d6975e": ("Oscillation torque", "N.m",
                                             "rheometer TXT/XLS exports in µN.m (= N.m * 1e6)"),
    "bb58e619-9763-45b5-9c1e-5b0a5b90642c": ("Oscillation displacement", "rad", "rheometer TXT/XLS exports"),
}


def guid(raw):
    """Format 16 bytes as a .NET GUID string.

    >>> guid(bytes(range(16)))
    '03020100-0504-0706-0809-0a0b0c0d0e0f'
    """
    a, b, c = struct.unpack_from("<IHH", raw)
    rest = raw[8:16].hex()
    return f"{a:08x}-{b:04x}-{c:04x}-{rest[:4]}-{rest[4:]}"


def float32_text(value):
    """Shortest decimal text that reads back as the same float32.

    >>> float32_text(struct.unpack('<f', struct.pack('<f', 0.1))[0])
    '0.1'
    """
    packed = struct.pack("<f", value)
    for digits in range(6, 10):
        text = f"{value:.{digits}g}"
        if struct.pack("<f", float(text)) == packed:
            return text
    return repr(value)


class Reader:
    """Bounds-checked cursor over the file bytes."""

    def __init__(self, data):
        self.data = data

    def need(self, position, size, end):
        if position < 0 or size < 0 or position + size > end:
            raise ValueError(f"Truncated or inconsistent record at byte {position}")

    def unpack(self, fmt, position, end):
        self.need(position, struct.calcsize(fmt), end)
        return struct.unpack_from(fmt, self.data, position)

    def record(self, position, end, tag=None, versions=None):
        """Return (tag, version, payload_start, payload_end)."""
        rec_tag, version, length = self.unpack("<HBI", position, end)
        start = position + 7
        self.need(start, length, end)
        if tag is not None and rec_tag != tag:
            raise ValueError(f"Expected record 0x{tag:04x} at byte {position}, found 0x{rec_tag:04x}")
        if versions is not None and version not in versions:
            raise ValueError(f"Unsupported version {version} of record 0x{rec_tag:04x} at byte {position}")
        return rec_tag, version, start, start + length

    def one(self, position, end):
        (value,) = self.unpack("<H", position, end)
        if value != 1:
            raise ValueError(f"Expected record terminator at byte {position}")
        return position + 2

    def string(self, position, end):
        """Read a .NET string (7-bit varint length, UTF-8)."""
        length = shift = 0
        while True:
            (byte,) = self.unpack("<B", position, end)
            position += 1
            length |= (byte & 0x7F) << shift
            shift += 7
            if not byte & 0x80:
                break
            if shift > 28:
                raise ValueError("Invalid string length")
        self.need(position, length, end)
        try:
            text = self.data[position:position + length].decode("utf-8")
        except UnicodeDecodeError as exc:
            raise ValueError(f"Invalid UTF-8 string at byte {position}") from exc
        return text, position + length

    def next_child(self, position, end, allowed):
        """Skip the terminator and padding after a record and return the next child record."""
        position = self.one(position, end)
        for pad in (b"", b"\x01", b"\x00\x00\x00", b"\x00\x00\x00\x01"):
            candidate = position + len(pad)
            if self.data[position:candidate] != pad or candidate + 7 > end:
                continue
            tag, _, length = struct.unpack_from("<HBI", self.data, candidate)
            if tag in allowed and candidate + 7 + length <= end:
                return self.record(candidate, end)
        raise ValueError(f"Unknown or missing record after byte {position}")


def read_header(reader, start, end):
    """Key/value strings of the 0x2508 run header and thumbnail size."""
    _, _, pos, pairs_end = reader.record(start, end, 0x2014, {1})
    (count,) = reader.unpack("<i", pos, pairs_end)
    pos += 4
    header = {}
    for _ in range(count):
        key, pos = reader.string(pos, pairs_end)
        value, pos = reader.string(pos, pairs_end)
        header[key] = value
    if pos != pairs_end:
        raise ValueError("Run header has unread bytes")
    thumbnail = None
    pos = reader.one(pairs_end, end)
    if reader.data[pos:pos + 1] == b"\x01":
        (size,) = reader.unpack("<i", pos + 1, end)
        reader.need(pos + 5, size, end)
        if reader.data[pos + 5:pos + 13] == b"\x89PNG\r\n\x1a\n":
            thumbnail = {"format": "PNG", "bytes": size}
    return header, thumbnail


def read_properties(reader, start, end):
    """Decode a 0x2011 property bag: {property GUID: value}."""
    _, _, pos, bag_end = reader.record(start, end, 0x2010, {1})
    (count,) = reader.unpack("<i", pos + 16, bag_end)
    pos += 20
    properties = {}
    for _ in range(count):
        while reader.data[pos:pos + 2] == b"\x01\x00":
            pos += 2
        _, _, entry, entry_end = reader.record(pos, bag_end, 0x2002, {4})
        key = guid(reader.data[entry:entry + 16])
        _, _, value_rec, value_end = reader.record(entry + 49, entry_end, 0x2007, {1})
        _, _, value, value_end = reader.record(value_rec + 1, value_end, 0x2006, {1})
        kind, flag = reader.unpack("<ii", value, value_end)
        raw = reader.data[value + 8:value_end]
        if kind == STRING_TYPE and flag == 1:
            text, after = reader.string(value + 8, value_end)
            properties[key] = text if after == value_end else {"type": kind, "raw_hex": raw.hex()}
        else:
            properties[key] = {"type": kind, "flag": flag, "raw_hex": raw.hex()}
        pos = entry_end
    return properties


def read_column(reader, start, end):
    """Return (signal GUID, kind, values, status) for one 0x2100 record.

    ``status`` is the optional per-point uint32 array stored in front of the
    samples (None when absent).
    """
    _, _, pos, col_end = reader.record(start, end, 0x2100, {5, 6})
    reader.need(pos, 25, col_end)
    signal = guid(reader.data[pos:pos + 16])
    flags = reader.data[pos + 16:pos + 25].hex()
    if flags == "010000000100800200" or flags == "030000000000800200":
        return signal, "computed", None, None
    if flags != "010000000100000000":
        raise ValueError(f"Unsupported column flags {flags} for signal {signal}")
    _, _, _inner, inner_end = reader.record(pos + 25, col_end, 0x21F2, {1})
    pos = reader.one(inner_end, col_end)
    count, has_data = reader.unpack("<IB", pos, col_end)
    pos += 5
    if has_data != 1:
        raise ValueError(f"Stored column {signal} has no sample block")
    _, _, block, block_end = reader.record(pos, col_end, 0x2110, {1})
    (status_count,) = reader.unpack("<I", block, block_end)
    if block_end - block != 4 + 4 * status_count or status_count not in (0, count):
        raise ValueError(f"Unsupported sample block layout for signal {signal}")
    status = struct.unpack_from(f"<{status_count}I", reader.data, block + 4)
    pos = reader.one(block_end, col_end)
    (samples,) = reader.unpack("<I", pos, col_end)
    pos += 4
    if samples != count:
        raise ValueError(f"Column {signal} declares {count} points but stores {samples}")
    reader.need(pos, 4 * samples, col_end)
    values = list(struct.unpack_from(f"<{samples}f", reader.data, pos))
    tail = reader.data[pos + 4 * samples:col_end]
    if tail not in (bytes(3), bytes((1, 0, 0))):
        raise ValueError(f"Unsupported bytes after the samples of signal {signal}")
    return signal, "stored", values, list(status) if status_count else None


def read_column_set(reader, start, end, parse_columns):
    """Read a 0x2104 column set; returns (columns, point flags, unread bytes, end)."""
    _, _, pos, set_end = reader.record(start, end, 0x2104, {4})
    (ncols,) = reader.unpack("<i", pos + 32, set_end)
    pos += 36
    columns = []
    for _ in range(ncols):
        if parse_columns:
            columns.append(read_column(reader, pos, set_end))
        _, _, _, col_end = reader.record(pos, set_end, 0x2100)
        pos = reader.one(col_end, set_end)
    flags = None
    if parse_columns:
        _, _, flag_pos, flag_end = reader.record(pos, set_end, 0x2109, {1})
        (count,) = reader.unpack("<i", flag_pos, flag_end)
        if flag_end - flag_pos != 4 + 4 * count:
            raise ValueError("Inconsistent per-point flag record")
        flags = struct.unpack_from(f"<{count}i", reader.data, flag_pos + 4)
        pos = flag_end
    return columns, flags, set_end - pos, set_end


def read_segment(reader, start, end):
    _, _, pos, seg_end = reader.record(start, end, 0x2103, {6})
    segment_guid = guid(reader.data[pos:pos + 16])
    rec = reader.record(pos + 32, seg_end, 0x21F2, {1})
    rec = reader.next_child(rec[3], seg_end, {0x2011})
    properties = read_properties(reader, rec[2], rec[3])
    rec = reader.next_child(rec[3], seg_end, {0x21F3})
    rec = reader.next_child(rec[3], seg_end, {0x2104})
    columns, flags, unread, set_end = read_column_set(reader, _start(rec), seg_end, True)
    rec = reader.next_child(set_end, seg_end, {0x2104})
    read_column_set(reader, _start(rec), seg_end, False)
    return {
        "guid": segment_guid,
        "properties": properties,
        "columns": columns,
        "point_flags": flags,
        "unread_tail": unread,
        "second_set_bytes": rec[3] - _start(rec),
        "end": seg_end,
    }


def _start(rec):
    return rec[2] - 7


def signal_names(header, kind):
    """Signal names listed in the run header (DSC and TGA files only)."""
    names = [name.strip() for name in header.get("proceduresignals", "").split(";")]
    return [name for name in names if name] if kind in ("DSC", "TGA") else []


def name_signals(segments, names):
    """Assign a CSV column name to every stored signal GUID.

    Known GUIDs (verified against exports) keep their verified name and unit.
    Other GUIDs take the header name at the same position among the stored
    columns, but only when every verified GUID sits at the position of its
    own name in that list; otherwise they stay unnamed.
    """
    order, has_status = [], set()
    for segment in segments:
        for signal, kind, _, status in segment["columns"]:
            if kind != "stored":
                continue
            if signal not in order:
                order.append(signal)
            if status is not None:
                has_status.add(signal)
    positional = len(order) >= len(names) > 0 and all(
        KNOWN_SIGNALS[signal][0] not in names or names.index(KNOWN_SIGNALS[signal][0]) == index
        for index, signal in enumerate(order) if signal in KNOWN_SIGNALS
    )
    signals, used = {}, {"segment", "segment_name"}
    for index, signal in enumerate(order):
        if signal in KNOWN_SIGNALS:
            name, unit, basis = KNOWN_SIGNALS[signal]
            basis = "unit and name verified against " + basis
        elif positional and index < len(names):
            name, unit, basis = names[index], None, "name from header proceduresignals by position; unit not stored"
        else:
            name, unit, basis = f"signal {signal}", None, "not identified; unit not stored"
        column = f"{name} ({unit})" if unit else f"{name} (unit not stored)"
        if column in used:
            column = f"{column} [{signal}]"
        used.add(column)
        status_column = f"{column} status" if signal in has_status else None
        signals[signal] = {"column": column, "status_column": status_column, "name": name,
                           "unit": unit, "identified_by": basis}
    return signals


def read_ta_tri(source):
    """Return (metadata, columns) for a TRIOS .tri file.

    Parameters
    ----------
    source : str or pathlib.Path
        Path to the .tri file.

    Returns
    -------
    metadata : dict
        Header strings, segments, signal identification and reader notes.
    columns : dict of str to list
        Tidy columns: ``segment``, ``segment_name``, one column per stored
        signal (float32 values as Python floats, ``None`` where a segment
        does not store that signal) and, for signals that carry a per-point
        status array, an integer ``... status`` column (0 = no status).
    """
    with Path(source).open("rb") as stream:
        data = stream.read(SIZE_LIMIT + 1)
    if len(data) > SIZE_LIMIT:
        raise ValueError(f"File exceeds the {SIZE_LIMIT}-byte limit for this reader (--max-bytes)")
    reader = Reader(data)
    size = len(data)
    if size < 7 + ROOT_TRAILER_SIZE or data[:2] != b"\x00\x25":
        raise ValueError("Not a TRIOS .tri file (missing 0x2500 root record)")
    _, root_version, root, root_end = reader.record(0, size, ROOT_TAG)
    if root_version not in ROOT_VERSIONS:
        raise ValueError(f"Unsupported .tri root version {root_version}")
    if size - root_end != ROOT_TRAILER_SIZE or data[root_end + 10:root_end + 18] != bytes.fromhex("894afeffffffffff"):
        raise ValueError("Truncated or unknown .tri file: root length does not match the file size")
    reader.one(root_end, size)

    _, _, head, head_end = reader.record(root, root_end, 0x2508, {2})
    header, thumbnail = read_header(reader, head, head_end)
    pos = reader.one(head_end, root_end)
    if data[pos:pos + 1] != b"\x01":
        raise ValueError("Missing experiment record")
    exp_tag, exp_version, exp, exp_end = reader.record(pos + 1, root_end)
    kind = EXPERIMENTS.get((exp_tag, exp_version))
    if kind is None:
        raise ValueError(f"Unsupported experiment record 0x{exp_tag:04x} version {exp_version}")
    _, _, run, run_end = reader.record(exp, exp_end, 0x2102, {3})
    run_guid = guid(data[run:run + 16])
    rec = reader.record(run + 16, run_end, 0x21F2, {1})
    run_properties = {}
    while rec[0] != 0x2108:
        rec = reader.next_child(rec[3], run_end, RUN_DATA_CHILDREN)
        if rec[0] == 0x2011 and not run_properties:
            run_properties = read_properties(reader, rec[2], rec[3])
    seg_list, seg_list_end = rec[2], rec[3]
    reader.record(_start(rec), run_end, 0x2108, {1})
    (nseg,) = reader.unpack("<i", seg_list, seg_list_end)
    if nseg < 1:
        raise ValueError("No data segments")
    pos = seg_list + 4
    segments = []
    for _ in range(nseg):
        segment = read_segment(reader, pos, seg_list_end)
        segments.append(segment)
        pos = reader.one(segment["end"], seg_list_end)

    signals = name_signals(segments, signal_names(header, kind))
    columns = {"segment": [], "segment_name": []}
    for info in signals.values():
        columns[info["column"]] = []
        if info["status_column"]:
            columns[info["status_column"]] = []
    seg_meta = []
    for number, segment in enumerate(segments, 1):
        stored = {}
        for signal, kind_, values, status in segment["columns"]:
            if kind_ != "stored":
                continue
            if signal in stored:
                raise ValueError(f"Signal {signal} is stored twice in segment {number}")
            stored[signal] = (values, status)
        lengths = {len(values) for values, _ in stored.values()}
        if len(lengths) != 1:
            raise ValueError(f"Segment {number} has no stored columns or columns of different lengths")
        (points,) = lengths
        if len(segment["point_flags"]) != points:
            raise ValueError(f"Segment {number}: per-point flag count does not match the data")
        seg_name = segment["properties"].get(SEGMENT_NAME_PROPERTY)
        seg_name = seg_name if isinstance(seg_name, str) else ""
        columns["segment"].extend([number] * points)
        columns["segment_name"].extend([seg_name] * points)
        status_counts = {}
        for signal, info in signals.items():
            values, status = stored.get(signal, (None, None))
            columns[info["column"]].extend(values if values is not None else [None] * points)
            if info["status_column"]:
                columns[info["status_column"]].extend(status if status is not None else [0] * points)
            if status is not None:
                counts = {}
                for code in status:
                    if code:
                        counts[f"0x{code:08x}"] = counts.get(f"0x{code:08x}", 0) + 1
                status_counts[info["column"]] = counts
        flags = {}
        for value in segment["point_flags"]:
            flags[f"0x{value:08x}"] = flags.get(f"0x{value:08x}", 0) + 1
        seg_meta.append({
            "segment": number,
            "name": seg_name,
            "guid": segment["guid"],
            "points": points,
            "stored_signals": [signals[signal]["column"] for signal in stored],
            "computed_signal_guids_not_exported": [c[0] for c in segment["columns"] if c[1] == "computed"],
            "nonzero_point_status_by_signal": status_counts,
            "point_flag_record_0x2109_counts": flags,
            "unread_bytes_after_point_flags": segment["unread_tail"],
            "second_column_set_bytes_not_decoded": segment["second_set_bytes"],
            "properties": segment["properties"],
        })

    metadata = {
        "source_file": Path(source).name,
        "source_sha256": hashlib.sha256(data).hexdigest(),
        "format": "TA Instruments TRIOS .tri",
        "root_version": root_version,
        "experiment": {"kind": kind, "record_tag": f"0x{exp_tag:04x}", "record_version": exp_version},
        "points": len(columns["segment"]),
        "segments": len(segments),
        "header": header,
        "thumbnail": thumbnail,
        "run_guid": run_guid,
        "run_properties": run_properties,
        "signals": [
            {"guid": signal, **info} for signal, info in signals.items()
        ],
        "segment_details": seg_meta,
        "values": "float32 samples as stored (no unit conversion, no normalisation); "
                  "CSV text is the shortest decimal that reads back as the same float32",
        "not_exported": [
            "computed (virtual) signals: TRIOS derives them on export, the file stores no samples for them",
            "second column set of every segment (one point longer, mostly empty; meaning unknown)",
            ("meaning of the per-point status codes: in the samples, points with bit 0x08000000 hold 0.0 "
            "and TRIOS exports them as empty cells; points with code 0x00000001 are exported as stored"),
            "bytes after the per-point flag record in each column set (e.g. raw oscillation waveforms)",
            "procedure, analysis, plot and style records outside the segment list",
            "non-string property values (kept as raw hex in properties)",
        ],
    }
    return metadata, columns


def main():
    global SIZE_LIMIT  # the --max-bytes option overrides the module limit
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("source", type=Path)
    parser.add_argument("--output", type=Path, help="New directory for <name>.csv and metadata.json")
    parser.add_argument("--force", action="store_true", help="Reuse an existing output directory and overwrite")
    parser.add_argument("--max-bytes", type=int, default=SIZE_LIMIT,
                        help=f"refuse inputs larger than this (default {SIZE_LIMIT})")
    args = parser.parse_args()
    SIZE_LIMIT = args.max_bytes
    try:
        metadata, columns = read_ta_tri(args.source)
        metadata_json = json.dumps(metadata, ensure_ascii=False, indent=2) + "\n"
        if args.output is None:
            sys.stdout.buffer.write(metadata_json.encode("utf-8"))
            return
        args.output.mkdir(exist_ok=args.force)
        mode = "w" if args.force else "x"
        with (args.output / f"{args.source.stem}.csv").open(mode, encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(columns)
            for row in zip(*columns.values(), strict=True):
                writer.writerow([
                    "" if value is None else float32_text(value) if isinstance(value, float) else value
                    for value in row
                ])
        with (args.output / "metadata.json").open(mode, encoding="utf-8") as stream:
            stream.write(metadata_json)
    except FileExistsError as exc:
        parser.exit(2, f"{parser.prog}: output already exists: {exc.filename} (use --force)\n")
    except (ValueError, OSError) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
