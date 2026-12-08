# SPDX-License-Identifier: MIT
"""Decode PicoQuant PTU (TTTR) photon streams to a tidy CSV and metadata.json.

Supported record types (32-bit little-endian words). The layouts were
established from the bytes of the local samples (see REPORT.md):

* 0x00010303 PicoHarp T3: channel 4 bits | dtime 12 | nsync 16
* 0x00010203 PicoHarp T2: channel 4 bits | time tag 28
* 0x00010304 HydraHarp T3 v1, 0x01010304 HydraHarp T3 v2 and
  0x00010307 generic T3 (MultiHarp): special 1 | channel 6 | dtime 15 | nsync 10
* 0x00010206 TimeHarp 260 P T2: special 1 | channel 6 | time tag 25

Every row keeps the original word and its raw fields. The only derived
column is ``timetag``: the raw time tag plus the accumulated overflows, in
units of ``MeasDesc_GlobalResolution`` seconds. Other record types are
refused instead of guessed.
"""

import argparse
import csv
import hashlib
import json
import struct
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # found also under python -I
from extract_phu import FLOAT, INT, PTU_MAGIC, TYPES, read_exact, read_header, required

SIZE_LIMIT = 256 * 1024**2
WORD = struct.Struct("<I")
BLOCK_WORDS = 65536
PH_T3, PH_T2 = 0x00010303, 0x00010203
HH_T3_V1, HH_T3_V2, GEN_T3 = 0x00010304, 0x01010304, 0x00010307
TH_T2 = 0x00010206
NAMES = {
    PH_T3: "PicoHarp T3",
    PH_T2: "PicoHarp T2",
    HH_T3_V1: "HydraHarp T3 v1",
    HH_T3_V2: "HydraHarp T3 v2",
    GEN_T3: "Generic T3 (MultiHarp)",
    TH_T2: "TimeHarp 260 P T2",
}
PH_T2_WRAP = 210698240
COLUMNS = ("record_index", "word_hex", "kind", "channel", "dtime", "timetag_raw",
           "marker_bits", "timetag")


def decode(word, record_type):
    """Split one word into (kind, channel, dtime, raw tag, marker bits, overflow).

    ``overflow`` is the increment in time-tag units (0 if none). ``dtime``
    is None for T2 records and for non-photon records.

    >>> decode(0x1000002A, PH_T3)
    ('photon', 1, 0, 42, None, 0)
    >>> decode(0xF0000000, PH_T3)
    ('overflow', None, None, 0, None, 65536)
    >>> decode(0xFE000003, HH_T3_V2)
    ('overflow', None, None, 3, None, 3072)
    >>> decode(0xFE000000, HH_T3_V1)
    ('overflow', None, None, 0, None, 1024)
    >>> decode(0x8000000A, TH_T2)
    ('sync', 0, None, 10, None, 0)
    """
    if record_type in (PH_T3, PH_T2):
        channel = word >> 28
        if record_type == PH_T3:
            dtime, tag = (word >> 16) & 0xFFF, word & 0xFFFF
            if channel != 15:
                return "photon", channel, dtime, tag, None, 0
            if dtime == 0:
                return "overflow", None, None, tag, None, 65536
            return "marker", None, None, tag, dtime & 0xF, 0
        tag = word & 0x0FFFFFFF
        if channel != 15:
            return "photon", channel, None, tag, None, 0
        if tag & 0xF == 0:
            return "overflow", None, None, tag, None, PH_T2_WRAP
        return "marker", None, None, tag, tag & 0xF, 0
    special, channel = word >> 31, (word >> 25) & 63
    if record_type == TH_T2:
        dtime, tag, bits = None, word & 0x1FFFFFF, 25
    else:
        dtime, tag, bits = (word >> 10) & 0x7FFF, word & 0x3FF, 10
    if not special:
        return "photon", channel, dtime, tag, None, 0
    if channel == 63:
        count = 1 if record_type == HH_T3_V1 or tag == 0 else tag
        return "overflow", None, None, tag, None, count << bits
    if record_type == TH_T2 and channel == 0:
        return "sync", 0, None, tag, None, 0
    if 1 <= channel <= 15:
        return "marker", None, None, tag, channel, 0
    return "special_other", channel, None, tag, None, 0


def describe(handle, file_size):
    """Return (metadata, record type) after checking the header and payload size."""
    anomalies = []
    version, tags, data_offset = read_header(handle, file_size, expected_magic=PTU_MAGIC,
                                             anomalies=anomalies)
    count = required(tags, "TTResult_NumberOfRecords", -1, INT)
    bits = required(tags, "TTResultFormat_BitsPerRecord", -1, INT)
    record_type = required(tags, "TTResultFormat_TTTRRecType", -1, INT)
    if record_type not in NAMES:
        raise ValueError(f"unsupported PTU record type 0x{record_type:08x}")
    if bits != 32:
        raise ValueError(f"expected 32-bit PTU records, found {bits}")
    payload = file_size - data_offset
    if count < 0 or payload != count * WORD.size:
        raise ValueError(
            f"header declares {count} records but the payload holds {payload / WORD.size:g}"
            " (truncated, padded or still being written)")
    global_res = required(tags, "MeasDesc_GlobalResolution", -1, FLOAT)
    t2 = record_type in (PH_T2, TH_T2)
    resolution = tags.get(("MeasDesc_Resolution", -1), (None, None))[1]
    meta = {
        "content_version": version,
        "record_type_hex": f"0x{record_type:08x}",
        "record_type_name": NAMES[record_type],
        "mode": "T2" if t2 else "T3",
        "record_count": count,
        "data_offset_bytes": data_offset,
        "header_anomalies": anomalies,
        "global_resolution_s": global_res,
        "dtime_resolution_s": None if t2 else resolution,
        "tags": [
            {"name": name, "index": index, "type": TYPES[kind], "value": value}
            for (name, index), (kind, value) in tags.items()
        ],
    }
    return meta, record_type


def iter_records(handle, count, record_type):
    """Yield (index, word, decoded fields, time tag with overflows) in file order."""
    offset = 0
    for start in range(0, count, BLOCK_WORDS):
        size = min(BLOCK_WORDS, count - start) * WORD.size
        block = read_exact(handle, size, "PTU records")
        for index, (word,) in enumerate(WORD.iter_unpack(block), start):
            fields = decode(word, record_type)
            offset += fields[5]
            yield index, word, fields, offset + (0 if fields[0] == "overflow" else fields[3])


class IntensityImage:
    """Photon counts per pixel of a FLIM scan, rebuilt from the line markers.

    Line ``k`` of a frame holds the photons between the k-th LineStart and
    the next LineStop; a Frame marker starts a new frame and all frames are
    summed. Inside a line, x = (t - start) * PixX // (stop - start), so the
    pixel time is the measured line time divided by ImgHdr_PixX. Only
    unidirectional scans are accepted (ImgHdr_BiDirect = 0): the return
    direction of bidirectional scans is not verified on any sample.

    Checked on Example_image.sc.ptu against the PRU_Reader intensity TIFF:
    rows 1-254 of the TIFF equal lines 2-255 here pixel for pixel, TIFF
    row 0 is lines 0 + 1 summed and TIFF row 255 is empty. PRU_Reader
    shifts the image by one line; the photons and the x binning are the same.
    """

    def __init__(self, tags):
        def tag(name):
            value = tags.get((name, -1), (None, None))[1]
            if value is None:
                raise ValueError(f"--image needs the header tag {name} (not a FLIM image?)")
            return int(value)
        self.width, self.height = tag("ImgHdr_PixX"), tag("ImgHdr_PixY")
        if tags.get(("ImgHdr_BiDirect", -1), (None, 0))[1]:
            raise ValueError("--image: bidirectional scans (ImgHdr_BiDirect) are not supported")
        self.start_bit, self.stop_bit, self.frame_bit = (
            1 << (tag(name) - 1) for name in ("ImgHdr_LineStart", "ImgHdr_LineStop",
                                              "ImgHdr_Frame"))
        if self.width <= 0 or self.height <= 0:
            raise ValueError("--image: ImgHdr_PixX/PixY must be positive")
        self.counts = [[0] * self.width for _ in range(self.height)]
        self.line, self.start, self.buffer = -1, None, []
        self.frames, self.lines, self.outside = 0, 0, 0

    def add(self, kind, bits, tag):
        """Feed one decoded record (kind, marker bits, time tag) in file order."""
        if kind == "photon":
            if self.start is None:
                self.outside += 1
            else:
                self.buffer.append(tag)
            return
        if kind != "marker":
            return
        if bits & self.stop_bit and self.start is not None:
            self._close(tag)
        if bits & self.frame_bit:
            self.frames += 1
            self.line, self.start = -1, None
            self.outside += len(self.buffer)
            self.buffer = []
        if bits & self.start_bit:
            self.outside += len(self.buffer)
            self.line, self.start, self.buffer = self.line + 1, tag, []

    def _close(self, stop):
        duration = stop - self.start
        row = self.counts[self.line] if 0 <= self.line < self.height and duration > 0 else None
        for tag in self.buffer:
            x = (tag - self.start) * self.width // duration if row is not None else -1
            if 0 <= x < self.width:
                row[x] += 1
            else:
                self.outside += 1
        self.lines += 1
        self.start, self.buffer = None, []

    def finish(self):
        """Count photons of an unfinished line as outside; return a summary."""
        self.outside += len(self.buffer)
        self.buffer = []
        return {
            "width": self.width,
            "height": self.height,
            "frame_markers": self.frames,
            "lines_closed": self.lines,
            "photons_in_image": sum(map(sum, self.counts)),
            "photons_outside_lines": self.outside,
            "rule": "line k = k-th LineStart of a frame; x = (t - start) * PixX // line time; "
                    "frames summed",
        }

    def write_csv(self, path, mode):
        with path.open(mode, encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerows(self.counts)


def _sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def extract(source, output=None, force=False, max_records=None, size_limit=SIZE_LIMIT,
            image=False):
    """Check a PTU file and, with ``output``, write records.csv and metadata.json.

    ``max_records`` limits the CSV rows; counts and checks still cover
    the whole file. With ``image``, also write intensity.csv (PixY rows of
    PixX photon counts, see IntensityImage). Returns a short summary.
    """
    source = Path(source)
    file_size = source.stat().st_size
    if file_size > size_limit:
        raise ValueError(f"{source.name} has {file_size} bytes; limit is {size_limit} (--max-bytes)")
    with source.open("rb") as handle:
        meta, record_type = describe(handle, file_size)
        builder = None
        if image:
            if output is None:
                raise ValueError("--image needs --output")
            builder = IntensityImage({(t["name"], t["index"]): (None, t["value"])
                                      for t in meta["tags"]})
        if output is not None:
            output = Path(output)
            if output.exists() and not force:
                raise ValueError(f"{output} already exists; use --force to reuse it")
            output.mkdir(parents=True, exist_ok=force)
        mode = "w" if force else "x"
        created = []
        target = None
        try:
            writer = None
            if output is not None:
                target = (output / "records.csv").open(mode, encoding="utf-8", newline="")
                created.append(output / "records.csv")
                writer = csv.writer(target, lineterminator="\n")
                writer.writerow(COLUMNS)
            counts, channels, last_tag, written = {}, {}, None, 0
            for index, word, fields, tag in iter_records(handle, meta["record_count"],
                                                         record_type):
                kind = fields[0]
                counts[kind] = counts.get(kind, 0) + 1
                if kind == "photon":
                    channels[fields[1]] = channels.get(fields[1], 0) + 1
                if last_tag is not None and tag < last_tag:
                    raise ValueError(f"time tag decreases at record {index}")
                last_tag = tag
                if builder is not None:
                    builder.add(kind, fields[4], tag)
                if writer is not None and (max_records is None or written < max_records):
                    raw = ("" if value is None else value for value in fields[1:5])
                    writer.writerow((index, f"{word:08x}", kind, *raw, tag))
                    written += 1
            if handle.read(1):
                raise ValueError("unexpected bytes after the declared records")
            meta.update({
                "source": source.name,
                "source_sha256": _sha256(source),
                "file_size_bytes": file_size,
                "record_kinds": counts,
                "photons_per_channel": {str(key): value for key, value in sorted(channels.items())},
                "last_timetag": last_tag,
                "last_time_s": None if last_tag is None else last_tag * meta["global_resolution_s"],
                "rows_written": written,
                "columns": {
                    "record_index": "0-based position in the file",
                    "word_hex": "original 32-bit word",
                    "kind": "photon, overflow, marker, sync or special_other",
                    "channel": "detector channel as stored",
                    "dtime": "T3 photons: start-stop time in MeasDesc_Resolution units",
                    "timetag_raw": "nsync (T3) or time-tag (T2) field as stored",
                    "marker_bits": "marker bit field (markers only)",
                    "timetag": "timetag_raw plus accumulated overflows, in "
                               "MeasDesc_GlobalResolution units",
                },
            })
            if builder is not None:
                meta["intensity_image"] = builder.finish()
            if output is not None:
                target.close()
                if builder is not None:
                    created.append(output / "intensity.csv")
                    builder.write_csv(output / "intensity.csv", mode)
                with (output / "metadata.json").open(mode, encoding="utf-8") as stream:
                    created.append(output / "metadata.json")
                    json.dump(meta, stream, indent=2, ensure_ascii=False, allow_nan=False)
                    stream.write("\n")
        except BaseException:
            if target is not None:
                target.close()
            for path in created:
                path.unlink(missing_ok=True)
            if output is not None and not force:
                output.rmdir()
            raise
    summary = {key: meta[key] for key in ("record_type_name", "record_count", "record_kinds",
                                          "last_time_s", "rows_written")}
    if "intensity_image" in meta:
        summary["intensity_image"] = meta["intensity_image"]
    return summary


def main(argv=None):
    """Parse CLI arguments and return the command's exit status."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("source", type=Path)
    parser.add_argument("--output", type=Path,
                        help="new folder for records.csv and metadata.json (omit to only check)")
    parser.add_argument("--force", action="store_true", help="reuse an existing output folder")
    parser.add_argument("--max-records", type=int, default=None,
                        help="write at most this many CSV rows (default: all)")
    parser.add_argument("--max-bytes", type=int, default=SIZE_LIMIT,
                        help="refuse inputs larger than this (default: %(default)s)")
    parser.add_argument("--image", action="store_true",
                        help="also write intensity.csv, the FLIM photon-count image "
                             "rebuilt from the line/frame markers (needs --output)")
    args = parser.parse_args(argv)
    try:
        summary = extract(args.source, args.output, args.force, args.max_records, args.max_bytes,
                          args.image)
    except (OSError, ValueError, struct.error) as error:
        print(f"{parser.prog}: {error}", file=sys.stderr)
        return 2
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
