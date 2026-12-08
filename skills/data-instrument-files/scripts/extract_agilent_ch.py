# SPDX-License-Identifier: MIT
"""Extract an Agilent ChemStation / OpenLab single-signal chromatogram (.ch).

Reads the signal files that ChemStation writes inside a ``.D`` folder (FID1A.ch,
DAD1A.ch...) and the ``.CH`` members that OpenLab CDS stores inside a ``.dx``
package (an uncompressed ZIP). Writes a tidy CSV (time in minutes, signal in the
detector unit written in the file) and ``metadata.json``.

Supported variants (refused otherwise):
  * version "179": header 0x1800 bytes, float64 little-endian raw values from 0x1800.
  * version "130": header 0x1800 bytes, delta-compressed big-endian int16 stream
    (segments ``0x10 n`` + n deltas, 0x8000 escapes a big-endian int32 absolute value).

Signal = raw value x scale factor (big-endian float64 at 0x127c); the scale factor is
kept in metadata. Times are evenly spaced between the header start and end times
(ms), which is exact for v130 and within half a sampling step for v179.

Author: Ada for Adrián Gómez Sánchez / Lovelace's Square
Date: 2026-11-27
Licence: MIT
Version: 0.1.0
Basis: own reverse engineering from the bytes of the samples listed in
D:\\dev\\data-format-samples\\chromatography\\manifest.csv (GC-FID .D, HPLC-DAD .D,
OpenLab .dx), checked against the integration reports stored with them
(OGE01.CSV, report.TXT, *_1.csv) and the injection.acmd XML of the .dx packages.
"""
import argparse
import csv
import hashlib
import json
import struct
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

SIZE_LIMIT = 512 * 1024 * 1024
HEADER_SIZE = 0x1800
SUPPORTED_VERSIONS = ("130", "179")
FILE_TYPES = ("GC DATA FILE", "LC DATA FILE", "OL DATA FILE")
# Length-prefixed UTF-16LE strings in the header (same offsets in v130 and v179).
STRING_FIELDS = {
    "file_type": 0x15B,
    "sample_name": 0x35A,
    "operator": 0x758,
    "acquisition_date": 0x957,
    "method": 0xA0E,
    "software": 0xC11,
    "software_version": 0xE11,
    "software_revision": 0xEDA,
    "units": 0x104C,
    "signal_description": 0x1075,
}
ACMD_NS = "{urn:schemas-agilent-com:acmd20}"


def _pstring(buf, offset):
    """Length byte followed by that many UTF-16LE characters."""
    length = buf[offset]
    raw = buf[offset + 1:offset + 1 + 2 * length]
    if len(raw) != 2 * length:
        raise ValueError(f"truncated header string at 0x{offset:x}")
    return raw.decode("utf-16-le").strip("\x00").strip()


def _decode_v130(buf):
    values = []
    pos = HEADER_SIZE
    current = 0
    end = len(buf)
    while pos + 2 <= end:
        tag, count = buf[pos], buf[pos + 1]
        pos += 2
        if tag == 0 and count == 0:
            break
        if tag != 0x10:
            raise ValueError(f"unknown v130 segment tag 0x{tag:02x} at 0x{pos - 2:x}")
        for _ in range(count):
            if pos + 2 > end:
                raise ValueError("v130 data stream is truncated")
            (delta,) = struct.unpack_from(">h", buf, pos)
            pos += 2
            if delta == -32768:
                if pos + 4 > end:
                    raise ValueError("v130 data stream is truncated")
                (current,) = struct.unpack_from(">i", buf, pos)
                pos += 4
            else:
                current += delta
            values.append(current)
    else:
        raise ValueError("v130 data stream has no end marker (truncated file?)")
    if any(buf[pos:]):
        raise ValueError("unexpected bytes after the v130 end marker")
    return values


def parse_ch_bytes(buf, label="<bytes>"):
    """Decode one .ch file held in memory. Returns (metadata, times_min, signal)."""
    if len(buf) < HEADER_SIZE:
        raise ValueError(f"{label}: too short for an Agilent .ch header ({len(buf)} bytes)")
    # Signature: length byte 3 + the version in ASCII ("\x03179" / "\x03130").
    if buf[:1] != b"\x03" or not buf[1:4].isdigit():
        raise ValueError(f"{label}: not an Agilent .ch file (bad signature)")
    version = _pstring(buf, 0x146)
    if version not in SUPPORTED_VERSIONS or buf[:4] != b"\x03" + version.encode():
        raise ValueError(f"{label}: unsupported .ch version {version!r}")
    meta = {name: _pstring(buf, off) for name, off in STRING_FIELDS.items()}
    if meta["file_type"] not in FILE_TYPES:
        raise ValueError(f"{label}: unexpected file type {meta['file_type']!r}")
    (scale,) = struct.unpack_from(">d", buf, 0x127C)
    if version == "179":
        start_ms, end_ms = struct.unpack_from(">2f", buf, 0x11A)
        payload = len(buf) - HEADER_SIZE
        if payload <= 0 or payload % 8:
            raise ValueError(f"{label}: v179 data size {payload} is not a multiple of 8")
        raw = list(struct.unpack_from(f"<{payload // 8}d", buf, HEADER_SIZE))
        encoding = "float64 little-endian"
    else:
        start_ms, end_ms = struct.unpack_from(">2i", buf, 0x11A)
        raw = _decode_v130(buf)
        encoding = "int16 big-endian deltas with int32 escapes"
    n = len(raw)
    if n < 2 or not end_ms > start_ms:
        raise ValueError(f"{label}: incoherent time range or too few points")
    step = (end_ms - start_ms) / (n - 1)
    times = [(start_ms + i * step) / 60000.0 for i in range(n)]
    signal = [value * scale for value in raw]
    meta.update({
        "format": "Agilent ChemStation/OpenLab .ch",
        "version": version,
        "data_encoding": encoding,
        "scale_factor": scale,
        "start_time_ms": start_ms,
        "end_time_ms": end_ms,
        "sampling_interval_ms": step,
        "n_points": n,
        "raw_min": min(raw),
        "raw_max": max(raw),
        "time_axis": "evenly spaced from start_time_ms to end_time_ms (header)",
    })
    return meta, times, signal


def _read_acmd(package):
    """Signal descriptions from injection.acmd, keyed by TraceId."""
    try:
        root = ET.fromstring(package.read("injection.acmd"))
    except KeyError:
        return {}, {}
    info = {}
    injection = root.find(f"{ACMD_NS}InjectionInfo")
    if injection is not None:
        for child in injection:
            tag = child.tag.replace(ACMD_NS, "")
            if tag != "Signals" and len(child) == 0:
                info[tag] = (child.text or "").strip()
    signals = {}
    for signal in root.iter(f"{ACMD_NS}Signal"):
        fields = {c.tag.replace(ACMD_NS, ""): (c.text or "").strip() for c in signal}
        signals[fields.get("TraceId", "").lower()] = fields
    return info, signals


def read_agilent_ch(source, size_limit=SIZE_LIMIT):
    """Read a .ch file or every .CH member of an OpenLab .dx package.

    Returns (metadata, signals) where signals is a list of
    (signal_metadata, times_min, values).
    """
    source = Path(source)
    size = source.stat().st_size
    if size > size_limit:
        raise ValueError(f"{source.name} is {size} bytes, above the limit of {size_limit}")
    sha256 = hashlib.sha256(source.read_bytes()).hexdigest()
    meta = {"source_file": source.name, "source_sha256": sha256, "source_size": size}
    signals = []
    if zipfile.is_zipfile(source):
        with zipfile.ZipFile(source) as package:
            members = [i for i in package.infolist() if i.filename.upper().endswith(".CH")]
            if not members:
                raise ValueError(f"{source.name}: ZIP package without .CH members")
            total = sum(i.file_size for i in members)
            if total > size_limit:
                raise ValueError(f"{source.name}: members total {total} bytes, above limit")
            info, acmd = _read_acmd(package)
            meta.update({"container": "OpenLab .dx (ZIP)", "injection_info": info})
            for member in members:
                buf = package.read(member)
                sig_meta, times, values = parse_ch_bytes(buf, member.filename)
                sig_meta["member"] = member.filename
                trace = Path(member.filename).stem.lower()
                if trace in acmd:
                    sig_meta["acmd"] = acmd[trace]
                signals.append((sig_meta, times, values))
    else:
        sig_meta, times, values = parse_ch_bytes(source.read_bytes(), source.name)
        meta["container"] = "single file"
        signals.append((sig_meta, times, values))
    return meta, signals


def _signal_label(sig_meta, index):
    channel = sig_meta.get("acmd", {}).get("ChannelName") or ""
    label = "".join(ch for ch in channel if ch.isalnum() or ch in "-_")
    return label or f"signal{index + 1}"


def write_outputs(meta, signals, output, force=False):
    output = Path(output)
    if output.exists() and not force:
        raise ValueError(f"{output} already exists (use --force to reuse it)")
    output.mkdir(parents=True, exist_ok=True)
    written = []
    for index, (sig_meta, times, values) in enumerate(signals):
        name = ("chromatogram.csv" if len(signals) == 1
                else f"chromatogram_{_signal_label(sig_meta, index)}.csv")
        unit = sig_meta["units"] or "unknown"
        with open(output / name, "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["time_min", f"signal_{unit}"])
            for t, v in zip(times, values):
                writer.writerow([repr(t), repr(v)])
        sig_meta["csv"] = name
        written.append(name)
    full = dict(meta, signals=[s[0] for s in signals])
    (output / "metadata.json").write_text(
        json.dumps(full, indent=2, ensure_ascii=False), encoding="utf-8")
    return written


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("source", help=".ch file or OpenLab .dx package")
    parser.add_argument("--output", help="output folder (CSV + metadata.json)")
    parser.add_argument("--force", action="store_true", help="reuse an existing output folder")
    parser.add_argument("--max-bytes", type=int, default=SIZE_LIMIT, help="size limit")
    sys.stdout.reconfigure(encoding="utf-8")  # JSON on stdout is UTF-8, whatever the console
    args = parser.parse_args(argv)
    try:
        meta, signals = read_agilent_ch(args.source, args.max_bytes)
        if args.output:
            written = write_outputs(meta, signals, args.output, args.force)
            print(f"wrote {', '.join(written)} and metadata.json to {args.output}")
        else:
            sys.stdout.reconfigure(encoding="utf-8")
            print(json.dumps(dict(meta, signals=[s[0] for s in signals]),
                             indent=2, ensure_ascii=False))
    except (ValueError, OSError, struct.error, zipfile.BadZipFile, ET.ParseError) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
