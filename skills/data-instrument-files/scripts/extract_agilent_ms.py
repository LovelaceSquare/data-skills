# SPDX-License-Identifier: MIT
"""Extract the scans of an Agilent MSD ChemStation GC/MS file (DATA.MS in a .D folder).

Writes ``scans.csv`` (one row per scan: index, time, stored TIC, base peak),
``spectra.csv`` (one row per (scan, m/z) observation) and ``metadata.json``.

Layout found in the samples (big-endian; "word" = 2 bytes):
  * 0x000: 01 32 00 00 + length byte 0x11 + "GC / MS DATA FILE".
  * 0x104: u32 index start (1-based word offset); 0x10a: u16 data start (same unit).
  * 0x116: u32 number of scans; 0x11a / 0x11e: u32 first / last scan time (ms);
    0x122: u32 largest stored TIC.
  * Scan record at the data start, one after another:
    u16 record length (words), u32 time (ms), u16 (2 x n + 6), u16 1, u16 0,
    u16 n, u16 base-peak m/z x 20, u16 base-peak abundance (packed),
    n x (u16 m/z x 20, u16 packed abundance), u16 5, u16 4, u16 0, u32 stored TIC.
    Packed abundance: 14-bit mantissa x 8 ** (2-bit exponent in the top bits).
  * Index at the index start: one 12-byte entry per scan
    (u32 record start, 1-based word offset; u32 time ms; u32 stored TIC).
  * After the index the samples hold another block (about 12 bytes per scan,
    starting with the first record offset and time); it is not read.
Values are written raw: m/z = stored integer / 20, abundance = unpacked counts.

Author: Ada for Adrián Gómez Sánchez / Lovelace's Square
Date: 2026-11-27
Licence: MIT
Version: 0.1.0
Basis: own reverse engineering from the bytes of the two DATA.MS samples of
zenodo-3249821 (212 SEXY.D, POISON GIRL.D), checked against the RESULTS.CSV TIC
peak reports stored in the same folders.
"""
import argparse
import csv
import hashlib
import json
import struct
import sys
from pathlib import Path

SIZE_LIMIT = 1024 * 1024 * 1024
SIGNATURE = b"\x01\x32\x00\x00\x11GC / MS DATA FILE"
TRAILER = (5, 4, 0)


def _pstring(buf, offset):
    length = buf[offset]
    return buf[offset + 1:offset + 1 + length].decode("latin-1").strip()


def unpack_abundance(word):
    """14-bit mantissa times 8 to the power of the top 2 bits."""
    return (word & 0x3FFF) * 8 ** (word >> 14)


def parse_ms_bytes(buf, label="<bytes>"):
    """Returns (metadata, scans); scan = dict(time_ms, tic, base_mz, base_abundance,
    mz [floats], abundance [ints])."""
    if len(buf) < 0x200 or not buf.startswith(SIGNATURE):
        raise ValueError(f"{label}: not an Agilent MSD 'GC / MS DATA FILE' (bad signature)")
    (index_word,) = struct.unpack_from(">I", buf, 0x104)
    (data_word,) = struct.unpack_from(">H", buf, 0x10A)
    n_scans, first_ms, last_ms, max_tic = struct.unpack_from(">IIII", buf, 0x116)
    data_start, index_start = 2 * (data_word - 1), 2 * (index_word - 1)
    if not 0x200 <= data_start < index_start <= len(buf) - 12 * n_scans or n_scans == 0:
        raise ValueError(f"{label}: header offsets do not fit the file "
                         f"({len(buf)} bytes, truncated?)")
    scans, pos = [], data_start
    for k in range(n_scans):
        if pos + 18 > index_start:
            raise ValueError(f"{label}: scan {k + 1} starts beyond the data block")
        words, time_ms, length2, one, zero, n, base_mz, base_ab = struct.unpack_from(
            ">HIHHHHHH", buf, pos)
        size = 2 * words
        if size != 28 + 4 * n or length2 != 2 * n + 6 or (one, zero) != (1, 0) \
                or pos + size > index_start:
            raise ValueError(f"{label}: scan {k + 1} at 0x{pos:x} has an unexpected layout")
        pairs = struct.unpack_from(f">{2 * n}H", buf, pos + 18)
        *trailer, tic = struct.unpack_from(">HHHI", buf, pos + 18 + 4 * n)
        if tuple(trailer) != TRAILER:
            raise ValueError(f"{label}: scan {k + 1} has an unexpected trailer {trailer}")
        scans.append({"time_ms": time_ms, "tic": tic, "base_mz": base_mz / 20,
                      "base_abundance": unpack_abundance(base_ab),
                      "mz": [p / 20 for p in pairs[0::2]],
                      "abundance": [unpack_abundance(p) for p in pairs[1::2]],
                      "offset_word": pos // 2 + 1})
        pos += size
    if pos != index_start:
        raise ValueError(f"{label}: scan data ends at 0x{pos:x}, index starts at "
                         f"0x{index_start:x}")
    index = struct.unpack_from(f">{3 * n_scans}I", buf, index_start)
    for k, scan in enumerate(scans):
        if index[3 * k:3 * k + 3] != (scan["offset_word"], scan["time_ms"], scan["tic"]):
            raise ValueError(f"{label}: index entry {k + 1} does not match scan {k + 1}")
    if scans[0]["time_ms"] != first_ms or scans[-1]["time_ms"] != last_ms:
        raise ValueError(f"{label}: scan times do not match the header")
    meta = {
        "format": "Agilent MSD ChemStation DATA.MS",
        "file_type": _pstring(buf, 4),
        "operator": _pstring(buf, 0x94),
        "acquisition_date": _pstring(buf, 0xB2),
        "instrument": _pstring(buf, 0xD0),
        "inlet": _pstring(buf, 0xDA),
        "sample_name": _pstring(buf, 0x18),
        "misc": _pstring(buf, 0x56),
        "n_scans": n_scans,
        "first_time_ms": first_ms,
        "last_time_ms": last_ms,
        "max_stored_tic": max_tic,
        "n_observations": sum(len(s["mz"]) for s in scans),
        "units": {"time": "min", "mz": "m/z (stored x 20 integer / 20)",
                  "abundance": "counts (unpacked 14-bit mantissa x 8**exponent)"},
        "tic_note": "stored TIC as written by the instrument (not recomputed)",
    }
    return meta, scans


def read_agilent_ms(source, size_limit=SIZE_LIMIT):
    source = Path(source)
    size = source.stat().st_size
    if size > size_limit:
        raise ValueError(f"{source.name} is {size} bytes, above the limit of {size_limit}")
    buf = source.read_bytes()
    meta, scans = parse_ms_bytes(buf, source.name)
    head = {"source_file": source.name, "source_sha256": hashlib.sha256(buf).hexdigest(),
            "source_size": size}
    return dict(head, **meta), scans


def write_outputs(meta, scans, output, force=False):
    output = Path(output)
    if output.exists() and not force:
        raise ValueError(f"{output} already exists (use --force to reuse it)")
    output.mkdir(parents=True, exist_ok=True)
    with open(output / "scans.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["scan", "time_min", "tic_counts", "base_peak_mz",
                         "base_peak_counts", "n_peaks"])
        for k, s in enumerate(scans, 1):
            writer.writerow([k, repr(s["time_ms"] / 60000), s["tic"], repr(s["base_mz"]),
                             s["base_abundance"], len(s["mz"])])
    with open(output / "spectra.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["scan", "time_min", "mz", "abundance_counts"])
        for k, s in enumerate(scans, 1):
            t = repr(s["time_ms"] / 60000)
            for mz, ab in zip(s["mz"], s["abundance"]):
                writer.writerow([k, t, repr(mz), ab])
    (output / "metadata.json").write_text(
        json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("source", help="DATA.MS file")
    parser.add_argument("--output", help="output folder (scans.csv, spectra.csv, metadata)")
    parser.add_argument("--force", action="store_true", help="reuse an existing output folder")
    parser.add_argument("--max-bytes", type=int, default=SIZE_LIMIT, help="size limit")
    sys.stdout.reconfigure(encoding="utf-8")  # JSON on stdout is UTF-8, whatever the console
    args = parser.parse_args(argv)
    try:
        meta, scans = read_agilent_ms(args.source, args.max_bytes)
        if args.output:
            write_outputs(meta, scans, args.output, args.force)
            print(f"wrote scans.csv, spectra.csv and metadata.json to {args.output}")
        else:
            sys.stdout.reconfigure(encoding="utf-8")
            print(json.dumps(meta, indent=2, ensure_ascii=False))
    except (ValueError, OSError, struct.error) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
