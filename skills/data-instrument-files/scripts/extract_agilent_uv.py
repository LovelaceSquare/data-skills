# SPDX-License-Identifier: MIT
"""Extract the spectra of an Agilent ChemStation diode-array file (DAD1.UV, version 131).

Writes a tidy CSV with one row per (time, wavelength) observation and
``metadata.json``. Absorbance = raw integer x scale factor from the header (mAU).

Layout found in the samples (offsets in bytes):
  * 0x000: length byte 3 + "131"; 0x146: UTF-16 "131"; 0x15b: "LC DATA FILE";
    0x35a sample, 0x758 operator, 0x957 date, 0x9bc module, 0xa0e method,
    0xc15 units, 0xc40 signal description, 0xfd7 vial (length-prefixed UTF-16LE).
  * 0x104: big-endian int32, offset where the spectrum records end.
  * 0x118: big-endian uint16, number of spectrum records.
  * 0xc0d: big-endian float64, scale factor.
  * 0x1000..end of records: little-endian records, each a 22-byte header
    (u16 tag 0x43, u16 record length, u32 time ms, u16 first/last wavelength and
    step in 1/20 nm, u16 field, mostly 80/81 in the samples (meaning
    unknown, kept in the index check), u16 4, u16 0, u16 0) followed by one int16
    delta per wavelength; -32768 escapes a little-endian int32 absolute value.
  * then an index block: u16 0x44, u32 block length, and one 10-byte entry per
    record (u32 record start offset, u32 time ms, u16 counter); zero padding to the end.

Author: Ada for Adrián Gómez Sánchez / Lovelace's Square
Date: 2026-11-27
Licence: MIT
Version: 0.1.0
Basis: own reverse engineering from the bytes of the two DAD1.UV samples of
zenodo-15523022 (HPLC-DAD .D folders), checked against the DAD1A-E.ch signals
recorded in the same runs.
"""
import argparse
import csv
import hashlib
import json
import struct
import sys
from pathlib import Path

SIZE_LIMIT = 1024 * 1024 * 1024
RECORDS_START = 0x1000
RECORD_TAG = 0x43
INDEX_TAG = 0x44
STRING_FIELDS = {
    "file_type": 0x15B,
    "sample_name": 0x35A,
    "operator": 0x758,
    "acquisition_date": 0x957,
    "module": 0x9BC,
    "method": 0xA0E,
    "units": 0xC15,
    "signal_description": 0xC40,
    "vial": 0xFD7,
}


def _pstring(buf, offset):
    length = buf[offset]
    raw = buf[offset + 1:offset + 1 + 2 * length]
    if len(raw) != 2 * length:
        raise ValueError(f"truncated header string at 0x{offset:x}")
    return raw.decode("utf-16-le").strip("\x00").strip()


def parse_uv_bytes(buf, label="<bytes>"):
    """Returns (metadata, spectra) with spectra = list of (time_ms, wavelengths_nm, raw)."""
    if len(buf) < RECORDS_START or buf[:4] != b"\x03131":
        raise ValueError(f"{label}: not an Agilent DAD .UV v131 file (bad signature)")
    if _pstring(buf, 0x146) != "131":
        raise ValueError(f"{label}: unsupported .UV version")
    meta = {name: _pstring(buf, off) for name, off in STRING_FIELDS.items()}
    if meta["file_type"] != "LC DATA FILE":
        raise ValueError(f"{label}: unexpected file type {meta['file_type']!r}")
    (records_end,) = struct.unpack_from(">i", buf, 0x104)
    (n_records,) = struct.unpack_from(">H", buf, 0x118)
    (scale,) = struct.unpack_from(">d", buf, 0xC0D)
    if not RECORDS_START < records_end <= len(buf):
        raise ValueError(f"{label}: records end 0x{records_end:x} is outside the file "
                         f"({len(buf)} bytes, truncated?)")
    spectra, starts, pos = [], [], RECORDS_START
    while pos < records_end:
        if pos + 22 > records_end:
            raise ValueError(f"{label}: record header cut at 0x{pos:x}")
        tag, length, time_ms, w0, w1, wstep, counter = struct.unpack_from("<HHIHHHH", buf, pos)
        if tag != RECORD_TAG or length < 22 or pos + length > records_end:
            raise ValueError(f"{label}: unexpected record (tag {tag}, length {length}) "
                             f"at 0x{pos:x}")
        if wstep == 0 or w1 < w0 or (w1 - w0) % wstep:
            raise ValueError(f"{label}: incoherent wavelength range at 0x{pos:x}")
        n_wl = (w1 - w0) // wstep + 1
        values, cur, j, stop = [], 0, pos + 22, pos + length
        while j < stop:
            (delta,) = struct.unpack_from("<h", buf, j)
            j += 2
            if delta == -32768:
                (cur,) = struct.unpack_from("<i", buf, j)
                j += 4
            else:
                cur += delta
            values.append(cur)
        if j != stop or len(values) != n_wl:
            raise ValueError(f"{label}: record at 0x{pos:x} has {len(values)} values, "
                             f"expected {n_wl}")
        wavelengths = [(w0 + k * wstep) / 20.0 for k in range(n_wl)]
        spectra.append((time_ms, wavelengths, values, counter))
        starts.append(pos)
        pos = stop
    if len(spectra) != n_records:
        raise ValueError(f"{label}: {len(spectra)} records decoded, header says {n_records}")
    index_ok = _check_index(buf, records_end, spectra, starts)
    meta.update({
        "format": "Agilent ChemStation DAD .UV",
        "version": "131",
        "scale_factor": scale,
        "n_spectra": n_records,
        "records_end_offset": records_end,
        "index_matches_records": index_ok,
        "first_time_ms": spectra[0][0],
        "last_time_ms": spectra[-1][0],
        "wavelength_ranges_nm": sorted({(s[1][0], s[1][-1], s[1][1] - s[1][0]
                                         if len(s[1]) > 1 else 0.0) for s in spectra}),
        "n_observations": sum(len(s[2]) for s in spectra),
    })
    return meta, spectra


def _check_index(buf, start, spectra, starts):
    """The index block after the records repeats start offset, time and counter."""
    if start + 6 > len(buf):
        return False
    tag, length = struct.unpack_from("<HI", buf, start)
    if tag != INDEX_TAG or start + length > len(buf) or (length - 6) % 10:
        return False
    if (length - 6) // 10 != len(spectra) or any(buf[start + length:]):
        return False
    for k, (spectrum, offset) in enumerate(zip(spectra, starts)):
        entry = struct.unpack_from("<IIH", buf, start + 6 + 10 * k)
        if entry != (offset, spectrum[0], spectrum[3]):
            return False
    return True


def read_agilent_uv(source, size_limit=SIZE_LIMIT):
    source = Path(source)
    size = source.stat().st_size
    if size > size_limit:
        raise ValueError(f"{source.name} is {size} bytes, above the limit of {size_limit}")
    buf = source.read_bytes()
    meta, spectra = parse_uv_bytes(buf, source.name)
    meta = dict({"source_file": source.name,
                 "source_sha256": hashlib.sha256(buf).hexdigest(),
                 "source_size": size}, **meta)
    return meta, spectra


def write_outputs(meta, spectra, output, force=False):
    output = Path(output)
    if output.exists() and not force:
        raise ValueError(f"{output} already exists (use --force to reuse it)")
    output.mkdir(parents=True, exist_ok=True)
    scale, unit = meta["scale_factor"], meta["units"] or "unknown"
    with open(output / "spectra.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["time_min", "wavelength_nm", f"absorbance_{unit}"])
        for time_ms, wavelengths, values, _counter in spectra:
            t = repr(time_ms / 60000.0)
            for wl, raw in zip(wavelengths, values):
                writer.writerow([t, repr(wl), repr(raw * scale)])
    (output / "metadata.json").write_text(
        json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    parser.add_argument("source", help="DAD1.UV file")
    parser.add_argument("--output", help="output folder (spectra.csv + metadata.json)")
    parser.add_argument("--force", action="store_true", help="reuse an existing output folder")
    parser.add_argument("--max-bytes", type=int, default=SIZE_LIMIT, help="size limit")
    sys.stdout.reconfigure(encoding="utf-8")  # JSON on stdout is UTF-8, whatever the console
    args = parser.parse_args(argv)
    try:
        meta, spectra = read_agilent_uv(args.source, args.max_bytes)
        if args.output:
            write_outputs(meta, spectra, args.output, args.force)
            print(f"wrote spectra.csv and metadata.json to {args.output}")
        else:
            sys.stdout.reconfigure(encoding="utf-8")
            print(json.dumps(meta, indent=2, ensure_ascii=False))
    except (ValueError, OSError, struct.error) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
