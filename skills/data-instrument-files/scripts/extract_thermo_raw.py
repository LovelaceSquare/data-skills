# SPDX-License-Identifier: MIT
"""Read Thermo/Finnigan .raw files: scan index (TIC chromatogram) and centroid spectra.

Supported, all with the "01 A1 'Finnigan'" signature:
  * file version 66 (u32 at 0x24) with 16-byte centroid packets (index packet
    type 2): scan index and spectra, verified point by point against the
    AIA/netCDF exports BJ.CDF and CW.CDF (Zenodo 10.5281/zenodo.4971439).
  * file version 57 with 8-byte packets (type 1): scan index and spectra,
    checked for internal consistency only (no paired export, 4-AIGLEb.RAW).
  * any other packet type of a version 57/66 file (e.g. Orbitrap profile
    packets, type 21): scan index only; spectra are refused, not guessed.
Other versions are rejected.

Author: Ada for Adrián Gómez Sánchez / Lovelace's Square, 2026-11-27.
Licence: MIT. Version: 0.1.0.
Basis: reverse engineering of the sample bytes only (BJ.raw, CW.raw with
their CDF exports; 4-AIGLEb.RAW; two Q Exactive files of Zenodo 15477095).
No vendor library, documentation or third-party reader was used. Layout
found (little-endian):
  file header  0x00 01 A1 + UTF-16 "Finnigan"; 0x24 u32 version;
               0x28 FILETIME; 0x30 and 0x62 UTF-16 text (50 bytes each);
               0x98 FILETIME; 0xA0 UTF-16 text.
  pointers     v66: u64 data address D, then u64 run-header address R 16
               bytes later; v57: u32 D and u32 R 20 bytes later. Their
               position varies with earlier strings, so they are located by
               search and accepted only when the run header points back:
               v66 R+0x1CF8 == D and R+0x1D30 == R (index address R+0x1CF0);
               v57 R+0x20 == D and R+0x1CE4 == R (index address R+0x1C).
  run header   R+8 u32 first scan, R+12 u32 last scan; R+0x30..0x57 five
               doubles (largest TIC, low mass, high mass, start and end time,
               minutes).
  scan index   v66: 88-byte records (+4 u32 0-based index, +8 i32 event,
               +72 u64 data offset); v57: 72-byte records (+0 u32 data
               offset). Both: +12 u32 scan number, +16 u32 packet type,
               +20 u32 count, +24 six doubles (time min, TIC, base-peak
               intensity, base-peak m/z, low m/z, high m/z).
  packet v66/2 16 bytes: u8 flags, u24 intensity, 6 bytes = upper 6 bytes of
               an IEEE double m/z, u16 0, u32 scan number.
  packet v57/1 8 bytes: u8 flags, u24 intensity, u16 m/z integer part,
               u16 m/z fraction (/65536). Flag bit 0x80 means the stored
               intensity is in units of 256 (its low byte was dropped).
"""
import argparse
import datetime
import hashlib
import json
import struct
import sys
from pathlib import Path

SIGNATURE = b"\x01\xa1" + "Finnigan".encode("utf-16-le")
SIZE_LIMIT = 2 * 1024 ** 3
SEARCH_LIMIT = 0x10000  # the address block sits in the first 64 KiB
LAYOUTS = {
    # version: pointer width, gap D->R, R+offsets (data, self, index), record size
    66: {"ptr": "<Q", "gap": 16, "data": 0x1CF8, "self": 0x1D30, "index": 0x1CF0, "rec": 88},
    57: {"ptr": "<I", "gap": 20, "data": 0x20, "self": 0x1CE4, "index": 0x1C, "rec": 72},
}
# (version, packet type) -> bytes per point
PACKETS = {(66, 2): 16, (57, 1): 8}
SCAN_FIELDS = ("time_min", "tic", "base_peak_intensity", "base_peak_mz", "low_mz", "high_mz")


def _filetime(raw):
    ticks = struct.unpack("<Q", raw)[0]
    if ticks == 0:
        return None
    moment = datetime.datetime(1601, 1, 1, tzinfo=datetime.UTC)
    return (moment + datetime.timedelta(microseconds=ticks // 10)).isoformat()


def _text(raw):
    return raw.decode("utf-16-le", "replace").split("\x00", 1)[0]


def _need(data, end, what):
    if end > len(data):
        raise ValueError(f"file truncated: {what} ends at byte {end}, file has {len(data)}")


def _locate(data, version):
    """Find (data, run header, index) addresses validated by back-pointers."""
    lay = LAYOUTS[version]
    size = struct.calcsize(lay["ptr"])
    span = max(lay["data"], lay["self"], lay["index"]) + size
    found = set()
    for pos in range(0x400, min(len(data), SEARCH_LIMIT) - lay["gap"] - size, 2):
        start = struct.unpack_from(lay["ptr"], data, pos)[0]
        run = struct.unpack_from(lay["ptr"], data, pos + lay["gap"])[0]
        if not (0x400 <= start < run and run + span <= len(data)):
            continue
        if (struct.unpack_from(lay["ptr"], data, run + lay["data"])[0] == start
                and struct.unpack_from(lay["ptr"], data, run + lay["self"])[0] == run):
            found.add((start, run, struct.unpack_from(lay["ptr"], data, run + lay["index"])[0]))
    if len(found) != 1:
        raise ValueError("could not locate a unique, self-consistent run header "
                         f"({len(found)} candidates); file truncated or unknown layout")
    return found.pop()


def _scan_index(data, version, index, first, last):
    lay = LAYOUTS[version]
    count = last - first + 1
    if count <= 0 or count > 10_000_000:
        raise ValueError(f"implausible scan range {first}..{last} in run header")
    _need(data, index + lay["rec"] * count, "scan index")
    scans = []
    for i in range(count):
        rec = index + lay["rec"] * i
        number, ptype, size = struct.unpack_from("<3I", data, rec + 12)
        values = struct.unpack_from("<6d", data, rec + 24)
        if version == 66:
            position, event = struct.unpack_from("<Ii", data, rec + 4)
            offset = struct.unpack_from("<Q", data, rec + 72)[0]
            if position != i:
                raise ValueError(f"scan index record {i} carries position {position}")
        else:
            event, offset = None, struct.unpack_from("<I", data, rec)[0]
        if number != first + i:
            raise ValueError(f"scan index record {i} has scan number {number}, "
                             f"expected {first + i}")
        scan = {"scan": number, **dict(zip(SCAN_FIELDS, values)), "packet_type": ptype,
                "count": size, "offset": offset}
        if event is not None:
            scan["event"] = event
        scans.append(scan)
    return scans


def _decode_points(data, version, start, scans):
    width = PACKETS[(version, scans[0]["packet_type"])]
    points = []
    for scan in scans:
        begin = start + scan["offset"]
        chunk = data[begin:begin + width * scan["count"]]
        number = scan["scan"]
        if version == 66:
            for head, mz6, zero, owner in struct.iter_unpack("<I6sHI", chunk):
                if head & 0xFF or zero or owner != number:
                    raise ValueError(f"scan {number}: packet with unverified flags/fields "
                                     f"(flags {head & 0xFF}, pad {zero}, scan {owner})")
                points.append((number, struct.unpack("<d", b"\0\0" + mz6)[0], head >> 8, 0))
        else:
            for head, whole, frac in struct.iter_unpack("<IHH", chunk):
                flags, value = head & 0xFF, head >> 8
                if flags & 0x80:
                    value *= 256
                points.append((number, whole + frac / 65536, value, flags))
    return points


def read_thermo_raw(source, spectra=True, max_bytes=SIZE_LIMIT):
    """Read a Finnigan .raw file.

    Parameters
    ----------
    source : path-like
        The .raw file.
    spectra : bool
        Decode the peak packets as well as the scan index.
    max_bytes : int
        Refuse larger files.

    Returns
    -------
    metadata : dict
    scans : list[dict]
        One per scan, in file order: scan, time_min, tic, base_peak_intensity,
        base_peak_mz, low_mz, high_mz, packet_type, count, offset (and event
        for version 66).
    points : list[tuple] or None
        (scan, mz, intensity, flags) per centroid, in file order; None when
        spectra were not requested or the packet type is not supported.

    Examples
    --------
    >>> meta, scans, points = read_thermo_raw("BJ.raw")   # doctest: +SKIP
    >>> len(scans), len(points)                            # doctest: +SKIP
    (4541, 1588314)
    """
    path = Path(source)
    size = path.stat().st_size
    if size > max_bytes:
        raise ValueError(f"file is {size} bytes, above the {max_bytes}-byte limit")
    data = path.read_bytes()
    if len(data) < 0x400 or not data.startswith(SIGNATURE):
        raise ValueError("not a Finnigan .raw file (missing 01 A1 'Finnigan' signature)")
    version = struct.unpack_from("<I", data, 0x24)[0]
    if version not in LAYOUTS:
        raise ValueError(f"unsupported Finnigan file version {version} (supported: 57, 66)")
    start, run, index = _locate(data, version)
    first, last = struct.unpack_from("<II", data, run + 8)
    head = struct.unpack_from("<5d", data, run + 0x30)
    scans = _scan_index(data, version, index, first, last)
    types = sorted({s["packet_type"] for s in scans})
    width = PACKETS.get((version, types[0])) if len(types) == 1 else None
    unit = width or 1  # unsupported packets: the count field is a byte size
    offset = 0
    for scan in scans:
        if scan["offset"] != offset:
            raise ValueError(f"scan {scan['scan']}: data offset {scan['offset']} "
                             f"breaks the contiguous packet stream (expected {offset})")
        offset += scan["count"] * unit
    if start + offset != run:
        raise ValueError(f"packet stream ends at {start + offset}, run header at {run}")
    metadata = {
        "source_file": path.name,
        "source_sha256": hashlib.sha256(data).hexdigest(),
        "source_bytes": len(data),
        "format": "Thermo/Finnigan .raw",
        "file_version": version,
        "header": {
            "filetime_0x28_utc": _filetime(data[0x28:0x30]),
            "text_0x30": _text(data[0x30:0x62]),
            "text_0x62": _text(data[0x62:0x94]),
            "filetime_0x98_utc": _filetime(data[0x98:0xA0]),
            "text_0xa0": _text(data[0xA0:0xD2]),
        },
        "addresses": {"packets": start, "run_header": run, "scan_index": index},
        "run_header": {
            "first_scan": first, "last_scan": last,
            "max_tic": head[0], "low_mass": head[1], "high_mass": head[2],
            "start_time_min": head[3], "end_time_min": head[4],
        },
        "scan_count": len(scans),
        "packet_types": types,
        "units": {"time": "min", "mz": "m/z (Th)", "intensity": "counts as stored"},
    }
    points = None
    if width is None:
        metadata["spectra"] = (f"not decoded: packet type(s) {types} of version {version} "
                               "are not verified (only the scan index is read)")
    elif spectra:
        points = _decode_points(data, version, start, scans)
        metadata["point_count"] = len(points)
        metadata["spectra"] = "centroid packets decoded"
        if version == 57:
            metadata["intensity_note"] = ("flag bit 0x80: stored value is in units of 256 and "
                                          "was multiplied by 256; flags column keeps the raw byte")
    else:
        metadata["spectra"] = "not requested"
    return metadata, scans, points


def write_outputs(folder, metadata, scans, points, force=False):
    """Write metadata.json, scans.csv and (when decoded) spectra.csv."""
    if folder.exists() and not force:
        raise ValueError(f"output folder {folder} already exists (use --force)")
    folder.mkdir(parents=True, exist_ok=True)
    mode = "w" if force else "x"
    with (folder / "scans.csv").open(mode, encoding="utf-8", newline="") as out:
        extra = ",event" if "event" in scans[0] else ""
        out.write("scan,time_min,tic_counts,base_peak_intensity_counts,base_peak_mz,"
                  f"low_mz,high_mz,packet_type,count{extra}\n")
        for s in scans:
            tail = f",{s['event']}" if extra else ""
            out.write(f"{s['scan']},{s['time_min']!r},{s['tic']!r},{s['base_peak_intensity']!r},"
                      f"{s['base_peak_mz']!r},{s['low_mz']!r},{s['high_mz']!r},"
                      f"{s['packet_type']},{s['count']}{tail}\n")
    if points is not None:
        with (folder / "spectra.csv").open(mode, encoding="utf-8", newline="") as out:
            out.write("scan,mz,intensity_counts,flags\n")
            for scan, mz, value, flags in points:
                out.write(f"{scan},{mz!r},{value},{flags}\n")
    with (folder / "metadata.json").open(mode, encoding="utf-8") as out:
        out.write(json.dumps(metadata, ensure_ascii=False, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("source", type=Path)
    parser.add_argument("--output", type=Path,
                        help="folder for metadata.json, scans.csv and spectra.csv")
    parser.add_argument("--force", action="store_true", help="reuse an existing output folder")
    parser.add_argument("--no-spectra", action="store_true", help="read the scan index only")
    parser.add_argument("--max-bytes", type=int, default=SIZE_LIMIT, help="size limit")
    args = parser.parse_args()
    try:
        wants = args.output is not None and not args.no_spectra
        metadata, scans, points = read_thermo_raw(args.source, wants, args.max_bytes)
        if args.output is None:
            sys.stdout.write(json.dumps(metadata, ensure_ascii=False, indent=2) + "\n")
            return
        write_outputs(args.output, metadata, scans, points, args.force)
        if points is None and "not decoded" in metadata["spectra"]:
            sys.stderr.write(f"{parser.prog}: warning: {metadata['spectra']}\n")
    except (ValueError, OSError, struct.error) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
