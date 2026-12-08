# SPDX-License-Identifier: MIT
"""Inspect a Waters MassLynx .raw folder (MRM / SIR function) and extract its signal.

Reads the folder structure, the text metadata (_HEADER.TXT, _extern.inf, _INLET.INF),
the function table (_FUNCTNS.INF), the channel names (_FUNCnnn.CMP), cone voltage and
collision energy per channel (_FUNCnnn.EE), the scan index (_FUNCnnn.IDX), the packed
intensities (_FUNCnnn.DAT) and the per-scan status block (_FUNCnnn.STS).

Author: Ada for Adrián Gómez Sánchez / Lovelace's Square
Date: 2026-11-27 · Licence: MIT · Version: 0.1.0

Reverse-engineering basis (own work, from bytes and paired exports only):
zenodo-10807654 gp_lung_01/02/03.raw (Xevo TQ Absolute, DESI MRM imaging, ES-), each
with the MassLynx export imaging/Analyte 1.txt and the dataset ion_library.txt.

Layout as decoded here (little-endian):
* _FUNCTNS.INF: 416-byte records, one per function. u16 @0 = 0x2d29 (the only
  function type seen), u8 @0x17 = channel count, 32 x f32 dwell (s) @0x20,
  32 x f32 precursor m/z @0xA0, 32 x f32 product m/z @0x120.
* _FUNCnnn.IDX: 22 bytes per scan, <IIffHHH: DAT byte offset, packed word
  (low 22 bits = points in scan, high bits = 0x08000000 flags), TIC (f32),
  retention time in minutes (f32), base-peak intensity (u16), two u16 kept raw.
* _FUNCnnn.DAT: one u32 per point; intensity = (v & 0x3FFFFF) * 2 ** ((v >> 22) - 21).
  Checked against Analyte 1.txt for every point of the three runs (the export is
  rounded to integers) and against the IDX TIC of every scan.
* _FUNCnnn.CMP: u32 1, u32 n, then n x 1024-byte records (u32 id, NUL-terminated
  name), 4 trailing bytes.
* _FUNCnnn.EE and _FUNCnnn.STS: u16 header size, u16 1, u16 record size,
  u16 descriptor count; 0x30-byte descriptors from 0x20
  (u16 id, u16 type 0=u8 1=i16 2=i32 3=f32, u16 offset, 26-byte name, u32 size @0x20);
  then fixed-size records. STS "Aim X/Y Position" equal the export x/y columns.

Only single-function MRM files with this layout are accepted; anything else is
rejected instead of guessed. Importing is not preprocessing: values are written raw,
in scan order, without smoothing, spike removal or baseline correction.
"""
import argparse
import csv
import hashlib
import json
import struct
import sys
from pathlib import Path

SIZE_LIMIT = 2 * 1024 ** 3
FUNCTION_RECORD = 416
FUNCTION_TYPE_MRM = 0x2D29
IDX_RECORD = struct.Struct("<IIffHHH")
POINTS_MASK = 0x3FFFFF
IDX_FLAGS = 0x08000000
MANTISSA_MASK = 0x3FFFFF
EXPONENT_BIAS = 21
TIC_TOLERANCE = 1e-4
STATUS_TYPES = {0: "B", 1: "h", 2: "i", 3: "f"}
REQUIRED = ("_FUNCTNS.INF", "_HEADER.TXT", "_FUNC001.IDX", "_FUNC001.DAT")


def _sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _text(path):
    return path.read_bytes().decode("latin-1")


def parse_header_txt(text):
    """`$$ Key: value` lines of _HEADER.TXT, in file order."""
    header = {}
    for line in text.splitlines():
        if not line.startswith("$$ "):
            continue
        key, sep, value = line[3:].partition(":")
        if sep:
            header[key.strip()] = value.strip()
    return header


def parse_extern_inf(text):
    """Section -> {key: value} for the tab-separated lines of _extern.inf."""
    sections, current = {}, "preamble"
    for raw in text.splitlines():
        line = raw.rstrip()
        if not line.strip():
            continue
        if "\t" not in line:
            if line.startswith("[") and line.endswith("]"):
                current = line[1:-1]
            elif line.endswith(":") or line.startswith("Instrument Parameters"):
                current = line.rstrip(":").strip()
            else:
                sections.setdefault(current, {}).setdefault("_lines", []).append(line.strip())
            continue
        key, _, value = line.partition("\t")
        sections.setdefault(current, {})[key.strip()] = value.strip("\t ").replace("\t", " | ")
    return sections


def _descriptors(data, label):
    """Shared EE / STS layout: header + 0x30-byte parameter descriptors."""
    if len(data) < 8:
        raise ValueError(f"{label} is truncated ({len(data)} bytes)")
    header_size, one, count_or_size, ndesc = struct.unpack_from("<4H", data, 0)
    if one != 1 or header_size != 0x20 + 0x30 * ndesc or len(data) < header_size:
        raise ValueError(f"{label}: unsupported header {header_size}/{one}/{ndesc}")
    params = []
    for k in range(ndesc):
        base = 0x20 + 0x30 * k
        ident, kind, offset = struct.unpack_from("<3H", data, base)
        name = data[base + 6:base + 32].split(b"\0")[0].decode("latin-1")
        size = struct.unpack_from("<I", data, base + 0x20)[0]
        if kind not in STATUS_TYPES or struct.calcsize(STATUS_TYPES[kind]) != size:
            raise ValueError(f"{label}: unknown parameter type {kind}/{size} for {name!r}")
        params.append({"id": ident, "name": name, "type": STATUS_TYPES[kind],
                       "offset": offset, "size": size})
    return header_size, count_or_size, params


def parse_functions(data):
    if not data or len(data) % FUNCTION_RECORD:
        raise ValueError(f"_FUNCTNS.INF size {len(data)} is not a multiple of {FUNCTION_RECORD}")
    count = len(data) // FUNCTION_RECORD
    if count != 1:
        raise ValueError(f"{count} functions found; only single-function files are verified")
    kind = struct.unpack_from("<H", data, 0)[0]
    if kind != FUNCTION_TYPE_MRM:
        raise ValueError(f"function type 0x{kind:04x} is not the verified MRM type 0x2d29")
    channels = data[0x17]
    if not 1 <= channels <= 32:
        raise ValueError(f"channel count {channels} outside 1..32")
    dwell = struct.unpack_from("<32f", data, 0x20)[:channels]
    precursor = struct.unpack_from("<32f", data, 0xA0)[:channels]
    product = struct.unpack_from("<32f", data, 0x120)[:channels]
    return {"function_type": f"0x{kind:04x}", "channels": channels,
            "dwell_s": [round(v, 6) for v in dwell],
            "precursor_mz": [round(v, 4) for v in precursor],
            "product_mz": [round(v, 4) for v in product]}


def parse_cmp(data, channels):
    if len(data) != 8 + channels * 1024 + 4:
        raise ValueError(f"_FUNC001.CMP size {len(data)} does not fit {channels} channels")
    version, count = struct.unpack_from("<2I", data, 0)
    if version != 1 or count != channels:
        raise ValueError(f"_FUNC001.CMP header {version}/{count} does not match")
    return [data[8 + i * 1024 + 4:8 + (i + 1) * 1024].split(b"\0")[0].decode("latin-1")
            for i in range(channels)]


def parse_ee(data, channels):
    header_size, width, params = _descriptors(data, "_FUNC001.EE")
    if width < max(p["offset"] + p["size"] for p in params):
        raise ValueError(f"_FUNC001.EE record size {width} is smaller than its parameters")
    records = channels
    if len(data) != header_size + records * width:
        raise ValueError("_FUNC001.EE size does not match one record per channel")
    rows = []
    for i in range(records):
        base = header_size + i * width
        rows.append({p["name"]: struct.unpack_from("<" + p["type"], data, base + p["offset"])[0]
                     for p in params})
    return rows


def decode_point(word):
    """Packed DAT word -> intensity (22-bit mantissa, exponent above it, bias 21)."""
    return (word & MANTISSA_MASK) * 2.0 ** ((word >> 22) - EXPONENT_BIAS)


def read_ion_library(path):
    rows = []
    with Path(path).open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            rows.append({k.strip(): (v or "").strip() for k, v in row.items()})
    return rows


def match_library(channels, library):
    for channel in channels:
        hits = [r for r in library
                if abs(float(r["precursor_mz"]) - channel["precursor_mz"]) < 0.051
                and abs(float(r["product_mz"]) - channel["product_mz"]) < 0.051]
        channel["ion_library_match"] = hits[0]["transition_id"] if hits else None


def read_waters_raw(source, max_bytes=SIZE_LIMIT, ion_library=None):
    """Return (metadata, scans, points) for a single-function MRM .raw folder.

    scans: one dict per scan (IDX + STS aim position); points: tidy rows
    (scan, time_min, channel, compound, precursor_mz, product_mz, intensity).
    """
    folder = Path(source)
    if not folder.is_dir():
        raise ValueError(f"{folder} is not a MassLynx .raw folder")
    missing = [name for name in REQUIRED if not (folder / name).is_file()]
    if missing:
        raise ValueError(f"{folder.name}: missing {', '.join(missing)}")
    files = sorted(p for p in folder.rglob("*") if p.is_file())
    total = sum(p.stat().st_size for p in files)
    if total > max_bytes:
        raise ValueError(f"folder holds {total} bytes, above the {max_bytes}-byte limit")

    function = parse_functions((folder / "_FUNCTNS.INF").read_bytes())
    nch = function["channels"]
    names = [f"channel {i + 1}" for i in range(nch)]
    if (folder / "_FUNC001.CMP").is_file():
        names = parse_cmp((folder / "_FUNC001.CMP").read_bytes(), nch)
    energies = []
    if (folder / "_FUNC001.EE").is_file():
        energies = parse_ee((folder / "_FUNC001.EE").read_bytes(), nch)

    idx = (folder / "_FUNC001.IDX").read_bytes()
    dat = (folder / "_FUNC001.DAT").read_bytes()
    if not idx or len(idx) % IDX_RECORD.size:
        raise ValueError(f"_FUNC001.IDX size {len(idx)} is not a multiple of 22 (truncated?)")
    nscans = len(idx) // IDX_RECORD.size
    if len(dat) != nscans * nch * 4:
        raise ValueError(f"_FUNC001.DAT holds {len(dat)} bytes, expected {nscans * nch * 4} "
                         f"({nscans} scans x {nch} channels x 4)")
    words = struct.unpack(f"<{nscans * nch}I", dat)

    status_rows, status_params = None, []
    if (folder / "_FUNC001.STS").is_file():
        sts = (folder / "_FUNC001.STS").read_bytes()
        header_size, width, status_params = _descriptors(sts, "_FUNC001.STS")
        if len(sts) != header_size + nscans * width:
            raise ValueError("_FUNC001.STS size does not match the scan count")
        wanted = [p for p in status_params if p["name"] in ("Aim X Position", "Aim Y Position")]
        status_rows = []
        for i in range(nscans):
            base = header_size + i * width
            status_rows.append([struct.unpack_from("<" + p["type"], sts, base + p["offset"])[0]
                                for p in wanted])

    channels = []
    for i in range(nch):
        channel = {"channel": i + 1, "compound": names[i],
                   "precursor_mz": function["precursor_mz"][i],
                   "product_mz": function["product_mz"][i], "dwell_s": function["dwell_s"][i]}
        if energies:
            channel.update({k.lower().replace(" ", "_"): v for k, v in energies[i].items()})
        channels.append(channel)
    if ion_library:
        match_library(channels, read_ion_library(ion_library))

    scans, points, worst = [], [], 0.0
    for i in range(nscans):
        offset, packed, tic, rt, base_peak, extra1, extra2 = IDX_RECORD.unpack_from(idx, i * 22)
        if (offset != i * nch * 4 or packed & POINTS_MASK != nch
                or packed & ~POINTS_MASK != IDX_FLAGS):
            raise ValueError(f"scan {i + 1}: IDX entry (offset {offset}, word 0x{packed:08x}) "
                             "does not match the verified layout")
        values = [decode_point(w) for w in words[i * nch:(i + 1) * nch]]
        diff = abs(sum(values) - tic) / max(abs(tic), 1.0)
        if diff > TIC_TOLERANCE:
            raise ValueError(f"scan {i + 1}: decoded sum {sum(values)} differs from IDX TIC {tic}")
        worst = max(worst, diff)
        scan = {"scan": i + 1, "time_min": rt, "tic": tic, "base_peak": base_peak,
                "idx_word5": extra1, "idx_word6": extra2}
        if status_rows is not None and len(status_rows[i]) == 2:
            scan["aim_x_position"], scan["aim_y_position"] = status_rows[i]
        scans.append(scan)
        for c, value in zip(channels, values):
            points.append((i + 1, rt, c["channel"], c["compound"], c["precursor_mz"],
                           c["product_mz"], value))

    header_path = folder / "_HEADER.TXT"
    metadata = {
        "format": "Waters MassLynx .raw (single MRM function)",
        "reader": "extract_waters_raw.py 0.1.0",
        "source_file": folder.name,
        "files": [{"path": p.relative_to(folder).as_posix(), "bytes": p.stat().st_size,
                   "sha256": _sha256(p)} for p in files],
        "header": parse_header_txt(_text(header_path)),
        "extern": (parse_extern_inf(_text(folder / "_extern.inf"))
                   if (folder / "_extern.inf").is_file() else {}),
        "inlet": (_text(folder / "_INLET.INF").strip()
                  if (folder / "_INLET.INF").is_file() else None),
        "function": {k: v for k, v in function.items() if k == "function_type"},
        "channels": channels,
        "n_functions": 1, "n_channels": nch, "n_scans": nscans, "n_points": len(points),
        "time_range_min": [scans[0]["time_min"], scans[-1]["time_min"]] if scans else None,
        "status_parameters": [{k: p[k] for k in ("id", "name", "type", "offset")}
                              for p in status_params],
        "decoding": {"intensity": "(v & 0x3FFFFF) * 2**((v >> 22) - 21)",
                     "max_relative_diff_sum_vs_idx_tic": worst},
        "units": {"time": "min (IDX f32)", "mz": "m/z (f32, rounded to 4 decimals)",
                  "intensity": "as stored by MassLynx (no unit in the file; equals the "
                               "imaging export)", "dwell": "s",
                  "aim_position": "as stored in STS (same numbers as the export x/y)"},
    }
    if ion_library:
        metadata["ion_library"] = {"file": Path(ion_library).name,
                                   "sha256": _sha256(Path(ion_library))}
    return metadata, scans, points


def write_outputs(output, metadata, scans, points):
    with (output / "scans.csv").open("x", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        has_aim = bool(scans) and "aim_x_position" in scans[0]
        extra = ["aim_x_position", "aim_y_position"] if has_aim else []
        writer.writerow(["scan", "time_min", "tic", "base_peak", "idx_word5", "idx_word6", *extra])
        for s in scans:
            writer.writerow([s["scan"], repr(s["time_min"]), repr(s["tic"]), s["base_peak"],
                             s["idx_word5"], s["idx_word6"], *(repr(s[k]) for k in extra)])
    with (output / "mrm.csv").open("x", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["scan", "time_min", "channel", "compound", "precursor_mz",
                         "product_mz", "intensity_raw"])
        for scan, rt, channel, name, q1, q3, value in points:
            writer.writerow([scan, repr(rt), channel, name, q1, q3, repr(value)])
    with (output / "metadata.json").open("x", encoding="utf-8") as handle:
        json.dump(metadata, handle, indent=2, ensure_ascii=False)
        handle.write("\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("source", type=Path, help="MassLynx .raw folder")
    parser.add_argument("--output", type=Path, help="folder for scans.csv, mrm.csv, metadata.json")
    parser.add_argument("--force", action="store_true", help="reuse an existing output folder")
    parser.add_argument("--max-bytes", type=int, default=SIZE_LIMIT)
    parser.add_argument("--ion-library", type=Path, help="tab-separated transition list "
                        "(transition_id, precursor_mz, product_mz, ...) to cross-check")
    args = parser.parse_args(argv)
    try:
        metadata, scans, points = read_waters_raw(args.source, args.max_bytes, args.ion_library)
        if args.output is None:
            sys.stdout.reconfigure(encoding="utf-8")
            json.dump(metadata, sys.stdout, indent=2, ensure_ascii=False)
            sys.stdout.write("\n")
            return 0
        if args.output.exists() and not args.force:
            raise ValueError(f"{args.output} exists; use --force to reuse it")
        args.output.mkdir(parents=True, exist_ok=True)
        for name in ("scans.csv", "mrm.csv", "metadata.json"):
            if args.force and (args.output / name).exists():
                (args.output / name).unlink()
        write_outputs(args.output, metadata, scans, points)
    except (ValueError, OSError, struct.error, UnicodeDecodeError) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")
    print(f"{metadata['n_scans']} scans x {metadata['n_channels']} channels -> {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
