# SPDX-License-Identifier: MIT
"""Inspect a SCIEX Analyst .wiff file (OLE2 compound file) and its .wiff.scan companion.

Reports the OLE2 tree (storages, streams, sizes), the readable metadata (software,
original path, instrument log, LC method run time, sample names, acquisition dates,
data file, acquisition method, vial), the experiments with their MRM transition list
(Q1/Q3, dwell, DP/EP/CE/CXP...) and the cycles of every sample. MRM intensities are
extracted only for the layout verified below; anything else is reported as structure.

Author: Ada for Adrián Gómez Sánchez / Lovelace's Square
Date: 2026-11-27 · Licence: MIT · Version: 0.2.0

Reverse-engineering basis (own work from the bytes; no SDK, no third-party reader):
four Analyst 1.6.2 files, QTRAP 5500, from zenodo-22807392 (4-HNE: 20 samples x 51
MRM; 15-HpETE: 24 samples x 38 MRM) and zenodo-12635820 (N-hydroxydecanamide
calibration: 31 samples x 5 MRM; "PO sample": 2 samples, two non-MRM experiments).
No vendor export of the signal is shipped with them, so the signal is verified only
internally: every decoded block must add up to the total stored in the sample index.

Layout as decoded here (little-endian; most streams start with a 32-byte header):
* OLE2 v3/v4, read with the minimal reader below (no olefile).
* /SampleSubtree/SampleTable: u16 @0x2a = n samples, n x 30-byte records from 0x2c
  (u16 sample number @+4, u32 Unix time @+18; UTC assumed).
* /SampleSubtree/Sample<n>/SampleDABE/DATA: u32 0x64 @0x20, then nine u16-length
  UTF-16 strings from 0x24 (name, -, -, data file, acquisition method, -, autosampler,
  rack, vial), then two f32 (10.0 and 1.0 here; meaning not verified).
* .../Experiment<e>/ExperimentHeader: u16 @0x5a + UTF-16 name, u16 scan-type code @0x7a
  (4 in every MRM file), u32 mass-range count @0xb0.
* .../Experiment<e>/MassRangeEx/MassRangeEx: u32 2 @0x20, u32 n parameters @0x24,
  records from 0x28: f32 Q1 (start), f32 stop (0 in MRM), f32 Q3 (step), f32 dwell ms,
  u32, u16-length UTF-16 name, then per parameter u16-length name, f32, f32, u32.
* Analyst QS 1.4.2 (pwiz Enolase_repeats_AQv1.4.2, 10 samples x 6 MRM) has no
  MassRangeEx: .../MassRange/MassRange holds the same records with u32 1 @0x20 and empty
  names. Its signal matches the ProteoWizard mzML of sample 1 exactly (6/6 SRM, TIC).
* /SampleSubtree/Sample<n>/Devices/Device_<k>/Channel: u16 n @0x24, then per channel
  u32, u16-length UTF-16 name and unit, f64 sampling rate (Hz), u16 column, f32, f32,
  i32. .../DevData: 32-byte header + rows of n f64 (one per channel); time = row / rate,
  from 0. DevRealTimeHeader u32 @0x20 = rows x n. Verified on pwiz PressureTrace1
  (pressure and pump flows, 6/6 traces identical to its mzML).
* /SampleSubtree/Sample<n>/Idx: 32-byte header, 54-byte records <IIdHd + 28 bytes:
  block offset, block size, time (ms), flag (0 = MRM), total of the block.
* .wiff.scan: u32 0x582 + 16 zero bytes; per sample a 24-byte header (u32 0x11111111,
  u32 0x582, u32 sample number, 12 zero bytes) followed by its contiguous blocks.
* MRM block: either N f32 (one per transition), or a run-length form whose first f32 is
  -(N + 0.01) and where any negative -(k + 0.01) stands for k zeros.

Importing is not preprocessing: intensities are written as stored, in file order.
"""
import argparse
import csv
import hashlib
import json
import re
import struct
import sys
from datetime import UTC, datetime
from pathlib import Path

SIZE_LIMIT = 4 * 1024 ** 3
SIGNATURE = b"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1"
FREE, END_OF_CHAIN = 0xFFFFFFFF, 0xFFFFFFFE
NO_STREAM = 0xFFFFFFFF
ENTRY_TYPES = {1: "storage", 2: "stream", 5: "root"}
SCAN_FILE_MAGIC = 0x582
SAMPLE_MAGIC = 0x11111111
SCAN_FILE_HEADER = 20
SAMPLE_HEADER = 24
IDX_HEADER = 32
IDX_RECORD = struct.Struct("<IIdHd")
IDX_RECORD_SIZE = 54
SAMPLE_RECORD = 30
SCAN_TYPE_MRM = 4
TIC_TOLERANCE = 1e-6
# Analyst 1.6/1.7 write MassRangeEx (version 2, named transitions); Analyst QS 1.4.2
# writes MassRange (version 1, empty names) with the same record layout.
MASS_RANGE_STREAMS = ("MassRangeEx/MassRangeEx", "MassRange/MassRange")
MASS_RANGE_VERSIONS = (1, 2)
DABE_FIELDS = ("sample_name", "field_2", "field_3", "data_file", "acquisition_method",
               "field_6", "autosampler", "rack_type", "vial")
UTF16_RUN = re.compile(rb"(?:[\x20-\x7e]\x00){4,}")
EXPERIMENT = re.compile(r"^/MethodSubtree/(Method\d+)/(DeviceMethod\d+)/(Period\d+)/"
                        r"(Experiment\d+)/ExperimentHeader$")


class CompoundFile:
    """Minimal read-only OLE2 / Compound File Binary reader (version 3 and 4)."""

    def __init__(self, data):
        if len(data) < 512 or data[:8] != SIGNATURE:
            raise ValueError("not an OLE2 compound file (signature d0 cf 11 e0 ...)")
        (_minor, major, order, sector_shift, mini_shift) = struct.unpack_from("<5H", data, 24)
        if order != 0xFFFE or (major, sector_shift) not in {(3, 9), (4, 12)} or mini_shift != 6:
            raise ValueError(f"unsupported OLE2 header (version {major}, shift {sector_shift})")
        (_dir_sectors, fat_sectors, first_dir, _transaction, cutoff, first_minifat,
         _minifat_sectors, first_difat, difat_sectors) = struct.unpack_from("<9I", data, 40)
        self.data = data
        self.sector_size = 1 << sector_shift
        self.cutoff = cutoff
        difat = list(struct.unpack_from("<109I", data, 76))
        sector, seen = first_difat, set()
        for _ in range(difat_sectors):
            if sector in seen or sector >= END_OF_CHAIN - 1:
                raise ValueError("corrupt DIFAT chain")
            seen.add(sector)
            words = struct.unpack_from(f"<{self.sector_size // 4}I", self._sector(sector))
            difat.extend(words[:-1])
            sector = words[-1]
        fat_ids = [s for s in difat if s != FREE][:fat_sectors]
        if len(fat_ids) != fat_sectors:
            raise ValueError("FAT sector count does not match the DIFAT")
        fat_bytes = b"".join(self._sector(s) for s in fat_ids)
        self.fat = struct.unpack(f"<{len(fat_bytes) // 4}I", fat_bytes)
        directory = self._chain(first_dir, self.fat, self.sector_size, self._sector)
        self.entries = [self._entry(directory, i) for i in range(len(directory) // 128)]
        if not self.entries or self.entries[0]["type"] != "root":
            raise ValueError("OLE2 directory has no root entry")
        root = self.entries[0]
        self.ministream = self._chain(root["start"], self.fat, self.sector_size,
                                      self._sector)[:root["size"]]
        if first_minifat < END_OF_CHAIN - 1:
            minifat = self._chain(first_minifat, self.fat, self.sector_size, self._sector)
            self.minifat = struct.unpack(f"<{len(minifat) // 4}I", minifat)
        else:
            self.minifat = ()

    def _sector(self, index):
        start = (index + 1) * self.sector_size
        if index >= END_OF_CHAIN - 5 or start + self.sector_size > len(self.data):
            raise ValueError(f"sector {index} lies outside the file (truncated?)")
        return self.data[start:start + self.sector_size]

    def _mini_sector(self, index):
        start = index * 64
        if start + 64 > len(self.ministream):
            raise ValueError(f"mini sector {index} lies outside the mini stream")
        return self.ministream[start:start + 64]

    @staticmethod
    def _chain(first, table, size, reader):
        parts, sector, seen = [], first, set()
        while sector != END_OF_CHAIN:
            if sector in seen or sector >= len(table):
                raise ValueError("corrupt or truncated sector chain")
            seen.add(sector)
            parts.append(reader(sector))
            sector = table[sector]
        return b"".join(parts)

    def _entry(self, directory, index):
        raw = directory[index * 128:(index + 1) * 128]
        name_length = struct.unpack_from("<H", raw, 64)[0]
        kind = raw[66]
        left, right, child = struct.unpack_from("<3I", raw, 68)
        created, modified = struct.unpack_from("<2Q", raw, 100)
        start, size = struct.unpack_from("<IQ", raw, 116)
        if self.sector_size == 512:
            size &= 0xFFFFFFFF
        name = raw[:max(name_length - 2, 0)].decode("utf-16-le", "replace")
        return {"index": index, "name": name, "type": ENTRY_TYPES.get(kind, "empty"),
                "left": left, "right": right, "child": child, "start": start,
                "size": size, "created": created, "modified": modified}

    def _siblings(self, index):
        found, stack, seen = [], [index], set()
        while stack:
            current = stack.pop()
            if current == NO_STREAM:
                continue
            if current in seen or current >= len(self.entries):
                raise ValueError("corrupt OLE2 directory tree")
            seen.add(current)
            entry = self.entries[current]
            found.append(entry)
            stack.extend((entry["left"], entry["right"]))
        return sorted(found, key=lambda e: e["name"].upper())

    def walk(self):
        """Yield every storage and stream with its slash-separated path."""
        stack = [(self.entries[0], "")]
        while stack:
            entry, prefix = stack.pop()
            for child in reversed(self._siblings(entry["child"])):
                path = f"{prefix}/{child['name']}"
                yield {**child, "path": path}
                if child["type"] == "storage":
                    stack.append((child, path))

    def read(self, entry):
        if entry["type"] != "stream":
            raise ValueError(f"{entry['name']!r} is not a stream")
        if entry["size"] < self.cutoff:
            data = self._chain(entry["start"], self.minifat, 64, self._mini_sector)
        else:
            data = self._chain(entry["start"], self.fat, self.sector_size, self._sector)
        if len(data) < entry["size"]:
            raise ValueError(f"stream {entry['name']!r} is shorter than its directory size")
        return data[:entry["size"]]


def _sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def utf16_runs(blob):
    return [m.group().decode("utf-16-le") for m in UTF16_RUN.finditer(blob)]


def _string(blob, pos, label):
    if pos + 2 > len(blob):
        raise ValueError(f"{label}: string length beyond the stream end")
    length = struct.unpack_from("<H", blob, pos)[0]
    if length % 2 or pos + 2 + length > len(blob):
        raise ValueError(f"{label}: bad UTF-16 string length {length} at 0x{pos:x}")
    return blob[pos + 2:pos + 2 + length].decode("utf-16-le"), pos + 2 + length


def parse_sample_table(blob):
    if len(blob) < 0x2C:
        raise ValueError("SampleTable is truncated")
    count = struct.unpack_from("<H", blob, 0x2A)[0]
    if len(blob) != 0x2C + SAMPLE_RECORD * count:
        raise ValueError(f"SampleTable holds {len(blob)} bytes, not 0x2c + 30 x {count}")
    rows = []
    for i in range(count):
        base = 0x2C + SAMPLE_RECORD * i
        number = struct.unpack_from("<H", blob, base + 4)[0]
        stamp = struct.unpack_from("<I", blob, base + 18)[0]
        when = datetime.fromtimestamp(stamp, tz=UTC).isoformat()
        rows.append({"sample": number, "acquired_unix": stamp, "acquired_utc": when})
    return rows


def parse_dabe(blob, label):
    if len(blob) < 0x24 or struct.unpack_from("<I", blob, 0x20)[0] != 0x64:
        raise ValueError(f"{label}: unknown SampleDABE/DATA header")
    values, pos = {}, 0x24
    for field in DABE_FIELDS:
        values[field], pos = _string(blob, pos, label)
    if pos + 8 > len(blob):
        raise ValueError(f"{label}: truncated after the strings")
    values["f32_after_strings"] = list(struct.unpack_from("<2f", blob, pos))
    return values


def parse_experiment_header(blob, label):
    if len(blob) < 0xB4:
        raise ValueError(f"{label}: ExperimentHeader shorter than 180 bytes")
    name, _ = _string(blob, 0x5A, label)
    return {"name": name, "scan_type_code": struct.unpack_from("<H", blob, 0x7A)[0],
            "mass_ranges": struct.unpack_from("<I", blob, 0xB0)[0]}


def parse_mass_ranges(blob, label):
    if len(blob) < 0x28 or struct.unpack_from("<I", blob, 0x20)[0] not in MASS_RANGE_VERSIONS:
        raise ValueError(f"{label}: unknown mass-range header (version "
                         f"{struct.unpack_from('<I', blob, 0x20)[0] if len(blob) >= 0x24 else '?'})")
    nparams = struct.unpack_from("<I", blob, 0x24)[0]
    ranges, pos = [], 0x28
    while pos < len(blob):
        if pos + 20 > len(blob):
            raise ValueError(f"{label}: truncated mass range at 0x{pos:x}")
        first, stop, second, dwell = struct.unpack_from("<4f", blob, pos)
        name, pos = _string(blob, pos + 20, label)
        params = {}
        for _ in range(nparams):
            pname, pos = _string(blob, pos, label)
            if pos + 12 > len(blob):
                raise ValueError(f"{label}: truncated parameter {pname!r}")
            start, end = struct.unpack_from("<2f", blob, pos)
            params[pname] = round(start, 4) if start == end else [round(start, 4), round(end, 4)]
            pos += 12
        ranges.append({"name": name, "q1_mz": round(first, 4), "stop_mz": round(stop, 4),
                       "q3_mz": round(second, 4), "dwell_ms": round(dwell, 4), **params})
    return ranges


def parse_idx(blob, label):
    if len(blob) < IDX_HEADER or (len(blob) - IDX_HEADER) % IDX_RECORD_SIZE:
        raise ValueError(f"{label}: size {len(blob)} is not 32 + 54 x n")
    rows = []
    for i in range((len(blob) - IDX_HEADER) // IDX_RECORD_SIZE):
        offset, size, time_ms, flag, total = IDX_RECORD.unpack_from(
            blob, IDX_HEADER + i * IDX_RECORD_SIZE)
        rows.append({"cycle": i + 1, "offset": offset, "size": size, "time_ms": time_ms,
                     "flag": flag, "total": total})
    return rows


def parse_device_channels(blob, label):
    """Devices/Device_<k>/Channel -> [{name, unit, rate_hz, index}] (verified on one file)."""
    if len(blob) < 0x26:
        raise ValueError(f"{label}: Channel stream shorter than 38 bytes")
    count, pos, channels = struct.unpack_from("<H", blob, 0x24)[0], 0x26, []
    for _ in range(count):
        if pos + 4 > len(blob):
            raise ValueError(f"{label}: truncated channel record at 0x{pos:x}")
        name, pos = _string(blob, pos + 4, label)
        unit, pos = _string(blob, pos, label)
        if pos + 22 > len(blob):
            raise ValueError(f"{label}: truncated channel record after {name!r}")
        rate, index = struct.unpack_from("<dH", blob, pos)
        pos += 22
        if not rate > 0:
            raise ValueError(f"{label}: channel {name!r} has sampling rate {rate}")
        channels.append({"name": name.strip(), "unit": unit.strip().strip("()"),
                         "rate_hz": rate, "index": index})
    if pos != len(blob):
        raise ValueError(f"{label}: {len(blob) - pos} bytes left after {count} channels")
    return channels


def parse_device_data(blob, nchannels, label):
    """Devices/Device_<k>/DevData -> rows of `nchannels` f64 (32-byte header, interleaved)."""
    width = 8 * nchannels
    if not nchannels or len(blob) < 32 or (len(blob) - 32) % width:
        raise ValueError(f"{label}: size {len(blob)} is not 32 + {width} x n")
    return list(struct.iter_unpack(f"<{nchannels}d", blob[32:]))


def _device_traces(cfb, streams, table):
    """ADC traces (pressure, flow...) of every sample: list of point tuples + summary."""
    points, summary = [], []
    device = re.compile(r"^/SampleSubtree/Sample(\d+)/Devices/(Device_\d+)/DevData$")
    for path in sorted(streams):
        match = device.match(path)
        if not match or int(match.group(1)) not in {r["sample"] for r in table}:
            continue
        base = path.rsplit("/", 1)[0]
        if f"{base}/Channel" not in streams:
            raise ValueError(f"{base}: DevData without a Channel stream")
        channels = parse_device_channels(cfb.read(streams[f"{base}/Channel"]), f"{base}/Channel")
        rows = parse_device_data(cfb.read(streams[path]), len(channels), path)
        header = streams.get(f"{base}/DevRealTimeHeader")
        if header is not None:
            raw = cfb.read(header)
            if len(raw) >= 0x24 and struct.unpack_from("<I", raw, 0x20)[0] !=                     len(rows) * len(channels):
                raise ValueError(f"{base}: DevRealTimeHeader count does not match DevData")
        sample = int(match.group(1))
        for c in channels:
            summary.append({"sample": sample, "device": match.group(2), **c,
                            "n_points": len(rows)})
            for i, row in enumerate(rows):
                points.append((sample, match.group(2), c["index"] + 1, c["name"], c["unit"],
                               i / c["rate_hz"] / 60, row[c["index"]]))
    return points, summary


def decode_mrm_block(raw, channels, label):
    """One cycle of an MRM sample -> list of `channels` intensities (two verified forms)."""
    if len(raw) % 4 or not raw:
        raise ValueError(f"{label}: block size {len(raw)} is not a multiple of 4")
    floats = struct.unpack(f"<{len(raw) // 4}f", raw)
    if floats[0] >= 0:
        if len(floats) != channels or min(floats) < 0:
            raise ValueError(f"{label}: plain block of {len(floats)} values for {channels}")
        return list(floats)
    if abs(-floats[0] - 0.01 - channels) > 1e-3:
        raise ValueError(f"{label}: run-length header {floats[0]} does not match {channels}")
    values = []
    for value in floats[1:]:
        if value >= 0:
            values.append(value)
            continue
        zeros = round(-value - 0.01)
        if zeros < 1 or abs(-value - 0.01 - zeros) > 1e-3:
            raise ValueError(f"{label}: unknown run-length code {value}")
        values.extend([0.0] * zeros)
    if len(values) != channels:
        raise ValueError(f"{label}: block decodes to {len(values)} values, not {channels}")
    return values


def find_scan_file(wiff):
    for candidate in (wiff.with_name(wiff.name + ".scan"),
                      wiff.with_name(wiff.stem + "_wiff.scan")):
        if candidate.is_file():
            return candidate
    return None


def _experiments(cfb, streams):
    found = []
    for path in streams:
        match = EXPERIMENT.match(path)
        if not match:
            continue
        base = path.rsplit("/", 1)[0]
        info = parse_experiment_header(cfb.read(streams[path]), path)
        mass_path = next((f"{base}/{p}" for p in MASS_RANGE_STREAMS if f"{base}/{p}" in streams),
                         f"{base}/{MASS_RANGE_STREAMS[0]}")
        ranges_raw = cfb.read(streams[mass_path]) if mass_path in streams else b""
        ranges = parse_mass_ranges(ranges_raw, mass_path) if ranges_raw else []
        if len(ranges) != info["mass_ranges"]:
            raise ValueError(f"{path}: {len(ranges)} mass ranges decoded, header says "
                             f"{info['mass_ranges']}")
        found.append({"method": match.group(1), "device": match.group(2),
                      "period": match.group(3), "experiment": match.group(4), **info,
                      "mass_range_stream": mass_path.rsplit("/", 2)[1],
                      "ranges": ranges, "_raw": ranges_raw})
    return found


def _signal_refusal(experiments, cycles):
    if not experiments:
        return "no experiment found"
    if any(e["scan_type_code"] != SCAN_TYPE_MRM for e in experiments):
        codes = sorted({e["scan_type_code"] for e in experiments})
        return f"scan-type codes {codes}: only code 4 (MRM) blocks are verified"
    if len({(e["device"], e["period"], e["experiment"]) for e in experiments}) != 1:
        return "more than one experiment or period: not verified"
    if len({e["_raw"] for e in experiments}) != 1:
        return "methods differ in their transition lists: channel order unknown"
    if any(c["flag"] != 0 for rows in cycles.values() for c in rows):
        return "index flags other than 0: block layout not verified"
    return None


def read_wiff(source, scan_path=None, max_bytes=SIZE_LIMIT, signal=True):
    """Return (metadata, records) for a .wiff file and, when found, its .wiff.scan.

    records: {"structure", "transitions", "samples", "cycles", "points"}; points holds
    (sample, cycle, time_min, channel, name, q1, q3, intensity) only for verified MRM.
    """
    source = Path(source)
    if source.stat().st_size > max_bytes:
        raise ValueError(f"{source.name} is larger than the {max_bytes}-byte limit")
    cfb = CompoundFile(source.read_bytes())
    tree = list(cfb.walk())
    streams = {e["path"]: e for e in tree if e["type"] == "stream"}
    for required in ("/FileRec_Str", "/SampleSubtree/SampleTable"):
        if required not in streams:
            raise ValueError(f"{source.name}: OLE2 file without {required} (not Analyst data)")

    table = parse_sample_table(cfb.read(streams["/SampleSubtree/SampleTable"]))
    samples, cycles = [], {}
    for row in table:
        n = row["sample"]
        prefix = f"/SampleSubtree/Sample{n}"
        info = {**row}
        if f"{prefix}/SampleDABE/DATA" in streams:
            info.update(parse_dabe(cfb.read(streams[f"{prefix}/SampleDABE/DATA"]), prefix))
        if f"{prefix}/Idx" not in streams:
            raise ValueError(f"{prefix}/Idx is missing")
        cycles[n] = parse_idx(cfb.read(streams[f"{prefix}/Idx"]), f"{prefix}/Idx")
        info["cycles"] = len(cycles[n])
        info["data_bytes"] = sum(c["size"] for c in cycles[n])
        if cycles[n]:
            info["time_range_min"] = [cycles[n][0]["time_ms"] / 60000,
                                      cycles[n][-1]["time_ms"] / 60000]
        samples.append(info)

    experiments = _experiments(cfb, streams)
    traces, trace_summary = _device_traces(cfb, streams, table)
    log_lines = []
    log_path = f"/SampleSubtree/Sample{table[0]['sample']}/Log" if table else None
    if log_path in streams:
        log_lines = [s.strip() for s in utf16_runs(cfb.read(streams[log_path])) if s.strip()]
    run_times = []
    for path, entry in streams.items():
        if path.endswith("/VendorAppMethod"):
            text = cfb.read(entry).decode("latin-1")
            match = re.search(r"<RunTime>([^<]*)</RunTime>", text)
            if match:
                run_times.append({"stream": path, "run_time_min": match.group(1)})

    scan_info, points, refusal, worst = None, [], _signal_refusal(experiments, cycles), 0.0
    scan_path = Path(scan_path) if scan_path else find_scan_file(source)
    if scan_path is not None:
        scan = scan_path.read_bytes()
        if len(scan) < SCAN_FILE_HEADER or struct.unpack_from("<I", scan, 0)[0] != SCAN_FILE_MAGIC \
                or any(scan[4:SCAN_FILE_HEADER]):
            raise ValueError(f"{scan_path.name}: not a .wiff.scan file (header 0x582 + zeros)")
        pos, starts = SCAN_FILE_HEADER, {}
        for row in table:
            n = row["sample"]
            if pos + SAMPLE_HEADER > len(scan):
                raise ValueError(f"{scan_path.name}: truncated before sample {n}")
            magic, version, number = struct.unpack_from("<3I", scan, pos)
            if magic != SAMPLE_MAGIC or version != SCAN_FILE_MAGIC or number != n \
                    or any(scan[pos + 12:pos + SAMPLE_HEADER]):
                raise ValueError(f"{scan_path.name}: sample header at 0x{pos:x} is not "
                                 f"11111111/582/{n} (wrong pairing or unknown variant)")
            starts[n] = pos + SAMPLE_HEADER
            expected = 0
            for c in cycles[n]:
                if c["offset"] != expected:
                    raise ValueError(f"sample {n} cycle {c['cycle']}: block offset "
                                     f"{c['offset']} is not contiguous ({expected})")
                expected += c["size"]
            pos = starts[n] + expected
        if pos != len(scan):
            raise ValueError(f"{scan_path.name}: blocks end at {pos}, file has {len(scan)} bytes "
                             "(truncated or wrong pairing)")
        scan_info = {"file": scan_path.name, "bytes": len(scan), "sha256": _sha256(scan_path),
                     "tiling": "file header + per-sample header + Idx blocks == file size"}
        if signal and refusal is None:
            ranges = experiments[0]["ranges"]
            for row in table:
                n = row["sample"]
                for c in cycles[n]:
                    start = starts[n] + c["offset"]
                    label = f"sample {n} cycle {c['cycle']}"
                    values = decode_mrm_block(scan[start:start + c["size"]], len(ranges), label)
                    diff = abs(sum(values) - c["total"]) / max(abs(c["total"]), 1.0)
                    if diff > TIC_TOLERANCE:
                        raise ValueError(f"{label}: decoded sum {sum(values)} differs from the "
                                         f"index total {c['total']}")
                    worst = max(worst, diff)
                    minutes = c["time_ms"] / 60000
                    for k, (r, value) in enumerate(zip(ranges, values), 1):
                        points.append((n, c["cycle"], minutes, k, r["name"], r["q1_mz"],
                                       r["q3_mz"], value))
    elif signal and refusal is None:
        raise ValueError(f"{source.name}: companion .wiff.scan not found (use --scan, or "
                         "--structure-only for the .wiff alone)")
    if not signal:
        refusal = "not requested (--structure-only)"
    elif scan_info is None and refusal is not None:
        refusal += "; companion .wiff.scan not found either"

    summary = [s for key in ("/\x05SummaryInformation", "/\x05DocumentSummaryInformation")
               if key in streams for s in utf16_runs(cfb.read(streams[key]))]
    metadata = {
        "format": "SCIEX Analyst .wiff (OLE2) + .wiff.scan",
        "reader": "extract_sciex_wiff.py 0.2.0",
        "source_file": source.name,
        "source_sha256": _sha256(source),
        "source_bytes": source.stat().st_size,
        "scan_file": scan_info,
        "ole2": {"sector_size": cfb.sector_size, "entries": len(tree),
                 "storages": sum(e["type"] == "storage" for e in tree),
                 "streams": len(streams)},
        "file_record_strings": utf16_runs(cfb.read(streams["/FileRec_Str"])),
        "summary_information_strings": summary,
        "instrument_log_sample1": log_lines,
        "lc_run_time": run_times,
        "methods": sorted({e["method"] for e in experiments}),
        "experiments": [{k: v for k, v in e.items() if k not in ("ranges", "_raw")}
                        for e in experiments],
        "device_traces": {"channels": trace_summary, "n_points": len(traces),
                          "time": "index / sampling rate (Hz) of the Channel stream; "
                                  "starts at 0 min"},
        "n_samples": len(samples),
        "n_cycles": sum(len(v) for v in cycles.values()),
        "samples": samples,
        "signal": {"extracted": bool(points), "refused_because": refusal,
                   "n_points": len(points),
                   "max_relative_diff_sum_vs_index_total": worst if points else None,
                   "channel_order": "assumed = MassRangeEx order (count verified, order not "
                                    "verified against a vendor export)"},
        "units": {"time": "min (index stores ms)", "mz": "m/z (f32, 4 decimals)",
                  "dwell": "ms", "intensity": "as stored (no unit in the file; likely cps)",
                  "acquired_utc": "Unix time from SampleTable, UTC assumed"},
    }
    transitions = [{"method": e["method"], "experiment": e["experiment"], "index": i,
                    **r} for e in experiments for i, r in enumerate(e["ranges"], 1)]
    structure = [{"path": e["path"].replace("\x05", "\\x05"), "type": e["type"],
                  "size_bytes": e["size"] if e["type"] == "stream" else ""} for e in tree]
    flat_cycles = [{"sample": n, **c} for n, rows in cycles.items() for c in rows]
    return metadata, {"structure": structure, "transitions": transitions, "samples": samples,
                      "cycles": flat_cycles, "points": points, "traces": traces}


def _write_dicts(path, rows):
    keys = []
    for row in rows:
        keys.extend(k for k in row if k not in keys)
    with path.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: json.dumps(v) if isinstance(v, (list, dict)) else v
                             for k, v in row.items()})


OUTPUTS = ("structure.csv", "transitions.csv", "samples.csv", "cycles.csv", "mrm.csv",
           "device_traces.csv", "metadata.json")


def write_outputs(output, metadata, records):
    _write_dicts(output / "structure.csv", records["structure"])
    _write_dicts(output / "transitions.csv", records["transitions"])
    _write_dicts(output / "samples.csv", records["samples"])
    cycles = [{"sample": c["sample"], "cycle": c["cycle"], "time_min": c["time_ms"] / 60000,
               "block_offset": c["offset"], "block_bytes": c["size"], "flag": c["flag"],
               "index_total": c["total"]} for c in records["cycles"]]
    _write_dicts(output / "cycles.csv", cycles)
    if records["points"]:
        with (output / "mrm.csv").open("x", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["sample", "cycle", "time_min", "channel", "name", "q1_mz",
                             "q3_mz", "intensity_stored"])
            for row in records["points"]:
                writer.writerow([*row[:2], repr(row[2]), *row[3:7], repr(row[7])])
    if records.get("traces"):
        with (output / "device_traces.csv").open("x", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["sample", "device", "channel", "name", "unit", "time_min", "value"])
            for row in records["traces"]:
                writer.writerow([*row[:5], repr(row[5]), repr(row[6])])
    with (output / "metadata.json").open("x", encoding="utf-8") as handle:
        json.dump(metadata, handle, indent=2, ensure_ascii=False)
        handle.write("\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("source", type=Path, help=".wiff file")
    parser.add_argument("--scan", type=Path, help="companion .wiff.scan (default: "
                        "<name>.wiff.scan or <stem>_wiff.scan next to the .wiff)")
    parser.add_argument("--structure-only", action="store_true",
                        help="do not read the signal (the .wiff.scan is then optional)")
    parser.add_argument("--output", type=Path, help="folder for the CSV files and metadata.json")
    parser.add_argument("--force", action="store_true", help="reuse an existing output folder")
    parser.add_argument("--max-bytes", type=int, default=SIZE_LIMIT)
    args = parser.parse_args(argv)
    try:
        metadata, records = read_wiff(args.source, args.scan, args.max_bytes,
                                      signal=not args.structure_only)
        if args.output is None:
            sys.stdout.reconfigure(encoding="utf-8")
            json.dump(metadata, sys.stdout, indent=2, ensure_ascii=False)
            sys.stdout.write("\n")
            return 0
        if args.output.exists() and not args.force:
            raise ValueError(f"{args.output} exists; use --force to reuse it")
        args.output.mkdir(parents=True, exist_ok=True)
        for name in OUTPUTS:
            if (args.output / name).exists():
                (args.output / name).unlink()
        write_outputs(args.output, metadata, records)
    except (ValueError, OSError, struct.error, UnicodeDecodeError) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")
    print(f"{metadata['n_samples']} samples, {metadata['n_cycles']} cycles, "
          f"{metadata['signal']['n_points']} MRM points, "
          f"{metadata['device_traces']['n_points']} device-trace points -> {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
