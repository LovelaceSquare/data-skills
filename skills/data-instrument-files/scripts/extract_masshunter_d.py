# SPDX-License-Identifier: MIT
"""Extract an Agilent MassHunter .d acquisition folder (Q-TOF, LC devices).

What it reads (all from <name>.d/AcqData/):
  * XML metadata: Contents.xml, Devices.xml, DefaultMassCal.xml and every
    Section/SectionInfo parameter of AcqMethod.xml (the method report embeds
    escaped XML documents, which are parsed as well).
  * MSMassCal.bin: one calibration record per stored MS scan
    (int32 n, then n float64 coefficients).
  * MSPeak.bin: centroided peaks, per scan n float64 flight times followed by
    n float32 abundances. The sample has NO scan index (no MSScan.bin), so the
    scan boundaries are inferred (see segment_mspeak); every boundary rule is
    written in metadata["ms_peaks"]["segmentation"].
  * Device chromatograms <dev>.cd (descriptor) + <dev>.cg (data): for each
    signal a float64 start time (min), a float64 step (min) and n float64
    values, at the byte offset given by the descriptor.
  * MSPeriodicActuals.bin and the other files: inventory only (size, sha256,
    signature), not decoded.

Raw values are kept as stored. One derived column is added, labelled as such:
m/z from the default calibration, step 1 (Traditional):
mz = (A * (t - t0))**2, A and t0 from DefaultMassCal.xml calibration 1.
Step 2 (Polynomial, 8 coefficients) is NOT applied: its formula is unknown.

Author: Ada for Adrián Gómez Sánchez / Lovelace's Square
Date: 2026-11-27
Licence: MIT
Version: 0.1.0
Reverse engineering basis: the bytes of one sample only,
chromatography/agilent-masshunter-d/zenodo-4705546_MASOP00011_hIgG_001.d
(Agilent 6550 Q-TOF, MassHunter Acquisition B.08.00, Zenodo 4705546, CC-BY-4.0),
plus the comments and element names inside its own XML files. No .xsd schema,
no MSScan.bin and no paired export ship with the sample; no third-party reader
was read or used.
"""
import argparse
import csv
import hashlib
import html
import json
import math
import struct
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

__version__ = "0.1.0"
SIZE_LIMIT = 2 * 1024 ** 3          # whole AcqData folder
HEADER = 68                         # every binary file: 2-byte tag + 66 zero bytes
SIGNATURES = {
    "MSPeak.bin": b"\x03\x01",
    "MSMassCal.bin": b"\x04\x01",
    "MSPeriodicActuals.bin": b"\x09\x01",
    ".cd": b"\x00\x02",
    ".cg": b"\x01\x02",
}
# Contents.xml 1 (2006-2008 files) and 4 (recent) keep the element names of 3;
# what differs is checked file by file in check_layout(), not by the version number.
KNOWN_VERSIONS = {"Contents.xml": ("1", "3", "4"), "Devices.xml": ("1",),
                  "DefaultMassCal.xml": ("1",)}
HTML_MARKERS = (b"<!doctype html", b"<html")
# m/z window used to tell flight times from abundances when segmenting MSPeak.bin.
# The sample's method scans MS1 225-2000 / 500-3200 and MS/MS 50-3000 / 100-3200 m/z.
MZ_WINDOW = (49.9, 3200.1)
LOCK_MASS = 922.0098                # reference ion declared in AcqMethod.xml


def _sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _check_header(data, tag, name):
    if len(data) < HEADER:
        raise ValueError(f"{name}: {len(data)} bytes, shorter than the {HEADER}-byte header")
    if data[:2] != tag or any(data[2:HEADER]):
        raise ValueError(f"{name}: unrecognised signature {data[:8].hex(' ')} "
                         f"(expected {tag.hex(' ')} followed by zeros)")


def _strip_ns(tag):
    return tag.rsplit("}", 1)[-1]


def _xml(path):
    return ET.fromstring(path.read_bytes())   # bytes: honours the BOM / encoding


def _version(root, name):
    found = root.findtext("Version")
    if found not in KNOWN_VERSIONS[name]:
        raise ValueError(f"{name}: version {found!r} not recognised "
                         f"(supported: {', '.join(KNOWN_VERSIONS[name])})")
    return found


def read_contents(path):
    root = _xml(path)
    meta = {_strip_ns(el.tag): (el.text or "").strip() for el in root}
    meta["Version"] = _version(root, "Contents.xml")
    return meta


def read_devices(path):
    root = _xml(path)
    _version(root, "Devices.xml")
    devices = []
    for dev in root.findall("Device"):
        item = {"DeviceID": dev.get("DeviceID")}
        item.update({_strip_ns(el.tag): (el.text or "").strip() for el in dev})
        devices.append(item)
    return devices


def read_default_masscal(path):
    root = _xml(path)
    _version(root, "DefaultMassCal.xml")
    cals = []
    for cal in root.iter("DefaultCalibration"):
        steps = []
        for step in cal.findall("Step"):
            values = [float(v.text) for v in step.find("Values").findall("Value")]
            if len(values) != int(step.findtext("NumberOfCoefficients")):
                raise ValueError("DefaultMassCal.xml: coefficient count mismatch")
            steps.append({"number": int(step.get("Number")),
                          "technique": step.findtext("CalibrationTechnique"),
                          "formula": step.findtext("CalibrationFormula"),
                          "value_use_flags": int(step.findtext("ValueUseFlags")),
                          "values": values})
        cals.append({"id": cal.get("DefaultCalibrationID"), "steps": steps})
    first = cals[0]["steps"][0] if cals and cals[0]["steps"] else None
    if not first or first["formula"] != "Traditional" or len(first["values"]) != 2:
        raise ValueError("DefaultMassCal.xml: first step is not a 2-coefficient "
                         "'Traditional' calibration; not recognised")
    return cals


def read_acq_method(path):
    """Flatten every Section / SectionInfo record, including the escaped inner XML."""
    root = _xml(path)
    records = []

    def walk(node, block):
        for el in node.iter():
            name = _strip_ns(el.tag)
            if name in ("Section", "SectionInfo"):
                row = {"block": block, "record": name}
                row.update({_strip_ns(c.tag): (c.text or "").strip() for c in el})
                records.append(row)
            text = (el.text or "").strip()
            if el is not node and text.startswith("<"):
                inner = html.unescape(text) if text.startswith("&lt;") else text
                try:
                    sub = ET.fromstring(inner.encode("utf-8"))
                except ET.ParseError:
                    continue
                walk(sub, _strip_ns(el.tag))

    walk(root, "DataFileMethodReport")
    return {"method_name": root.findtext(".//{*}MethodName"), "records": records}


def read_masscal_bin(data):
    """MSMassCal.bin: header, int32 (=1), then records int32 n + n float64."""
    _check_header(data, SIGNATURES["MSMassCal.bin"], "MSMassCal.bin")
    (lead,) = struct.unpack_from("<i", data, HEADER)
    if lead != 1:
        raise ValueError(f"MSMassCal.bin: value {lead} after header not recognised (expected 1)")
    pos, records = HEADER + 4, []
    while pos < len(data):
        if pos + 4 > len(data):
            raise ValueError("MSMassCal.bin: truncated record")
        (n,) = struct.unpack_from("<i", data, pos)
        if not 0 < n <= 64 or pos + 4 + 8 * n > len(data):
            raise ValueError(f"MSMassCal.bin: bad record at byte {pos} (n={n}); truncated?")
        records.append(struct.unpack_from(f"<{n}d", data, pos + 4))
        pos += 4 + 8 * n
    return records


def _flight_window(a, t0, mz_window):
    return tuple(math.sqrt(mz) / a + t0 for mz in mz_window)


def segment_mspeak(data, a, t0, mz_window=MZ_WINDOW):
    """Split MSPeak.bin into scans without an index.

    A scan of k peaks is k float64 flight times then k float32 abundances (12k bytes).
    Rule (greedy, no backtracking): k is the LONGEST run of strictly increasing flight
    times inside the calibrated m/z window such that the k float32 that follow are all
    finite and > 0 and the next scan starts with an in-window flight time (or EOF).
    A position where no k works raises ValueError (truncated or unknown variant).
    Returns a list of (byte_offset, k).
    """
    _check_header(data, SIGNATURES["MSPeak.bin"], "MSPeak.bin")
    lo, hi = _flight_window(a, t0, mz_window)
    size, pos, scans = len(data), HEADER, []
    unpack_d = struct.Struct("<d").unpack_from
    while pos < size:
        run, prev, off = 0, -1.0, pos
        while off + 8 <= size:
            value = unpack_d(data, off)[0]
            if not (lo < value < hi and value > prev):
                break
            prev, run, off = value, run + 1, off + 8
        chosen = 0
        for k in range(min(run, (size - pos) // 12), 0, -1):
            end = pos + 12 * k
            if end != size and (end + 8 > size or not lo < unpack_d(data, end)[0] < hi):
                continue
            floats = struct.unpack_from(f"<{k}f", data, pos + 8 * k)
            if all(f > 0 and math.isfinite(f) for f in floats):
                chosen = k
                break
        if not chosen:
            raise ValueError(f"MSPeak.bin: no valid scan block at byte {pos} after "
                             f"{len(scans)} scans (truncated or unrecognised layout)")
        scans.append((pos, chosen))
        pos += 12 * chosen
    return scans


def parse_cd(data, name="descriptor.cd"):
    """Device descriptor: int32 1, int32 device id, int32 n signals, then per signal
    u8 1, u8 letter, u8 len + name, int32 kind, int64 offset in .cg, int32 points,
    int32 1,2,1,2, float64 1.0, int32 6,3,2,0, u8 len + unit, float64 scale, int32 6,2."""
    _check_header(data, SIGNATURES[".cd"], name)
    try:
        lead, device_id, count = struct.unpack_from("<3i", data, HEADER)
        pos, signals = HEADER + 12, []
        if lead != 1 or not 0 < count < 256:
            raise ValueError(f"{name}: descriptor header ({lead}, {count}) not recognised")
        for _ in range(count):
            flag, letter, length = data[pos], data[pos + 1], data[pos + 2]
            pos += 3
            label = data[pos:pos + length].decode("utf-8")
            pos += length
            kind, offset, points = struct.unpack_from("<iqi", data, pos)
            pos += 16
            fixed = struct.unpack_from("<4id4i", data, pos)
            pos += 40
            ulen = data[pos]
            unit = data[pos + 1:pos + 1 + ulen].decode("utf-8")
            pos += 1 + ulen
            scale, tail1, tail2 = struct.unpack_from("<d2i", data, pos)
            pos += 16
            if flag != 1 or fixed != (1, 2, 1, 2, 1.0, 6, 3, 2, 0) or (tail1, tail2) != (6, 2):
                raise ValueError(f"{name}: signal {label!r} has unrecognised fixed fields")
            signals.append({"letter": chr(letter), "name": label.strip(), "kind": kind,
                            "cg_offset": offset, "points": points, "unit": unit,
                            "scale": scale})
    except (struct.error, IndexError, UnicodeDecodeError) as exc:
        raise ValueError(f"{name}: truncated or unrecognised descriptor ({exc})") from exc
    if pos != len(data):
        raise ValueError(f"{name}: {len(data) - pos} unexplained trailing bytes")
    return device_id, signals


def read_cg(data, signals, name="signal.cg"):
    """Check the .cg layout against its descriptor and return per-signal arrays."""
    _check_header(data, SIGNATURES[".cg"], name)
    expected, out = HEADER, []
    for sig in signals:
        if sig["cg_offset"] != expected:
            raise ValueError(f"{name}: signal {sig['name']!r} at byte {sig['cg_offset']}, "
                             f"expected {expected}")
        end = expected + 16 + 8 * sig["points"]
        if end > len(data):
            raise ValueError(f"{name}: signal {sig['name']!r} runs past end of file (truncated)")
        start, step = struct.unpack_from("<2d", data, expected)
        values = struct.unpack_from(f"<{sig['points']}d", data, expected + 16)
        out.append({**sig, "start_min": start, "step_min": step, "values": values})
        expected = end
    if expected != len(data):
        raise ValueError(f"{name}: {len(data) - expected} unexplained trailing bytes")
    return out


def _acqdata(source):
    source = Path(source)
    acq = source / "AcqData" if (source / "AcqData").is_dir() else source
    if not (acq / "Contents.xml").is_file():
        raise ValueError(f"{source}: not a MassHunter .d folder (no AcqData/Contents.xml)")
    return acq


def check_layout(acq, version):
    """Refuse, naming the exact part, what this reader does not understand.

    * any file that is an HTML page (an interrupted download saves the server's
      error page, e.g. '429 Too Many Requests', under the data file's name);
    * a .d without DefaultMassCal.xml (the Contents.xml version 1 layout): there is
      no m/z calibration to read, and the spectra can only be located through the
      MSScan.bin scan index (record layout in MSScan.xsd), which is not decoded.
    """
    html_files = []
    for path in sorted(p for p in acq.iterdir() if p.is_file()):
        with open(path, "rb") as handle:
            head = handle.read(512).lstrip().lower()
        if head.startswith(HTML_MARKERS):
            title = b"?"
            if b"<title>" in head:
                title = head.split(b"<title>", 1)[1].split(b"</title>", 1)[0]
            html_files.append(f"{path.name} ({title.decode('ascii', 'replace').strip()})")
    if html_files:
        raise ValueError(f"Contents.xml version {version}: {len(html_files)} file(s) are "
                         "HTML pages, not MassHunter data (incomplete download): "
                         + "; ".join(html_files))
    if not (acq / "DefaultMassCal.xml").is_file():
        present = [n for n in ("MSScan.bin", "MSPeak.bin", "MSProfile.bin")
                   if (acq / n).is_file()]
        raise ValueError(
            f"Contents.xml version {version}: DefaultMassCal.xml is missing, so there is "
            "no m/z calibration; the spectra (" + (", ".join(present) or "none") + ") can "
            "only be located through the MSScan.bin scan index (records described by "
            "MSScan.xsd), which this reader does not decode. Not read.")


def signal_warnings(acq, has_peaks):
    """Explicit warnings when the .d holds spectra that are not extracted."""
    warnings = []
    if (acq / "IMSFrame.bin").is_file():
        warnings.append(
            "ion mobility .d (IMSFrame.bin present): the MS signal is NOT extracted. "
            "IMSFrame.bin, MSScan.bin and MSProfile.bin (frames, drift bins, profile "
            "spectra) are not decoded; ms_scans.csv and ms_peaks.csv are empty and only "
            "metadata is reported.")
    elif not has_peaks and (acq / "MSScan.bin").is_file():
        extra = " and MSProfile.bin" if (acq / "MSProfile.bin").is_file() else ""
        warnings.append(
            f"MS signal NOT extracted: MSScan.bin{extra} are present but not decoded "
            "and there is no MSPeak.bin; ms_scans.csv and ms_peaks.csv are empty.")
    return warnings


def read_masshunter_d(source, max_bytes=SIZE_LIMIT, mz_window=MZ_WINDOW):
    """Return (metadata, columns) for a MassHunter .d folder.

    columns: ms_scans, ms_peaks, mass_calibration, device_signals, method_records.
    """
    acq = _acqdata(source)
    files = sorted(p for p in acq.iterdir() if p.is_file())
    total = sum(p.stat().st_size for p in files)
    if total > max_bytes:
        raise ValueError(f"AcqData holds {total} bytes, above the limit of {max_bytes}")
    inventory = {}
    for path in files:
        with open(path, "rb") as handle:
            head = handle.read(8)
        inventory[path.name] = {"size_bytes": path.stat().st_size,
                                "sha256": _sha256(path), "first_bytes": head.hex(" ")}
    combined = hashlib.sha256("".join(f"{k}\0{v['sha256']}\n" for k, v in
                                      sorted(inventory.items())).encode()).hexdigest()

    contents = read_contents(acq / "Contents.xml")
    check_layout(acq, contents["Version"])
    devices = read_devices(acq / "Devices.xml")
    default_cal = read_default_masscal(acq / "DefaultMassCal.xml")
    method = read_acq_method(acq / "AcqMethod.xml") if (acq / "AcqMethod.xml").is_file() \
        else {"method_name": None, "records": []}
    a, t0 = default_cal[0]["steps"][0]["values"]

    columns = {"ms_scans": [], "ms_peaks": [], "mass_calibration": [],
               "device_signals": [], "method_records": method["records"]}
    meta = {
        "source_file": str(Path(source)),
        "source_sha256": combined,
        "source_sha256_note": "sha256 of the lines 'name\\0sha256\\n' of every AcqData file, "
                              "sorted by name; per-file sha256 in 'files'",
        "format": "Agilent MassHunter .d (AcqData)",
        "reader": f"extract_masshunter_d.py {__version__}",
        "contents": contents,
        "devices": devices,
        "default_mass_calibration": default_cal,
        "acq_method": {"method_name": method["method_name"],
                       "records": len(method["records"])},
        "files": inventory,
        "not_decoded": [],
    }

    if (acq / "MSScan.bin").exists():
        meta["not_decoded"].append("MSScan.bin (scan index/profile: no sample to verify it)")

    if (acq / "MSPeak.bin").is_file():
        peak_data = (acq / "MSPeak.bin").read_bytes()
        scans = segment_mspeak(peak_data, a, t0, mz_window)
        lock_hits = 0
        for index, (offset, k) in enumerate(scans):
            times = struct.unpack_from(f"<{k}d", peak_data, offset)
            abund = struct.unpack_from(f"<{k}f", peak_data, offset + 8 * k)
            mzs = [(a * (t - t0)) ** 2 for t in times]
            near = min(mzs, key=lambda m: abs(m - LOCK_MASS))
            ppm = (near - LOCK_MASS) / LOCK_MASS * 1e6
            lock_hits += abs(ppm) <= 5
            columns["ms_scans"].append((index, offset, k, math.fsum(abund),
                                        mzs[0], mzs[-1], ppm))
            for peak, (t, ab, mz) in enumerate(zip(times, abund, mzs)):
                columns["ms_peaks"].append((index, peak, t, ab, mz))
        lo, hi = _flight_window(a, t0, mz_window)
        meta["ms_peaks"] = {
            "file": "MSPeak.bin", "scans": len(scans), "peaks": len(columns["ms_peaks"]),
            "layout": "per scan: k float64 flight times (raw, increasing) then k float32 "
                      "abundances; 68-byte header; no per-scan prefix; no scan index",
            "segmentation": {
                "method": "greedy longest valid block, no backtracking (see segment_mspeak)",
                "mz_window": list(mz_window), "flight_time_window": [lo, hi],
                "verified": False,
                "note": "boundaries inferred: no MSScan.bin; other coverings of the file "
                        "satisfy the same structural rules at some positions",
            },
            "units": {"flight_time_raw": "as stored (not converted)",
                      "abundance_raw": "as stored (float32)",
                      "mz_defaultcal_step1": "m/z, derived: (A*(t-t0))**2, A and t0 from "
                                             "DefaultMassCal.xml calibration 1 step 1"},
            "calibration_used": {"A": a, "t0": t0},
            "lock_mass": LOCK_MASS,
            "scans_with_lock_mass_within_5ppm": lock_hits,
            "retention_time": "not available (no scan index in the sample)",
        }

    if (acq / "MSMassCal.bin").is_file():
        records = read_masscal_bin((acq / "MSMassCal.bin").read_bytes())
        columns["mass_calibration"] = [(i, len(r), *r) for i, r in enumerate(records)]
        meta["ms_mass_calibration"] = {
            "file": "MSMassCal.bin", "records": len(records),
            "coefficients_per_record": sorted({len(r) for r in records}),
            "note": "layout = DefaultMassCal step 1 (2 values) + step 2 (8 values); "
                    "A varies slightly per record (probably the reference-mass correction)"}
        if "ms_peaks" in meta:
            meta["ms_peaks"]["scan_count_vs_masscal_records"] = len(records) - meta[
                "ms_peaks"]["scans"]

    signals_meta = []
    for cd_path in sorted(acq.glob("*.cd")):
        cg_path = cd_path.with_suffix(".cg")
        if not cg_path.is_file():
            raise ValueError(f"{cd_path.name}: no matching {cg_path.name}")
        device_id, sigs = parse_cd(cd_path.read_bytes(), cd_path.name)
        for sig in read_cg(cg_path.read_bytes(), sigs, cg_path.name):
            signals_meta.append({k: v for k, v in sig.items() if k != "values"}
                                | {"device_file": cd_path.stem, "device_id": device_id,
                                   "end_min": sig["start_min"] + sig["step_min"]
                                   * (sig["points"] - 1)})
            for i, value in enumerate(sig["values"]):
                columns["device_signals"].append(
                    (cd_path.stem, sig["name"], sig["unit"],
                     sig["start_min"] + i * sig["step_min"], value))
    meta["device_signals"] = {
        "signals": signals_meta, "points": len(columns["device_signals"]),
        "layout": ".cg: 68-byte header, then per signal float64 start (min), float64 step "
                  "(min), n float64 values; offsets and n from the .cd descriptor",
        "note": "kind 1 = detector signal (FLD), kind 2 = module diagnostics; DAD1 holds "
                "only diagnostics in this sample (no absorbance trace stored)",
        "time_min": "derived: start_min + i * step_min"}
    if (acq / "MSPeriodicActuals.bin").is_file():
        _check_header((acq / "MSPeriodicActuals.bin").read_bytes()[:HEADER],
                      SIGNATURES["MSPeriodicActuals.bin"], "MSPeriodicActuals.bin")
        meta["not_decoded"].append("MSPeriodicActuals.bin (instrument actuals; layout "
                                   "not verified, see MSActualDefs.xml)")
    meta["warnings"] = signal_warnings(acq, bool(columns["ms_peaks"]))
    meta["ms_signal_extracted"] = bool(columns["ms_peaks"])
    return meta, columns


HEADERS = {
    "ms_scans": ["scan_index", "byte_offset", "n_peaks", "abundance_sum_raw",
                 "mz_first_defaultcal_step1", "mz_last_defaultcal_step1",
                 "lock_mass_nearest_ppm"],
    "ms_peaks": ["scan_index", "peak_index", "flight_time_raw", "abundance_raw",
                 "mz_defaultcal_step1"],
    "device_signals": ["device", "signal", "unit", "time_min", "value"],
}


def _cell(value):
    return repr(value) if isinstance(value, float) else value


def write_outputs(meta, columns, output, force=False):
    output = Path(output)
    if output.exists() and not force:
        raise ValueError(f"{output} exists (use --force to reuse it)")
    output.mkdir(parents=True, exist_ok=True)
    for name, header in HEADERS.items():
        with open(output / f"{name}.csv", "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(header)
            writer.writerows([_cell(v) for v in row] for row in columns[name])
    width = max((r[1] for r in columns["mass_calibration"]), default=0)
    with open(output / "mass_calibration.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["record_index", "n_values"] + [f"c{i}" for i in range(width)])
        writer.writerows([_cell(v) for v in row] for row in columns["mass_calibration"])
    keys = []
    for row in columns["method_records"]:
        keys += [k for k in row if k not in keys]
    with open(output / "acq_method_records.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys)
        writer.writeheader()
        writer.writerows(columns["method_records"])
    (output / "metadata.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False),
                                          encoding="utf-8")
    (output / "README.txt").write_text(
        "Extracted by extract_masshunter_d.py " + __version__ + " (MIT), "
        "Ada for Adrián Gómez Sánchez / Lovelace's Square, 2026-11-27.\n"
        f"Source: {meta['source_file']}\n"
        "ms_peaks.csv: centroids per inferred scan (raw flight time, raw abundance, "
        "derived m/z).\nms_scans.csv: one row per inferred scan.\n"
        "mass_calibration.csv: MSMassCal.bin records.\n"
        "device_signals.csv: LC module traces from .cd/.cg.\n"
        "acq_method_records.csv: AcqMethod.xml parameters.\n"
        "metadata.json: header metadata, inventory, rules and limits.\n"
        "Scan boundaries are inferred, not read from an index: see metadata.json.\n"
        + "".join(f"WARNING: {w}\n" for w in meta.get("warnings", [])),
        encoding="utf-8")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("source", help="the .d folder (or its AcqData folder)")
    parser.add_argument("--output", help="output folder (default: print metadata JSON)")
    parser.add_argument("--force", action="store_true", help="reuse an existing output folder")
    parser.add_argument("--max-bytes", type=int, default=SIZE_LIMIT,
                        help=f"size limit of AcqData (default {SIZE_LIMIT})")
    args = parser.parse_args(argv)
    try:
        meta, columns = read_masshunter_d(args.source, args.max_bytes)
        for warning in meta["warnings"]:
            sys.stderr.write(f"{parser.prog}: WARNING: {warning}\n")
        if args.output:
            write_outputs(meta, columns, args.output, args.force)
        else:
            json.dump(meta, sys.stdout, indent=2, ensure_ascii=False)
            sys.stdout.write("\n")
    except (ValueError, OSError, struct.error, ET.ParseError) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
