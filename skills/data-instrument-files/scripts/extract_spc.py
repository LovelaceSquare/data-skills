# SPDX-License-Identifier: MIT
"""Export Becker & Hickl .spc FIFO photon streams (SPC-150 32-bit, SPC-630 48-bit).

The record layouts were reverse-engineered from local samples only:
SPC-150 against the paired ASCII export test_noise.asc (every photon, exact),
SPC-630 against the paired Photon-HDF5 conversion (every record, exact).
The companion .set file (same stem, or --set) names the module; other modules,
including SPC-QC-004, are refused because no export exists to verify them.

Macrotime is written in raw clock ticks after unwrapping the overflow counter.
No seconds column is written: the clock period could not be verified (see the
metadata field "macro_clock").
"""

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import struct
from pathlib import Path

SIZE_LIMIT = 1024**3  # bytes of .spc input
SET_LIMIT = 16 * 1024**2  # bytes of .set input
CHUNK_RECORDS = 1 << 18
BH_HEADER = struct.Struct("<hIHIHIHIIHHHIHH")  # 42 bytes, shared by .set and .sdt
BH_FIELDS = (
    "revision", "info_offset", "info_length", "setup_offset", "setup_length",
    "data_block_offset", "no_of_data_blocks", "data_block_length",
    "meas_desc_block_offset", "no_of_meas_desc_blocks", "meas_desc_block_length",
    "header_valid", "reserved1", "reserved2", "checksum",
)
HEADER_VALID = 0x5555
CHECKSUM_TOTAL = 0x55AA
PARAMETER = re.compile(r"#(\w\w) \[(\w+),(\w),([^\]]*)\]")
COLUMNS = (
    "record_index", "event_type", "macrotime_ticks", "microtime_adc", "routing",
    "flag_invalid", "flag_mtov", "flag_gap", "flag_mark", "overflow_count",
)
# module -> (record bytes, required SP_MODE, required SP_FIF_TYP), as seen in verified samples
SUPPORTED = {
    "SPC-150": (4, 11, 0),
    "SPC-630": (6, 10, 1),
}
LAYOUTS = {
    "SPC-150": {
        "record": "little-endian uint32; word 0 is a header record",
        "bits_0_11": "macrotime (12 bits)",
        "bits_12_15": "routing",
        "bits_16_27": "microtime ADC value (raw, not inverted)",
        "bit_28": "MARK", "bit_29": "GAP", "bit_30": "MTOV", "bit_31": "INVALID",
        "overflow": "INVALID+MTOV without MARK is a counter record: bits 0-27 = number of "
                    "4096-tick overflows; any other record with MTOV adds 4096 ticks once",
        "verified_against": "test_noise.asc: macro = unwrapped macrotime, micro = 4095 - ADC, "
                            "invalid photons absent",
    },
    "SPC-630": {
        "record": "6 bytes; record 0 is a header record",
        "bytes_0_1": "uint16 LE: bits 0-11 ADC (raw), bit 12 INVALID, bit 13 MTOV, "
                     "bits 14-15 must be 0",
        "byte_2": "macrotime bits 16-23",
        "byte_3": "routing byte (raw)",
        "bytes_4_5": "uint16 LE: macrotime bits 0-15",
        "overflow": "each record with MTOV adds 2**24 ticks once",
        "verified_against": "dsdna Photon-HDF5: timestamps = unwrapped macrotime, "
                            "nanotimes = 4095 - ADC, detectors = byte 3",
    },
}


def read_exact(handle, count, label):
    value = handle.read(count)
    if len(value) != count:
        raise ValueError(f"truncated {label}")
    return value


def parse_bh_header(data):
    """Return the common 42-byte B&H header of a .set/.sdt file as a dict.

    The header is valid when ``header_valid`` is 0x5555 and the sum of its
    21 little-endian uint16 words is 0x55AA modulo 65536.

    Examples
    --------
    >>> words = [0] * 21
    >>> words[1] = 42; words[16] = HEADER_VALID
    >>> words[20] = (CHECKSUM_TOTAL - sum(words)) % 65536
    >>> parse_bh_header(struct.pack("<21H", *words))["info_offset"]
    42
    """
    if len(data) < BH_HEADER.size:
        raise ValueError("truncated B&H file header")
    fields = dict(zip(BH_FIELDS, BH_HEADER.unpack_from(data)))
    if fields["header_valid"] != HEADER_VALID or fields["info_offset"] != BH_HEADER.size:
        raise ValueError("not a Becker & Hickl .set/.sdt header (validity word or info offset)")
    if sum(struct.unpack_from("<21H", data)) % 65536 != CHECKSUM_TOTAL:
        raise ValueError("B&H file header checksum mismatch")
    return fields


def looks_like_bh_header(data):
    return (len(data) >= BH_HEADER.size and struct.unpack_from("<I", data, 2)[0] == 42
            and struct.unpack_from("<H", data, 32)[0] == HEADER_VALID)


def parse_parameters(text):
    """Return ``{name: {"group", "type", "value"}}`` from #XX [NAME,T,value] lines.

    Values stay as the original text.

    Examples
    --------
    >>> parse_parameters("#SP [SP_TAC_R,F,5.0033574e-08]")["SP_TAC_R"]["value"]
    '5.0033574e-08'
    """
    found = {}
    for group, name, kind, value in PARAMETER.findall(text):
        if name in found:
            raise ValueError(f"duplicate setup parameter {name}")
        found[name] = {"group": group, "type": kind, "value": value}
    return found


def read_set(path):
    """Read a B&H .set file: header, identification text and setup parameters."""
    with Path(path).open("rb") as handle:
        data = handle.read(SET_LIMIT + 1)
    if len(data) > SET_LIMIT:
        raise ValueError("the .set file exceeds the size limit")
    header = parse_bh_header(data)
    info_end = header["info_offset"] + header["info_length"]
    setup_end = header["setup_offset"] + header["setup_length"]
    if info_end > len(data) or setup_end > len(data) or header["setup_offset"] < info_end:
        raise ValueError("the .set header points outside the file")
    if header["no_of_data_blocks"]:
        raise ValueError("this is a data file (.sdt), not a .set settings file")
    info = data[header["info_offset"]:info_end].decode("latin-1")
    if not info.startswith("*IDENTIFICATION") or "SPC Setup Script File" not in info:
        raise ValueError("the .set identification block is missing or not a setup script")
    setup = data[header["setup_offset"]:setup_end]
    text = setup.split(b"BIN_PARA_BEGIN:", 1)[0].decode("latin-1")
    if not text.startswith("*SETUP"):
        raise ValueError("the .set setup block does not start with *SETUP")
    module = re.search(r"with module (SPC-[\w-]+)(?: \(Ser\.No\. (\w+)\))?", info)
    return {
        "sha256": hashlib.sha256(data).hexdigest(),
        "header": header,
        "info_text": info.rstrip("\0"),
        "module": module.group(1) if module else None,
        "serial": module.group(2) if module else None,
        "has_binary_setup": b"BIN_PARA_BEGIN:" in setup,
        "parameters": parse_parameters(text),
    }


def decode_fifo32(data, first_index, state):
    """Yield CSV rows for SPC-150 32-bit FIFO records (header word excluded).

    ``state["base"]`` carries the overflow offset in ticks between calls.

    Examples
    --------
    >>> state = {"base": 0}
    >>> list(decode_fifo32(struct.pack("<2I", 0x4ABC1005, 0xC0000002), 1, state))
    [(1, 'photon', 4101, 2748, 1, 0, 1, 0, 0, 1), (2, 'overflow', 12288, '', '', 1, 1, 0, 0, 2)]
    """
    base = state["base"]
    index = first_index
    for (word,) in struct.iter_unpack("<I", data):
        invalid, mtov = word >> 31, (word >> 30) & 1
        gap, mark = (word >> 29) & 1, (word >> 28) & 1
        if invalid and mtov and not mark:
            count = word & 0x0FFFFFFF
            base += count << 12
            yield (index, "overflow", base, "", "", 1, 1, gap, 0, count)
        else:
            if mtov:
                base += 4096
            kind = "marker" if mark else ("invalid_photon" if invalid else "photon")
            yield (index, kind, base + (word & 0xFFF), (word >> 16) & 0xFFF,
                   (word >> 12) & 0xF, invalid, mtov, gap, mark, mtov)
        index += 1
    state["base"] = base


def decode_fifo48(data, first_index, state):
    """Yield CSV rows for SPC-630 48-bit FIFO records (header record excluded).

    Examples
    --------
    >>> state = {"base": 0}
    >>> list(decode_fifo48(struct.pack("<HBBH", 0x2123, 1, 4, 2), 1, state))
    [(1, 'photon', 16842754, 291, 4, 0, 1, '', '', 1)]
    """
    base = state["base"]
    index = first_index
    for low, high, routing, macro in struct.iter_unpack("<HBBH", data):
        if low & 0xC000:
            raise ValueError(f"record {index} sets unknown bits 14-15; layout unsupported")
        invalid, mtov = (low >> 12) & 1, (low >> 13) & 1
        if mtov:
            base += 1 << 24
        kind = ("overflow" if mtov else "invalid_photon") if invalid else "photon"
        yield (index, kind, base + (high << 16 | macro), low & 0xFFF, routing,
               invalid, mtov, "", "", mtov)
        index += 1
    state["base"] = base


def companion_set(source, set_path):
    if set_path is not None:
        return set_path
    candidate = source.with_suffix(".set")
    if not candidate.exists():
        raise ValueError(f"companion settings file {candidate.name} not found; pass --set")
    return candidate


def check_module(settings):
    module = settings["module"]
    if module is None:
        raise ValueError("the .set identification does not name the SPC module")
    if module not in SUPPORTED:
        raise ValueError(
            f"{module} FIFO data are unsupported: its record layout could not be verified "
            "against a paired export (supported: " + ", ".join(SUPPORTED) + ")")
    size, mode, fifo_type = SUPPORTED[module]
    params = settings["parameters"]
    for name, expected in (("SP_MODE", mode), ("SP_FIF_TYP", fifo_type)):
        value = params.get(name, {}).get("value")
        if value != str(expected):
            raise ValueError(f"{module} with {name}={value} is unsupported "
                             f"(only {name}={expected} was verified)")
    return module, size


def check_header_record(module, record):
    if module == "SPC-150":
        word = struct.unpack("<I", record)[0]
        if not word >> 31:
            raise ValueError("first record is not an SPC-150 header record (INVALID bit clear)")
        return {"raw_hex": f"0x{word:08x}", "bits_0_23": word & 0xFFFFFF,
                "bits_24_30": (word >> 24) & 0x7F}
    low, high, routing, macro = struct.unpack("<HBBH", record)
    if not low & 0x1000:
        raise ValueError("first record is not an SPC-630 header record (INVALID bit clear)")
    return {"raw_hex": record.hex(), "bytes_2_3_uint16": high | routing << 8,
            "word_0": low, "bytes_4_5_uint16": macro}


def extract(source, output=None, set_path=None, force=False, compress=False):
    """Decode a .spc file; write photons CSV + metadata.json when ``output`` is given."""
    source = Path(source)
    settings = read_set(companion_set(source, set_path))
    with source.open("rb") as handle:
        handle.seek(0, 2)
        file_size = handle.tell()
        handle.seek(0)
        if file_size > SIZE_LIMIT:
            raise ValueError(f"the .spc file exceeds the {SIZE_LIMIT}-byte limit for this reader (--max-bytes)")
        prefix = handle.read(BH_HEADER.size)
        handle.seek(0)
        if looks_like_bh_header(prefix):
            raise ValueError("this is a B&H .set/.sdt file, not a .spc photon stream")
        module, size = check_module(settings)
        if file_size < size or file_size % size:
            raise ValueError(f"file size {file_size} is not a whole number of "
                             f"{size}-byte {module} records (truncated?)")
        digest = hashlib.sha256()
        first = read_exact(handle, size, "header record")
        digest.update(first)
        header_record = check_header_record(module, first)
        decoder = decode_fifo32 if module == "SPC-150" else decode_fifo48
        state = {"base": 0}
        counts = {"photon": 0, "invalid_photon": 0, "overflow": 0, "marker": 0}
        totals = {"gap_records": 0, "last_macrotime_ticks": None}

        def rows():
            index = 1
            while True:
                block = handle.read(size * CHUNK_RECORDS)
                if not block:
                    return
                digest.update(block)
                for row in decoder(block, index, state):
                    counts[row[1]] += 1
                    if row[7] == 1:
                        totals["gap_records"] += 1
                    totals["last_macrotime_ticks"] = row[2]
                    yield row
                index += len(block) // size

        csv_name = "photons.csv.gz" if compress else "photons.csv"
        files = []
        try:
            if output is None:
                for _ in rows():
                    pass
            else:
                output = Path(output)
                if output.exists() and not force:
                    raise ValueError(f"{output} already exists; use --force to reuse it")
                output.mkdir(parents=True, exist_ok=force)
                mode = "w" if force else "x"
                target = output / csv_name
                files.append(target)
                raw = target.open(mode + "b")
                stream = gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) if compress else raw
                with raw, stream, io.TextIOWrapper(stream, encoding="utf-8", newline="") as text:
                    writer = csv.writer(text)
                    writer.writerow(COLUMNS)
                    writer.writerows(rows())
            records = file_size // size
            metadata = {
                "source": source.name,
                "source_sha256": digest.hexdigest(),
                "file_size_bytes": file_size,
                "module": module,
                "module_serial": settings["serial"],
                "record_bytes": size,
                "records_total": records,
                "records_in_csv": records - 1,
                "header_record": header_record,
                "event_counts": counts,
                "gap_records": totals["gap_records"],
                "overflow_ticks_added": state["base"],
                "last_macrotime_ticks": totals["last_macrotime_ticks"],
                "record_layout": LAYOUTS[module],
                "columns": {
                    "record_index": "0-based record position in the file (0 = header record)",
                    "event_type": "photon, invalid_photon, overflow or marker (from flag bits)",
                    "macrotime_ticks": "unwrapped macrotime in raw macro-clock ticks",
                    "microtime_adc": "raw ADC value, not inverted (export tools show 4095-ADC)",
                    "routing": "raw routing field",
                    "flag_invalid": "INVALID bit", "flag_mtov": "MTOV bit",
                    "flag_gap": "GAP bit (empty: no such bit in this layout)",
                    "flag_mark": "MARK bit (empty: no such bit in this layout)",
                    "overflow_count": "macrotime wraps added by this record",
                },
                "macro_clock": {
                    "seconds_column": None,
                    "reason": "the macro-clock period is not verifiable from the samples; "
                              "header-record field kept raw",
                    "unverified_hypothesis_s": (
                        header_record["bits_0_23"] * 1e-10 if module == "SPC-150"
                        else header_record["bytes_2_3_uint16"] * 1e-10),
                    "SP_MTCLK": settings["parameters"].get("SP_MTCLK", {}).get("value"),
                },
                "settings_file": {
                    "sha256": settings["sha256"],
                    "header": settings["header"],
                    "info_text": settings["info_text"],
                    "has_binary_setup": settings["has_binary_setup"],
                    "parameters": settings["parameters"],
                },
            }
            if output is not None:
                target = output / "metadata.json"
                files.append(target)
                with target.open(mode, encoding="utf-8") as stream:
                    json.dump(metadata, stream, indent=2, ensure_ascii=False, allow_nan=False)
                    stream.write("\n")
        except BaseException:
            if output is not None and not force:
                for path in files:
                    path.unlink(missing_ok=True)
                if output.exists() and not any(output.iterdir()):
                    output.rmdir()
            raise
    return {"module": module, "records": file_size // size, "events": counts,
            "csv": csv_name if output is not None else None}


def main():
    global SIZE_LIMIT  # the --max-bytes option overrides the module limit
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("source", type=Path, help=".spc photon stream")
    parser.add_argument("--set", type=Path, help="companion .set (default: same stem)")
    parser.add_argument("--output", type=Path, help="new directory for photons CSV and metadata")
    parser.add_argument("--force", action="store_true", help="reuse an existing output directory")
    parser.add_argument("--max-bytes", type=int, default=SIZE_LIMIT,
                        help=f"refuse inputs larger than this (default {SIZE_LIMIT})")
    parser.add_argument("--gzip", action="store_true", help="write photons.csv.gz")
    args = parser.parse_args()
    SIZE_LIMIT = args.max_bytes
    try:
        summary = extract(args.source, args.output, args.set, args.force, args.gzip)
    except (OSError, ValueError) as error:
        parser.exit(2, f"{parser.prog}: {error}\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
