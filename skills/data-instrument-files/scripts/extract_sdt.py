# SPDX-License-Identifier: MIT
"""Export Becker & Hickl .sdt TCSPC/FLIM data: headers, settings and decay data.

The layout was reverse-engineered from five local samples (no paired exports
exist): a 42-byte file header with a uint16 checksum, identification and setup
text, packed measurement-description blocks, and a chain of data blocks with
22-byte headers. Data are uint16 photon counts in (y, x, time) order with time
fastest; zip-compressed blocks (one deflated member "data_block" or "data_block_NNNNN") are expanded
and CRC-checked by the standard library.

Each block is written as a summed decay (bin, time_s, counts) and an intensity
image (y, x, counts). Blocks with at most TIDY_LIMIT values are also written in
full; --sparse writes every non-zero (y, x, bin) count for any block size.
"""

import argparse
import csv
import hashlib
import io
import json
import re
import struct
import sys
import zipfile
import zlib
from array import array
from pathlib import Path

SIZE_LIMIT = 1024**3  # bytes of .sdt input
TIDY_LIMIT = 1 << 20  # values per block written as a full tidy table
CHUNK_BYTES = 1 << 23
BH_HEADER = struct.Struct("<hIHIHIHIIHHHIHH")
BH_FIELDS = (
    "revision", "info_offset", "info_length", "setup_offset", "setup_length",
    "data_block_offset", "no_of_data_blocks", "data_block_length",
    "meas_desc_block_offset", "no_of_meas_desc_blocks", "meas_desc_block_length",
    "header_valid", "reserved1", "reserved2", "checksum",
)
HEADER_VALID = 0x5555
CHECKSUM_TOTAL = 0x55AA
PARAMETER = re.compile(r"#(\w\w) \[(\w+),(\w),([^\]]*)\]")
BLOCK_HEADER = struct.Struct("<hIIHhII")
BLOCK_FIELDS = ("block_no", "data_offs", "next_block_offs", "block_type",
                "meas_desc_block_no", "lblock_no", "block_length")
COMPRESSED = 0x1000
DATA_TYPE_BITS = 0x0F00  # must be 0: the only verified element type is uint16
# (offset, name, struct code); cross-checked against the #SP setup values of the samples
MEAS_DESC = (
    (0, "time", "9s"), (9, "date", "11s"), (20, "mod_ser_no", "16s"),
    (36, "meas_mode", "h"), (38, "cfd_ll", "f"), (42, "cfd_lh", "f"), (46, "cfd_zc", "f"),
    (50, "cfd_hf", "f"), (54, "syn_zc", "f"), (58, "syn_fd", "h"), (60, "syn_hf", "f"),
    (64, "tac_r", "f"), (68, "tac_g", "h"), (70, "tac_of", "f"), (74, "tac_ll", "f"),
    (78, "tac_lh", "f"), (82, "adc_re", "h"), (84, "eal_de", "h"), (86, "ncx", "h"),
    (88, "ncy", "h"), (90, "page", "h"), (92, "col_t", "f"), (96, "rep_t", "f"),
    (100, "stopt", "h"), (102, "overfl", "c"), (103, "use_motor", "h"), (105, "steps", "h"),
    (107, "offset", "f"), (111, "dither", "h"), (113, "incr", "h"), (115, "mem_bank", "h"),
    (117, "mod_type", "16s"), (133, "syn_th", "f"), (137, "dead_time_comp", "h"),
    (139, "polarity_l", "h"), (141, "polarity_f", "h"), (143, "polarity_p", "h"),
    (145, "linediv", "h"), (147, "accumulate", "h"), (149, "flbck_y", "i"),
    (153, "flbck_x", "i"), (157, "bord_u", "i"), (161, "bord_l", "i"), (165, "pix_time", "f"),
    (169, "pix_clk", "h"), (171, "trigger", "h"), (173, "scan_x", "i"), (177, "scan_y", "i"),
    (181, "scan_rx", "i"), (185, "scan_ry", "i"), (189, "fifo_typ", "h"),
    (191, "epx_div", "i"), (195, "mod_type_code", "H"), (197, "mod_fpga_ver", "H"),
    (199, "overflow_corr_factor", "f"), (203, "adc_zoom", "i"), (207, "cycles", "i"),
    (309, "image_x", "i"), (313, "image_y", "i"), (317, "image_rx", "i"),
    (321, "image_ry", "i"), (327, "mst_clk", "h"),
)
MEAS_DESC_NOTES = {
    "verified_by_setup_text": "values equal the matching SP_* setup parameters in the samples "
                              "(e.g. tac_r=SP_TAC_R, adc_re=SP_ADC_RE, scan_x=SP_SCAN_X, "
                              "image_x=SP_IMG_X, cycles=SP_CYCLES, mst_clk=SP_MST_CLK)",
    "unverified_names": ["steps", "use_motor", "offset", "incr", "mem_bank", "overfl"],
    "raw_tail": "bytes after 211 other than the decoded image fields are kept as hex",
}


def read_exact(handle, count, label):
    value = handle.read(count)
    if len(value) != count:
        raise ValueError(f"truncated {label}")
    return value


def parse_bh_header(data):
    """Return the common 42-byte B&H file header as a dict, after validation.

    Examples
    --------
    >>> words = [0] * 21
    >>> words[1] = 42; words[16] = HEADER_VALID
    >>> words[20] = (CHECKSUM_TOTAL - sum(words)) % 65536
    >>> parse_bh_header(struct.pack("<21H", *words))["header_valid"] == HEADER_VALID
    True
    """
    if len(data) < BH_HEADER.size:
        raise ValueError("truncated B&H file header")
    fields = dict(zip(BH_FIELDS, BH_HEADER.unpack_from(data)))
    if fields["header_valid"] != HEADER_VALID or fields["info_offset"] != BH_HEADER.size:
        raise ValueError("not a Becker & Hickl .sdt header (validity word or info offset)")
    if sum(struct.unpack_from("<21H", data)) % 65536 != CHECKSUM_TOTAL:
        raise ValueError("B&H file header checksum mismatch")
    return fields


def text_of(raw):
    return raw.split(b"\0", 1)[0].decode("latin-1")


def parse_meas_desc(raw):
    """Decode the known fields of one measurement-description block.

    Fields beyond the block length are omitted; floats are the float32 values.

    Examples
    --------
    >>> block = bytearray(203)
    >>> struct.pack_into("<fhf", block, 64, 2.5e-8, 4, 0.0)
    >>> struct.pack_into("<h", block, 82, 256)
    >>> fields = parse_meas_desc(bytes(block))
    >>> fields["tac_r"], fields["tac_g"], fields["adc_re"]
    (2.5000000292152436e-08, 4, 256)
    """
    fields = {}
    for offset, name, code in MEAS_DESC:
        size = struct.calcsize("<" + code)
        if offset + size > len(raw):
            continue
        value = struct.unpack_from("<" + code, raw, offset)[0]
        fields[name] = text_of(value) if isinstance(value, bytes) else value
    if len(raw) > 211:
        fields["stop_info_fcs_info_hex"] = raw[211:309].hex()
        tail = raw[329:].rstrip(b"\0")
        fields["bytes_325_327_hex"] = raw[325:327].hex()
        fields["tail_from_329_hex_without_trailing_zeros"] = tail.hex()
    return fields


def block_shape(desc, length):
    """Return (y, x, bins) for a uint16 block of ``length`` bytes.

    Examples
    --------
    >>> block_shape({"adc_re": 256, "scan_x": 4, "scan_y": 2}, 2 * 4 * 256 * 2)
    (2, 4, 256)
    """
    bins = desc.get("adc_re", 0)
    if bins <= 0 or length % (2 * bins):
        raise ValueError("block length is not a whole number of ADC-resolution curves")
    for x_name, y_name in (("image_x", "image_y"), ("scan_x", "scan_y")):
        x, y = desc.get(x_name, 0), desc.get(y_name, 0)
        if x > 0 and y > 0 and x * y * bins * 2 == length:
            return y, x, bins
    if length == 2 * bins:
        return 1, 1, bins
    raise ValueError("cannot match the block length to image_x/y or scan_x/y; "
                     "unsupported data arrangement")


def read_layout(handle, file_size):
    """Read and validate headers, texts, measurement descriptions and the block chain."""
    head = read_exact(handle, BH_HEADER.size, "file header")
    header = parse_bh_header(head)
    if header["no_of_data_blocks"] == 0:
        raise ValueError("the file holds no data blocks (a .set settings file?)")
    for name in ("info", "setup"):
        if header[f"{name}_offset"] + header[f"{name}_length"] > file_size:
            raise ValueError(f"{name} section points outside the file")
    handle.seek(header["info_offset"])
    info = read_exact(handle, header["info_length"], "info text").decode("latin-1")
    if not info.startswith("*IDENTIFICATION") or "*END" not in info:
        raise ValueError("identification text is missing")
    ident = re.search(r"ID\s*:\s*\x04?([^\x04\r\n]*)", info)
    ident = ident.group(1).strip() if ident else ""
    if ident not in ("SPC Setup & Data File", "SPC FCS Data File"):
        raise ValueError(f"unsupported B&H file identification {ident!r}")
    handle.seek(header["setup_offset"])
    setup = read_exact(handle, header["setup_length"], "setup section")
    setup_text = setup.split(b"BIN_PARA_BEGIN:", 1)[0].decode("latin-1")
    if not setup_text.startswith("*SETUP"):
        raise ValueError("setup text does not start with *SETUP")
    params = {}
    for group, name, kind, value in PARAMETER.findall(setup_text):
        params[name] = {"group": group, "type": kind, "value": value}

    descs = []
    count, length = header["no_of_meas_desc_blocks"], header["meas_desc_block_length"]
    if not count or length < 203:
        raise ValueError("measurement description blocks are missing or too short")
    handle.seek(header["meas_desc_block_offset"])
    for _ in range(count):
        descs.append(parse_meas_desc(read_exact(handle, length, "measurement description")))

    blocks = []
    position = header["data_block_offset"]
    while position != file_size:
        if len(blocks) >= header["no_of_data_blocks"] or not position < file_size:
            raise ValueError("data block chain does not end at the end of the file")
        handle.seek(position)
        block = dict(zip(BLOCK_FIELDS, BLOCK_HEADER.unpack(
            read_exact(handle, BLOCK_HEADER.size, "data block header"))))
        if block["data_offs"] != position + BLOCK_HEADER.size:
            raise ValueError("data block header does not precede its data")
        if not block["data_offs"] < block["next_block_offs"] <= file_size:
            raise ValueError("data block points outside the file (truncated?)")
        if block["block_type"] & DATA_TYPE_BITS:
            raise ValueError(f"block type 0x{block['block_type']:04x}: element type other "
                             "than uint16 is unsupported")
        if not 0 <= block["meas_desc_block_no"] < count:
            raise ValueError("data block refers to a missing measurement description")
        block["header_offset"] = position
        block["stored_bytes"] = block["next_block_offs"] - block["data_offs"]
        block["compressed"] = bool(block["block_type"] & COMPRESSED)
        if not block["compressed"] and block["stored_bytes"] != block["block_length"]:
            raise ValueError("uncompressed block size does not match its header")
        desc = descs[block["meas_desc_block_no"]]
        block["shape_y_x_bins"] = block_shape(desc, block["block_length"])
        tac_g = desc["tac_g"] or 1
        block["time_per_bin_s"] = desc["tac_r"] / (tac_g * desc["adc_re"])
        blocks.append(block)
        position = block["next_block_offs"]
    if len(blocks) != header["no_of_data_blocks"]:
        raise ValueError("number of data blocks differs from the file header")
    return {"header": header, "info_text": info.rstrip("\0"), "identification": ident,
            "setup_text": setup_text.rstrip("\0"), "binary_setup": len(setup) > len(setup_text),
            "parameters": params, "measurement_descriptions": descs, "blocks": blocks}


def block_chunks(handle, block):
    """Yield the uncompressed little-endian uint16 payload of one block in chunks."""
    handle.seek(block["data_offs"])
    if not block["compressed"]:
        left = block["block_length"]
        while left:
            data = read_exact(handle, min(CHUNK_BYTES, left), "data block")
            left -= len(data)
            yield data
        return
    payload = read_exact(handle, block["stored_bytes"], "compressed data block")
    try:
        archive = zipfile.ZipFile(io.BytesIO(payload))
    except zipfile.BadZipFile as error:
        raise ValueError(f"compressed block is not a readable zip archive: {error}") from error
    with archive:
        members = archive.infolist()
        # SPCM writes "data_block"; newer versions write "data_block_00001" etc.
        if len(members) != 1 or not members[0].filename.startswith("data_block"):
            raise ValueError("compressed block is not a single 'data_block*' zip member")
        member = members[0]
        if member.compress_type not in (zipfile.ZIP_STORED, zipfile.ZIP_DEFLATED):
            raise ValueError("unsupported zip compression method")
        if member.file_size != block["block_length"]:
            raise ValueError("zip member size differs from the block length")
        block["zip_crc32"] = f"0x{member.CRC:08x}"
        with archive.open(member) as stream:  # zipfile verifies the CRC at the end
            total = 0
            while True:
                try:
                    data = stream.read(CHUNK_BYTES)
                except (zipfile.BadZipFile, zlib.error, EOFError) as error:
                    raise ValueError(f"corrupt compressed block: {error}") from error
                if not data:
                    break
                total += len(data)
                yield data
        if total != block["block_length"]:
            raise ValueError("decompressed size differs from the block length")


def summarise_block(handle, block, sparse_rows=None, tidy_rows=None):
    """Return (decay, intensity) sums of one block; optionally emit value rows."""
    y_size, x_size, bins = block["shape_y_x_bins"]
    decay = [0] * bins
    intensity = []
    pending = b""
    pixel_bytes = 2 * bins
    zero_pixel = bytes(pixel_bytes)
    for data in block_chunks(handle, block):
        data = pending + data
        usable = len(data) - len(data) % pixel_bytes
        pending = data[usable:]
        if not usable:
            continue
        chunk = memoryview(data)[:usable]
        values = array("H")
        values.frombytes(chunk)
        if sys.byteorder == "big":
            values.byteswap()
        if data.count(b"\0", 0, usable) == usable:
            intensity.extend([0] * (usable // pixel_bytes))
            if tidy_rows is not None:
                for pixel in range(len(intensity) - usable // pixel_bytes, len(intensity)):
                    tidy_rows.writerows((pixel // x_size, pixel % x_size, t, 0)
                                        for t in range(bins))
            continue
        for t in range(bins):
            decay[t] += sum(values[t::bins])
        first = len(intensity)
        for local in range(usable // pixel_bytes):
            start = local * bins
            pixel = first + local
            if chunk[start * 2:(start + bins) * 2] == zero_pixel:
                intensity.append(0)
                counts = None
            else:
                counts = values[start:start + bins]
                intensity.append(sum(counts))
            y, x = divmod(pixel, x_size)
            if tidy_rows is not None:
                tidy_rows.writerows((y, x, t, counts[t] if counts else 0) for t in range(bins))
            if sparse_rows is not None and counts:
                sparse_rows.writerows((y, x, t, c) for t, c in enumerate(counts) if c)
    if pending or len(intensity) != y_size * x_size:
        raise ValueError("block data do not fill the declared shape")
    if sum(decay) != sum(intensity):
        raise ValueError("internal check failed: decay and intensity sums differ")
    return decay, intensity


def open_new(path, force, files):
    files.append(path)
    return path.open("w" if force else "x", encoding="utf-8", newline="")


def extract(source, output=None, force=False, sparse=False):
    """Read a .sdt file; write CSV files and metadata.json when ``output`` is given."""
    source = Path(source)
    files = []
    with source.open("rb") as handle:
        handle.seek(0, 2)
        file_size = handle.tell()
        handle.seek(0)
        if file_size > SIZE_LIMIT:
            raise ValueError(f"the .sdt file exceeds the {SIZE_LIMIT}-byte limit for this reader (--max-bytes)")
        layout = read_layout(handle, file_size)
        if output is not None:
            output = Path(output)
            if output.exists() and not force:
                raise ValueError(f"{output} already exists; use --force to reuse it")
            output.mkdir(parents=True, exist_ok=force)
        try:
            for number, block in enumerate(layout["blocks"]):
                y_size, x_size, bins = block["shape_y_x_bins"]
                step = block["time_per_bin_s"]
                tidy = sparse_file = None
                writers = {}
                if output is not None and y_size * x_size * bins <= TIDY_LIMIT:
                    tidy = open_new(output / f"block{number}_values.csv", force, files)
                    writers["tidy_rows"] = csv.writer(tidy)
                    writers["tidy_rows"].writerow(("y", "x", "bin", "counts"))
                if output is not None and sparse:
                    sparse_file = open_new(output / f"block{number}_nonzero.csv", force, files)
                    writers["sparse_rows"] = csv.writer(sparse_file)
                    writers["sparse_rows"].writerow(("y", "x", "bin", "counts"))
                try:
                    decay, intensity = summarise_block(handle, block, **writers)
                finally:
                    for stream in (tidy, sparse_file):
                        if stream is not None:
                            stream.close()
                peak = max(range(len(intensity)), key=intensity.__getitem__)
                block["sum_counts"] = sum(decay)
                block["nonzero_pixels"] = sum(1 for value in intensity if value)
                block["max_pixel_y_x_counts"] = (*divmod(peak, x_size), intensity[peak])
                block["first_nonzero_bin"] = next((t for t, c in enumerate(decay) if c), None)
                if output is None:
                    continue
                with open_new(output / f"block{number}_decay.csv", force, files) as stream:
                    rows = csv.writer(stream)
                    rows.writerow(("bin", "time_s", "counts"))
                    rows.writerows((t, t * step, c) for t, c in enumerate(decay))
                with open_new(output / f"block{number}_intensity.csv", force, files) as stream:
                    rows = csv.writer(stream)
                    rows.writerow(("y", "x", "counts"))
                    rows.writerows((*divmod(p, x_size), c) for p, c in enumerate(intensity))
            handle.seek(0)
            digest = hashlib.sha256()
            while data := handle.read(CHUNK_BYTES):
                digest.update(data)
            params = layout["parameters"]
            metadata = {
                "source": source.name,
                "source_sha256": digest.hexdigest(),
                "file_size_bytes": file_size,
                "identification": layout["identification"],
                "file_header": layout["header"],
                "data_arrangement": "uint16 little-endian counts, (y, x, bin), bin fastest; "
                                    "y/x order inferred, not verifiable on square images",
                "time_axis": "time_s = bin * tac_r / (tac_g * adc_re), bin left edge from "
                             "the TAC start; compare SP_TAC_TC",
                "SP_TAC_TC": params.get("SP_TAC_TC", {}).get("value"),
                "blocks": layout["blocks"],
                "outputs": {
                    "blockN_decay.csv": "bin, time_s, counts summed over all pixels",
                    "blockN_intensity.csv": "y, x, counts summed over all bins",
                    "blockN_values.csv": f"full tidy table, only when <= {TIDY_LIMIT} values",
                    "blockN_nonzero.csv": "non-zero (y, x, bin) counts, only with --sparse",
                },
                "measurement_descriptions": layout["measurement_descriptions"],
                "measurement_description_notes": MEAS_DESC_NOTES,
                "info_text": layout["info_text"],
                "setup_has_binary_part": layout["binary_setup"],
                "setup_text": layout["setup_text"],
                "parameters": params,
            }
            if output is not None:
                with open_new(output / "metadata.json", force, files) as stream:
                    json.dump(metadata, stream, indent=2, ensure_ascii=False, allow_nan=False)
                    stream.write("\n")
        except BaseException:
            if output is not None and not force:
                for path in files:
                    path.unlink(missing_ok=True)
                if output.exists() and not any(output.iterdir()):
                    output.rmdir()
            raise
    return {"blocks": [{"shape_y_x_bins": block["shape_y_x_bins"],
                        "compressed": block["compressed"], "sum_counts": block["sum_counts"]}
                       for block in layout["blocks"]]}


def main():
    global SIZE_LIMIT  # the --max-bytes option overrides the module limit
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("source", type=Path)
    parser.add_argument("--output", type=Path, help="new directory for CSV files and metadata")
    parser.add_argument("--force", action="store_true", help="reuse an existing output directory")
    parser.add_argument("--max-bytes", type=int, default=SIZE_LIMIT,
                        help=f"refuse inputs larger than this (default {SIZE_LIMIT})")
    parser.add_argument("--sparse", action="store_true", help="also write non-zero counts")
    args = parser.parse_args()
    SIZE_LIMIT = args.max_bytes
    try:
        summary = extract(args.source, args.output, args.force, args.sparse)
    except (OSError, ValueError) as error:
        parser.exit(2, f"{parser.prog}: {error}\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
