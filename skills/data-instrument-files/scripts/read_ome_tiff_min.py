# SPDX-License-Identifier: MIT
"""Minimal reader for single-file OME-TIFF exports (grayscale, 8/16-bit).

Reads a classic TIFF (little- or big-endian), follows the IFD chain, decodes
strip-organised planes and maps every IFD to its (Z, C, T) position using the
OME-XML stored in the ImageDescription tag of the first IFD. It exists to
check other readers against vendor/Bio-Formats OME-TIFF exports.

Supported: classic TIFF ("II*\\0" or "MM\\0*"), one sample per pixel, unsigned
8- or 16-bit integers, chunky planar configuration, strips, compression 1
(none) or 5 (LZW without predictor), photometric 0/1 (grayscale) or 3 (palette;
the raw sample values are returned and the colour map is ignored).

Rejected with a clear error: BigTIFF, tiles, any other compression, predictors,
signed/float samples, multi-sample pixels, OME-XML that points to other files.

Note on LZW: the brief asked for compression=1 only, but the paired export of
the local sample uses LZW (tag 259 = 5 in all 32 IFDs), so a small LZW decoder
written from general knowledge of the TIFF LZW scheme is included.

Independent implementation using only the Python standard library.

Examples
--------
>>> import io, struct
>>> header = b"II*\\x00" + struct.pack("<I", 8)
>>> try:
...     read_tiff_header(io.BytesIO(header[:6]))
... except TiffError as error:
...     print(error)
truncated file: needed 8 bytes at offset 0, got 6
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import struct
import sys
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path
from typing import BinaryIO

READER_NAME = "read_ome_tiff_min"
READER_VERSION = "1.0.0"

MAX_FILE_BYTES = 4 * 1024**3
MAX_IFDS = 100_000
MAX_TAGS_PER_IFD = 1_000
MAX_DESCRIPTION_BYTES = 64 * 1024**2
MAX_PLANE_BYTES = 1024**3

TYPE_SIZES = {1: 1, 2: 1, 3: 2, 4: 4, 5: 8, 6: 1, 7: 1, 8: 2, 9: 4, 10: 8, 11: 4, 12: 8, 16: 8}
TYPE_CODES = {1: "B", 3: "H", 4: "I", 6: "b", 8: "h", 9: "i", 16: "Q"}

TAG_WIDTH = 256
TAG_HEIGHT = 257
TAG_BITS = 258
TAG_COMPRESSION = 259
TAG_PHOTOMETRIC = 262
TAG_DESCRIPTION = 270
TAG_STRIP_OFFSETS = 273
TAG_SAMPLES = 277
TAG_ROWS_PER_STRIP = 278
TAG_STRIP_COUNTS = 279
TAG_PLANAR = 284
TAG_PREDICTOR = 317
TAG_TILE_WIDTH = 322
TAG_SAMPLE_FORMAT = 339

LZW_CLEAR = 256
LZW_EOI = 257


class TiffError(ValueError):
    """Raised when a TIFF/OME-TIFF file is malformed or unsupported."""


@dataclass
class Ifd:
    """Decoded description of one image file directory."""

    offset: int
    width: int
    height: int
    bits: int
    compression: int
    photometric: int
    predictor: int
    rows_per_strip: int
    strip_offsets: list[int]
    strip_byte_counts: list[int]


@dataclass
class OmeInfo:
    """The subset of OME-XML needed to place IFDs in (Z, C, T)."""

    dimension_order: str
    size_x: int
    size_y: int
    size_z: int
    size_c: int
    size_t: int
    pixel_type: str
    physical_sizes: dict[str, tuple[float | None, str | None]]
    time_increment: tuple[float | None, str | None]
    channel_names: list[str | None]
    ifd_to_zct: dict[int, tuple[int, int, int]] = field(default_factory=dict)


@dataclass
class TiffFile:
    """A parsed TIFF: byte order, IFD chain and optional OME metadata."""

    path: Path
    byte_order: str
    ifds: list[Ifd]
    description: bytes | None
    ome: OmeInfo | None


def read_exact(handle: BinaryIO, offset: int, size: int) -> bytes:
    """Read exactly ``size`` bytes at ``offset``.

    Parameters
    ----------
    handle : BinaryIO
        Binary file object opened for reading.
    offset, size : int
        Absolute position and number of bytes.

    Returns
    -------
    bytes
        The requested bytes.

    Raises
    ------
    TiffError
        If the file ends before ``size`` bytes are available.

    Examples
    --------
    >>> import io
    >>> read_exact(io.BytesIO(b"abcdef"), 2, 3)
    b'cde'
    """
    if offset < 0 or size < 0:
        raise TiffError(f"invalid read request: offset {offset}, size {size}")
    handle.seek(offset)
    data = handle.read(size)
    if len(data) != size:
        raise TiffError(f"truncated file: needed {size} bytes at offset {offset}, got {len(data)}")
    return data


def read_tiff_header(handle: BinaryIO) -> tuple[str, int]:
    """Return the struct byte-order prefix and the first IFD offset.

    Parameters
    ----------
    handle : BinaryIO
        Binary file object positioned anywhere.

    Returns
    -------
    tuple[str, int]
        ``("<" or ">", first_ifd_offset)``.

    Raises
    ------
    TiffError
        If the signature is not classic TIFF (BigTIFF is rejected).

    Examples
    --------
    >>> import io, struct
    >>> read_tiff_header(io.BytesIO(b"II*\\x00" + struct.pack("<I", 8)))
    ('<', 8)
    """
    head = read_exact(handle, 0, 8)
    if head[:2] == b"II":
        order = "<"
    elif head[:2] == b"MM":
        order = ">"
    else:
        raise TiffError("not a TIFF file (byte-order mark is neither II nor MM)")
    (magic,) = struct.unpack(order + "H", head[2:4])
    if magic == 43:
        raise TiffError("BigTIFF (version 43) is not supported by this minimal reader")
    if magic != 42:
        raise TiffError(f"not a TIFF file (version {magic}, expected 42)")
    (first,) = struct.unpack(order + "I", head[4:8])
    if first < 8:
        raise TiffError(f"invalid first IFD offset {first}")
    return order, first


def _tag_values(handle: BinaryIO, order: str, entry: bytes) -> tuple[int, list[int] | bytes]:
    tag, typ, count = struct.unpack(order + "HHI", entry[:8])
    if typ not in TYPE_SIZES:
        raise TiffError(f"tag {tag}: unknown field type {typ}")
    nbytes = TYPE_SIZES[typ] * count
    if tag == TAG_DESCRIPTION and nbytes > MAX_DESCRIPTION_BYTES:
        raise TiffError(f"ImageDescription of {nbytes} bytes exceeds the limit")
    if nbytes <= 4:
        raw = entry[8 : 8 + nbytes]
    else:
        (pointer,) = struct.unpack(order + "I", entry[8:12])
        raw = read_exact(handle, pointer, nbytes)
    if typ in (2, 7):
        return tag, raw
    if typ not in TYPE_CODES:
        return tag, []
    return tag, list(struct.unpack(f"{order}{count}{TYPE_CODES[typ]}", raw))


def _single(tags: dict, tag: int, default: int | None = None) -> int:
    if tag not in tags:
        if default is None:
            raise TiffError(f"required tag {tag} is missing")
        return default
    values = tags[tag]
    if isinstance(values, bytes) or len(values) != 1:
        raise TiffError(f"tag {tag} must hold one integer")
    return int(values[0])


def _read_ifd(handle: BinaryIO, order: str, offset: int, file_size: int) -> tuple[Ifd, int, dict]:
    if offset + 2 > file_size:
        raise TiffError(f"IFD offset {offset} lies beyond the end of the file")
    (count,) = struct.unpack(order + "H", read_exact(handle, offset, 2))
    if count == 0 or count > MAX_TAGS_PER_IFD:
        raise TiffError(f"IFD at {offset} declares {count} tags")
    body = read_exact(handle, offset + 2, 12 * count + 4)
    tags: dict[int, list[int] | bytes] = {}
    for i in range(count):
        tag, values = _tag_values(handle, order, body[12 * i : 12 * i + 12])
        tags[tag] = values
    (next_offset,) = struct.unpack(order + "I", body[-4:])
    if TAG_TILE_WIDTH in tags:
        raise TiffError("tiled TIFF is not supported (only strips)")
    width = _single(tags, TAG_WIDTH)
    height = _single(tags, TAG_HEIGHT)
    bits_values = tags.get(TAG_BITS, [1])
    if isinstance(bits_values, bytes) or len(bits_values) != 1:
        raise TiffError("only one sample per pixel is supported")
    bits = int(bits_values[0])
    samples = _single(tags, TAG_SAMPLES, 1)
    compression = _single(tags, TAG_COMPRESSION, 1)
    photometric = _single(tags, TAG_PHOTOMETRIC)
    predictor = _single(tags, TAG_PREDICTOR, 1)
    planar = _single(tags, TAG_PLANAR, 1)
    sample_values = tags.get(TAG_SAMPLE_FORMAT, [1])
    if samples != 1:
        raise TiffError(f"SamplesPerPixel={samples} is not supported (grayscale only)")
    if bits not in (8, 16):
        raise TiffError(f"BitsPerSample={bits} is not supported (8 or 16 only)")
    if compression not in (1, 5):
        raise TiffError(f"compression {compression} is not supported (only 1=none and 5=LZW)")
    if predictor != 1:
        raise TiffError(f"predictor {predictor} is not supported")
    if photometric not in (0, 1, 3):
        raise TiffError(f"photometric interpretation {photometric} is not supported")
    if planar != 1:
        raise TiffError(f"PlanarConfiguration={planar} is not supported")
    if isinstance(sample_values, bytes) or any(v != 1 for v in sample_values):
        raise TiffError(f"SampleFormat {sample_values} is not supported (unsigned integers only)")
    if width <= 0 or height <= 0:
        raise TiffError(f"invalid image size {width}x{height}")
    offsets = tags.get(TAG_STRIP_OFFSETS)
    counts = tags.get(TAG_STRIP_COUNTS)
    if not offsets or not counts or isinstance(offsets, bytes) or isinstance(counts, bytes):
        raise TiffError("StripOffsets/StripByteCounts missing")
    if len(offsets) != len(counts):
        raise TiffError("StripOffsets and StripByteCounts differ in length")
    rows = min(_single(tags, TAG_ROWS_PER_STRIP, height), height)
    if rows <= 0 or len(offsets) != -(-height // rows):
        raise TiffError(f"{len(offsets)} strips do not match height {height} / RowsPerStrip {rows}")
    for start, size in zip(offsets, counts):
        if start + size > file_size:
            raise TiffError(f"strip at {start} (+{size} bytes) runs past the end of the file")
    ifd = Ifd(offset, width, height, bits, compression, photometric, predictor, rows,
              [int(v) for v in offsets], [int(v) for v in counts])
    return ifd, next_offset, tags


def lzw_decode(data: bytes, expected: int) -> bytes:
    """Decode one TIFF LZW strip (MSB-first codes, 9-12 bits, early change).

    Parameters
    ----------
    data : bytes
        Compressed strip.
    expected : int
        Number of decoded bytes the strip must produce.

    Returns
    -------
    bytes
        Exactly ``expected`` decoded bytes.

    Raises
    ------
    TiffError
        On invalid codes, old-style (LSB-first) LZW, or a wrong decoded size.

    Examples
    --------
    >>> # Clear, 'A', 'B', code 258 ('AB'), EOI with 9-bit codes, MSB first.
    >>> codes = [256, 65, 66, 258, 257]
    >>> bits = "".join(format(c, "09b") for c in codes)
    >>> bits += "0" * (-len(bits) % 8)
    >>> lzw_decode(int(bits, 2).to_bytes(len(bits) // 8, "big"), 4)
    b'ABAB'
    """
    if data[:2] == b"\x00\x01":
        raise TiffError("old-style (LSB-first) LZW is not supported")
    padded = data + b"\x00\x00\x00"
    total_bits = len(data) * 8
    out = bytearray()
    table: list[bytes] = []
    width = 9
    previous: bytes | None = None
    bitpos = 0
    started = False
    while bitpos + width <= total_bits:
        byte = bitpos >> 3
        window = (padded[byte] << 16) | (padded[byte + 1] << 8) | padded[byte + 2]
        code = (window >> (24 - (bitpos & 7) - width)) & ((1 << width) - 1)
        bitpos += width
        if code == LZW_CLEAR:
            table = [bytes([i]) for i in range(256)] + [b"", b""]
            width = 9
            previous = None
            started = True
            continue
        if code == LZW_EOI:
            break
        if not started:
            raise TiffError("LZW strip does not start with a Clear code")
        if previous is None:
            if code > 255:
                raise TiffError(f"LZW code {code} invalid after Clear")
            entry = table[code]
        elif code < len(table):
            entry = table[code]
            table.append(previous + entry[:1])
        elif code == len(table):
            entry = previous + previous[:1]
            table.append(entry)
        else:
            raise TiffError(f"LZW code {code} beyond table size {len(table)}")
        out += entry
        previous = entry
        if len(table) >= 4096:
            raise TiffError("LZW table overflow (missing Clear code)")
        if len(table) >= (1 << width) - 1 and width < 12:
            width += 1
    if len(out) < expected:
        raise TiffError(f"LZW strip decoded to {len(out)} bytes, expected {expected}")
    return bytes(out[:expected])


def _local(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def _float_or_none(text: str | None) -> float | None:
    return None if text is None else float(text)


def parse_ome_xml(raw: bytes, file_name: str | None = None) -> OmeInfo:
    """Parse the OME-XML of a single-image OME-TIFF.

    Parameters
    ----------
    raw : bytes
        ImageDescription contents (a trailing NUL is allowed).
    file_name : str or None
        Base name of the TIFF; TiffData pointing to another file is rejected.

    Returns
    -------
    OmeInfo
        Sizes, physical sizes, channel names and the IFD -> (Z, C, T) map.

    Raises
    ------
    TiffError
        If the XML is not OME, has a DTD, several images, or refers to
        other files.

    Examples
    --------
    >>> xml = (b'<OME xmlns="http://www.openmicroscopy.org/Schemas/OME/2016-06">'
    ...        b'<Image ID="Image:0"><Pixels DimensionOrder="XYZCT" SizeX="2" SizeY="2"'
    ...        b' SizeZ="3" SizeC="1" SizeT="1" Type="uint8"><Channel ID="Channel:0:0"/>'
    ...        b'<TiffData/></Pixels></Image></OME>')
    >>> parse_ome_xml(xml).ifd_to_zct
    {0: (0, 0, 0), 1: (1, 0, 0), 2: (2, 0, 0)}
    """
    text = raw.rstrip(b"\x00")
    if b"<!DOCTYPE" in text or b"<!ENTITY" in text:
        raise TiffError("OME-XML with DTD/entities is refused")
    try:
        root = ET.fromstring(text)
    except ET.ParseError as error:
        raise TiffError(f"ImageDescription is not valid XML: {error}") from error
    if _local(root.tag) != "OME":
        raise TiffError("ImageDescription is not OME-XML")
    images = [el for el in root if _local(el.tag) == "Image"]
    if len(images) != 1:
        raise TiffError(f"{len(images)} OME images found; only single-image files are supported")
    pixels = [el for el in images[0] if _local(el.tag) == "Pixels"]
    if len(pixels) != 1:
        raise TiffError("OME Image must contain exactly one Pixels element")
    px = pixels[0]
    try:
        order = px.attrib["DimensionOrder"]
        sizes = {axis: int(px.attrib[f"Size{axis}"]) for axis in "XYZCT"}
        pixel_type = px.attrib["Type"]
    except (KeyError, ValueError) as error:
        raise TiffError(f"OME Pixels lacks a valid attribute: {error}") from error
    if sorted(order) != sorted("XYZCT") or not order.startswith("XY"):
        raise TiffError(f"unsupported DimensionOrder {order!r}")
    physical = {
        axis: (_float_or_none(px.attrib.get(f"PhysicalSize{axis}")), px.attrib.get(f"PhysicalSize{axis}Unit"))
        for axis in "XYZ"
    }
    time_inc = (_float_or_none(px.attrib.get("TimeIncrement")), px.attrib.get("TimeIncrementUnit"))
    channels = [el.attrib.get("Name") for el in px if _local(el.tag) == "Channel"]
    info = OmeInfo(order, sizes["X"], sizes["Y"], sizes["Z"], sizes["C"], sizes["T"], pixel_type,
                   physical, time_inc, channels)
    total = sizes["Z"] * sizes["C"] * sizes["T"]
    inner = order[2:]

    def zct(linear: int) -> tuple[int, int, int]:
        pos = {}
        for axis in inner:
            pos[axis] = linear % sizes[axis]
            linear //= sizes[axis]
        return pos["Z"], pos["C"], pos["T"]

    def linear_of(z: int, c: int, t: int) -> int:
        values = {"Z": z, "C": c, "T": t}
        linear = 0
        for axis in reversed(inner):
            linear = linear * sizes[axis] + values[axis]
        return linear

    for td in (el for el in px if _local(el.tag) == "TiffData"):
        for child in td:
            if _local(child.tag) == "UUID":
                other = child.attrib.get("FileName")
                if other is not None and file_name is not None and other != file_name:
                    raise TiffError(f"TiffData refers to another file ({other}); multi-file OME-TIFF unsupported")
        try:
            ifd = int(td.attrib.get("IFD", 0))
            first = linear_of(int(td.attrib.get("FirstZ", 0)), int(td.attrib.get("FirstC", 0)),
                              int(td.attrib.get("FirstT", 0)))
            count = int(td.attrib["PlaneCount"]) if "PlaneCount" in td.attrib else (
                1 if any(k in td.attrib for k in ("IFD", "FirstZ", "FirstC", "FirstT")) else total)
        except ValueError as error:
            raise TiffError(f"invalid TiffData attribute: {error}") from error
        for k in range(count):
            if first + k >= total:
                raise TiffError("TiffData maps beyond SizeZ*SizeC*SizeT")
            info.ifd_to_zct[ifd + k] = zct(first + k)
    if len(set(info.ifd_to_zct.values())) != len(info.ifd_to_zct):
        raise TiffError("TiffData maps two IFDs to the same plane")
    return info


def read_tiff(path: str | os.PathLike, max_bytes: int = MAX_FILE_BYTES) -> TiffFile:
    """Parse a TIFF file: header, full IFD chain and OME-XML if present.

    Parameters
    ----------
    path : str or os.PathLike
        TIFF file.
    max_bytes : int
        Refuse larger files.

    Returns
    -------
    TiffFile
        Parsed structure; pixel data is read with :func:`read_plane`.

    Raises
    ------
    TiffError
        If the file is not a supported TIFF.

    Examples
    --------
    >>> try:
    ...     read_tiff(__file__)
    ... except TiffError as error:
    ...     print(error)
    not a TIFF file (byte-order mark is neither II nor MM)
    """
    path = Path(path)
    if not path.is_file():
        raise TiffError(f"file not found: {path}")
    size = path.stat().st_size
    if size > max_bytes:
        raise TiffError(f"file is {size} bytes, above the limit of {max_bytes}")
    with path.open("rb") as handle:
        order, offset = read_tiff_header(handle)
        ifds: list[Ifd] = []
        seen: set[int] = set()
        description = None
        while offset:
            if offset in seen:
                raise TiffError(f"IFD chain loops back to offset {offset}")
            if len(ifds) >= MAX_IFDS:
                raise TiffError("too many IFDs")
            seen.add(offset)
            ifd, offset, tags = _read_ifd(handle, order, offset, size)
            if not ifds and isinstance(tags.get(TAG_DESCRIPTION), bytes):
                description = tags[TAG_DESCRIPTION]
            ifds.append(ifd)
    ome = None
    if description is not None and b"<OME" in description:
        ome = parse_ome_xml(description, path.name)
        bad = [i for i in ome.ifd_to_zct if i >= len(ifds)]
        if bad:
            raise TiffError(f"OME-XML maps IFD {bad[0]} but the file has {len(ifds)} IFDs")
    return TiffFile(path, order, ifds, description, ome)


def read_plane(tiff: TiffFile, index: int) -> bytes:
    """Return the samples of IFD ``index`` as little-endian bytes, row-major.

    Parameters
    ----------
    tiff : TiffFile
        Result of :func:`read_tiff`.
    index : int
        IFD number (0-based).

    Returns
    -------
    bytes
        ``height * width * bits // 8`` bytes; 16-bit samples little-endian.

    Raises
    ------
    TiffError
        If a strip is truncated or decodes to the wrong size.

    Examples
    --------
    >>> callable(read_plane)
    True
    """
    if not 0 <= index < len(tiff.ifds):
        raise TiffError(f"IFD {index} does not exist ({len(tiff.ifds)} IFDs)")
    ifd = tiff.ifds[index]
    row_bytes = ifd.width * ifd.bits // 8
    total = row_bytes * ifd.height
    if total > MAX_PLANE_BYTES:
        raise TiffError(f"plane of {total} bytes exceeds the limit")
    out = bytearray()
    with tiff.path.open("rb") as handle:
        for k, (start, size) in enumerate(zip(ifd.strip_offsets, ifd.strip_byte_counts)):
            rows = min(ifd.rows_per_strip, ifd.height - k * ifd.rows_per_strip)
            expected = rows * row_bytes
            raw = read_exact(handle, start, size)
            if ifd.compression == 1:
                if size < expected:
                    raise TiffError(f"strip {k} has {size} bytes, expected {expected}")
                out += raw[:expected]
            else:
                out += lzw_decode(raw, expected)
    if ifd.bits == 16 and tiff.byte_order == ">":
        swapped = bytearray(len(out))
        swapped[0::2] = out[1::2]
        swapped[1::2] = out[0::2]
        out = swapped
    return bytes(out)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def summary(tiff: TiffFile) -> dict:
    """Return a JSON-serialisable summary of a parsed TIFF.

    Examples
    --------
    >>> callable(summary)
    True
    """
    first = tiff.ifds[0]
    result = {
        "reader": READER_NAME,
        "reader_version": READER_VERSION,
        "source_file": tiff.path.name,
        "source_sha256": _sha256(tiff.path),
        "byte_order": "little" if tiff.byte_order == "<" else "big",
        "ifd_count": len(tiff.ifds),
        "width": first.width,
        "height": first.height,
        "bits_per_sample": first.bits,
        "compressions": sorted({i.compression for i in tiff.ifds}),
        "photometric": sorted({i.photometric for i in tiff.ifds}),
        "ome": None,
    }
    if tiff.ome is not None:
        ome = tiff.ome
        result["ome"] = {
            "dimension_order": ome.dimension_order,
            "size": {"X": ome.size_x, "Y": ome.size_y, "Z": ome.size_z, "C": ome.size_c, "T": ome.size_t},
            "type": ome.pixel_type,
            "physical_sizes": {k: {"value": v[0], "unit": v[1]} for k, v in ome.physical_sizes.items()},
            "time_increment": {"value": ome.time_increment[0], "unit": ome.time_increment[1]},
            "channels": ome.channel_names,
            "ifd_to_zct": {str(k): list(v) for k, v in sorted(ome.ifd_to_zct.items())},
        }
    return result


def main(argv: list[str] | None = None) -> int:
    """Command-line entry point (``inspect`` only)."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p_inspect = sub.add_parser("inspect", help="print a JSON summary")
    p_inspect.add_argument("source", type=Path)
    p_inspect.add_argument("--max-bytes", type=int, default=MAX_FILE_BYTES)
    args = parser.parse_args(argv)
    try:
        tiff = read_tiff(args.source, args.max_bytes)
        print(json.dumps(summary(tiff), indent=2))
    except (TiffError, OSError) as error:
        print(f"TIFF: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
