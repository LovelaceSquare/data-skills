# SPDX-License-Identifier: MIT
"""Inspect and extract Nikon NIS-Elements ND2 files (modern chunked variant).

Reads the chunk container (magic 0x0ABECEDA, chunk map at the end of the file),
decodes the binary "LV" metadata records and their XML twins, maps the frame
sequence onto the experiment loops (T, XY position, Z) and writes every
frame/component as a raw, unscaled ``.npy`` plane.

Supported: uncompressed frames (eCompression 2) with 8- or 16-bit unsigned
samples, interleaved components and an optional padded row stride.
Rejected with a clear message: legacy JPEG 2000 ND2 files, other signature
versions, compressed or tiled frames, and any size or structure inconsistency.

Independent implementation using only the Python standard library.
"""

import argparse
import base64
import datetime
import hashlib
import itertools
import json
import math
import os
import struct
import sys
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path

READER_NAME = "extract_nd2"
READER_VERSION = "1.0.0"
MAX_FILE_BYTES = 4 * 1024**3
MAX_METADATA_BYTES = 64 * 1024 * 1024
MAX_MAP_BYTES = 16 * 1024 * 1024
MAX_NAME_FIELD_BYTES = 1024 * 1024
MAX_ROW_BYTES = 64 * 1024 * 1024
MAX_LV_DEPTH = 64
MAX_INLINE_BYTES = 64 * 1024
CHUNK_MAGIC = 0x0ABECEDA
CHUNK_ALIGNMENT = 4096
CHUNK_HEADER = struct.Struct("<IIQ")
SIGNATURE_NAME = b"ND2 FILE SIGNATURE CHUNK NAME01!"
MAP_NAME = b"ND2 FILEMAP SIGNATURE NAME 0001!"
MAP_END = b"ND2 CHUNK MAP SIGNATURE 0000001!"
JP2_SIGNATURE = b"\x00\x00\x00\x0cjP  \r\n\x87\n"
SUPPORTED_VERSIONS = ("Ver2.1", "Ver3.0")  # the versions seen in the samples
UNCOMPRESSED = 2
FRAME_PREFIX_BYTES = 8
TIME_LOOP, XY_LOOP, Z_LOOP, SPECTRAL_LOOP, NE_TIME_LOOP = 1, 2, 4, 6, 8
LOOP_AXES = {TIME_LOOP: "T", XY_LOOP: "P", Z_LOOP: "Z", NE_TIME_LOOP: "T"}
JULIAN_UNIX_EPOCH = 2440587.5
XML_INTEGER_TYPES = {"lx_uint32", "lx_int32", "lx_uint64", "lx_int64", "lx_uint16",
                     "lx_int16", "lx_uint8", "lx_int8"}


class Nd2Error(ValueError):
    """Invalid ND2 container or unsupported ND2 variant."""


@dataclass(frozen=True)
class Chunk:
    """One chunk of the container: header offset, data offset and data length."""

    name: str
    offset: int
    data_offset: int
    length: int


@dataclass
class Nd2File:
    """Structure of one ND2 file, as decoded by :func:`read_structure`."""

    version: str
    file_size: int
    chunks: dict
    walked: list
    unreferenced: list
    attributes: dict
    attributes_source: str
    width: int
    height: int
    components: int
    bytes_per_sample: int
    bits_significant: int
    row_stride: int
    sequence_count: int
    frames: list
    timestamps_ms: list
    axes: list
    axis_notes: list
    channels: list
    calibration: dict
    picture: dict
    experiment: dict
    text_info: dict


def read_exact(source, size):
    """Read exactly ``size`` bytes or raise :class:`Nd2Error`.

    Examples
    --------
    >>> import io
    >>> read_exact(io.BytesIO(b"abc"), 2)
    b'ab'
    """
    data = source.read(size)
    if len(data) != size:
        raise Nd2Error("Unexpected end of file (truncated ND2?)")
    return data


def align(position, alignment=CHUNK_ALIGNMENT):
    """Round ``position`` up to a multiple of ``alignment``.

    Examples
    --------
    >>> align(4097), align(8192)
    (8192, 8192)
    """
    return -(-position // alignment) * alignment


def read_chunk_header(source, offset, file_size):
    """Read the chunk header at ``offset`` and return a :class:`Chunk`.

    The header is magic (uint32), name field length (uint32), data length
    (uint64), then the name field (name ending in ``!``, null padded).
    """
    if offset + CHUNK_HEADER.size > file_size:
        raise Nd2Error(f"Chunk header at byte {offset} lies past the end of the file")
    source.seek(offset)
    magic, name_length, data_length = CHUNK_HEADER.unpack(read_exact(source, CHUNK_HEADER.size))
    if magic != CHUNK_MAGIC:
        raise Nd2Error(f"No chunk magic at byte {offset}")
    if name_length > MAX_NAME_FIELD_BYTES:
        raise Nd2Error(f"Chunk name field at byte {offset} is implausibly long")
    raw_name = read_exact(source, name_length).rstrip(b"\x00")
    if not raw_name.endswith(b"!") or b"\x00" in raw_name:
        raise Nd2Error(f"Malformed chunk name at byte {offset}")
    data_offset = offset + CHUNK_HEADER.size + name_length
    if data_offset + data_length > file_size:
        raise Nd2Error(f"Chunk {raw_name!r} runs past the end of the file (truncated ND2?)")
    return Chunk(raw_name.decode("latin-1"), offset, data_offset, data_length)


def walk_chunks(source, file_size):
    """Walk every chunk from byte 0 to the end of file.

    Each chunk starts at the end of the previous one or, as observed in all
    samples, at the next multiple of 4096 bytes.
    """
    chunks = []
    position = 0
    while position < file_size:
        chunk = read_chunk_header(source, position, file_size)
        chunks.append(chunk)
        end = chunk.data_offset + chunk.length
        if end >= file_size or align(end) >= file_size:
            break
        source.seek(end)
        if end + 4 <= file_size and struct.unpack("<I", read_exact(source, 4))[0] == CHUNK_MAGIC:
            position = end
        else:
            position = align(end)
    return chunks


def read_chunk_map(source, file_size):
    """Return ``[(name, offset, size_field), ...]`` from the chunk map at the end."""
    if file_size < 40:
        raise Nd2Error("File too short to hold an ND2 chunk map")
    source.seek(file_size - 40)
    tail = read_exact(source, 40)
    if tail[:32] != MAP_END:
        raise Nd2Error("Chunk map signature missing at end of file (truncated ND2?)")
    map_offset = struct.unpack("<Q", tail[32:])[0]
    chunk = read_chunk_header(source, map_offset, file_size)
    if chunk.name.encode("latin-1") != MAP_NAME:
        raise Nd2Error("Chunk map pointer does not lead to the file map chunk")
    if chunk.length > MAX_MAP_BYTES:
        raise Nd2Error("Chunk map is implausibly large")
    source.seek(chunk.data_offset)
    data = read_exact(source, chunk.length)
    entries = []
    position = 0
    while True:
        end = data.find(b"!", position)
        if end < 0 or end + 17 > len(data):
            raise Nd2Error("Chunk map ends without its terminating signature")
        name = data[position:end + 1]
        offset, size = struct.unpack_from("<QQ", data, end + 1)
        position = end + 17
        if name == MAP_END:
            break
        entries.append((name.decode("latin-1"), offset, size))
    return map_offset, entries


def index_chunks(source, file_size):
    """Check the signature and build the chunk index.

    Returns ``(version, chunks_by_name, walked, unreferenced)``. The chunk map is
    authoritative (it points at the latest copy of rewritten chunks); every map
    entry must coincide with a chunk found by the linear walk.
    """
    source.seek(0)
    head = source.read(16)
    if head[:12] == JP2_SIGNATURE:
        raise Nd2Error("legacy JPEG 2000 ND2 (pre-2008?) not supported")
    if len(head) < 16 or struct.unpack_from("<I", head)[0] != CHUNK_MAGIC:
        raise Nd2Error("Not an ND2 file: chunk magic 0x0ABECEDA missing at byte 0")
    signature = read_chunk_header(source, 0, file_size)
    if signature.name.encode("latin-1") != SIGNATURE_NAME:
        raise Nd2Error("First chunk is not the ND2 file signature chunk")
    source.seek(signature.data_offset)
    version = read_exact(source, min(signature.length, 64)).split(b"\x00", 1)[0]
    version = version.decode("ascii", errors="replace")
    if version not in SUPPORTED_VERSIONS:
        raise Nd2Error(f"Unsupported ND2 signature version {version!r}")
    map_offset, entries = read_chunk_map(source, file_size)
    walked = walk_chunks(source, file_size)
    by_offset = {chunk.offset: chunk for chunk in walked}
    chunks = {}
    for name, offset, _size in entries:
        chunk = by_offset.get(offset)
        if chunk is None or chunk.name != name:
            raise Nd2Error(f"Chunk map entry {name!r} does not point at a chunk with that name")
        if name in chunks:
            raise Nd2Error(f"Chunk map lists {name!r} twice")
        chunks[name] = chunk
    used = {chunk.offset for chunk in chunks.values()} | {0, map_offset}
    unreferenced = [chunk for chunk in walked if chunk.offset not in used]
    return version, chunks, walked, unreferenced


def read_chunk_data(source, chunk, limit=MAX_METADATA_BYTES):
    """Return the data bytes of a metadata chunk (bounded by ``limit``)."""
    if chunk.length > limit:
        raise Nd2Error(f"Chunk {chunk.name!r} exceeds the metadata size limit")
    source.seek(chunk.data_offset)
    return read_exact(source, chunk.length)


def _lv_string(data, position, end):
    stop = position
    while True:
        stop = data.find(b"\x00\x00", stop, end)
        if stop < 0:
            raise Nd2Error("Unterminated UTF-16 string in LV record")
        if (stop - position) % 2 == 0:
            return data[position:stop].decode("utf-16-le"), stop + 2
        stop += 1


def _unique_key(items, name):
    key, number = name, 2
    while key in items:
        key, number = f"{name}#{number}", number + 1
    return key


def _parse_lv_items(data, position, end, count, depth):
    if depth > MAX_LV_DEPTH:
        raise Nd2Error("LV record nested too deeply")
    items = {}
    for _ in range(count):
        start = position
        if position + 2 > end:
            raise Nd2Error("LV record truncated")
        kind, name_units = data[position], data[position + 1]
        name_end = position + 2 + 2 * name_units
        if name_end > end:
            raise Nd2Error("LV item name runs past its record")
        name = data[position + 2:name_end].decode("utf-16-le")
        if name_units and not name.endswith("\x00"):
            raise Nd2Error("LV item name is not null terminated")
        name = name[:-1] if name_units else name
        position = name_end
        if kind == 1:
            value, position = data[position], position + 1
        elif kind in (2, 3):
            value = struct.unpack_from("<i" if kind == 2 else "<I", data, position)[0]
            position += 4
        elif kind == 5:
            value, position = struct.unpack_from("<Q", data, position)[0], position + 8
        elif kind == 6:
            value, position = struct.unpack_from("<d", data, position)[0], position + 8
        elif kind == 8:
            value, position = _lv_string(data, position, end)
        elif kind == 9:
            size = struct.unpack_from("<Q", data, position)[0]
            position += 8
            if position + size > end:
                raise Nd2Error("LV byte array runs past its record")
            value, position = bytes(data[position:position + size]), position + size
        elif kind == 11:
            child_count, length = struct.unpack_from("<IQ", data, position)
            position += 12
            level_end = start + length
            if level_end > end:
                raise Nd2Error("LV level runs past its record")
            value, position = _parse_lv_items(data, position, level_end, child_count, depth + 1)
            if position != level_end:
                raise Nd2Error(f"LV level {name!r} does not end where its length says")
            position += 8 * child_count
        else:
            raise Nd2Error(f"Unknown LV item type {kind} at byte {start}")
        if position > end:
            raise Nd2Error("LV item runs past its record")
        items[_unique_key(items, name)] = value
    return items, position


def parse_lv(data):
    """Decode a binary LV metadata record into nested dictionaries.

    An item is: type byte, name length in UTF-16 units (with the null), UTF-16LE
    name, value. Types: 1 uint8/bool, 2 int32, 3 uint32, 5 uint64, 6 float64,
    8 UTF-16LE string, 9 byte array (uint64 length), 11 level (uint32 count,
    uint64 length from the item start, children, then a ``count * 8`` byte
    offset table). Repeated names get a ``#2``, ``#3`` suffix.

    Examples
    --------
    >>> item = bytes([3, 2]) + "n\\0".encode("utf-16-le") + (7).to_bytes(4, "little")
    >>> parse_lv(item)
    {'n': 7}
    """
    try:
        items, position = {}, 0
        while position < len(data):
            item, position = _parse_lv_items(data, position, len(data), 1, 0)
            for key, value in item.items():
                items[_unique_key(items, key)] = value
    except (struct.error, IndexError, UnicodeDecodeError) as error:
        raise Nd2Error(f"Malformed LV record: {error}") from None
    if position != len(data):
        raise Nd2Error("LV record does not end at the chunk end")
    return items


def _xml_value(element):
    kind = element.get("runtype") or ""
    children = list(element)
    if children:
        items = {}
        for child in children:
            items[_unique_key(items, child.tag)] = _xml_value(child)
        return items
    value = element.get("value")
    if kind in XML_INTEGER_TYPES:
        return int(value)
    if kind in ("double", "float"):
        return float(value)
    if kind == "bool":
        if value not in ("true", "false"):
            raise Nd2Error(f"Bad XML bool value {value!r}")
        return value == "true"
    if kind in ("CLxStringW", "CLxString"):
        return value or ""
    if kind == "CLxByteArray":
        return base64.b64decode(value or "", validate=True)
    if value is None and (kind == "CLxListVariant" or kind.startswith(("R", "S"))):
        return {}
    return value


def parse_variant_xml(data):
    """Decode an XML metadata variant into nested dictionaries.

    Returns ``(items, repaired)``; ``repaired`` is True when the bytes were not
    valid UTF-8 and had to be decoded with replacement characters.

    Examples
    --------
    >>> xml = b'<variant><no_name runtype="CLxListVariant">'
    >>> xml += b'<uiWidth runtype="lx_uint32" value="5"/></no_name></variant>'
    >>> parse_variant_xml(xml)
    ({'no_name': {'uiWidth': 5}}, False)
    """
    data = data.rstrip(b"\x00")
    repaired = False
    try:
        if data.startswith((b"<\x00", b"\xff\xfe")):
            root = ET.fromstring(data.decode("utf-16-le").lstrip("﻿"))
        else:
            try:
                root = ET.fromstring(data)
            except ET.ParseError:
                root = ET.fromstring(data.decode("utf-8", errors="replace"))
                repaired = True
        return _xml_value(root) if list(root) else {}, repaired
    except (ET.ParseError, ValueError, UnicodeDecodeError) as error:
        raise Nd2Error(f"Malformed XML metadata: {error}") from None


def decode_metadata(source, chunk):
    """Decode one metadata chunk (LV binary or XML), returning ``(items, note)``."""
    data = read_chunk_data(source, chunk)
    if data[:1] == b"\x0b":
        return parse_lv(data), "lv"
    if data.lstrip(b"\xff\xfe")[:1] == b"<":
        items, repaired = parse_variant_xml(data)
        return items, "xml-repaired-utf8" if repaired else "xml"
    raise Nd2Error(f"Chunk {chunk.name!r} is neither LV nor XML metadata")


def top_struct(items):
    """Return the single top-level structure of a decoded record.

    Examples
    --------
    >>> top_struct({'SLxCalibration': {'dCalibration': 0.5}})
    {'dCalibration': 0.5}
    """
    if len(items) != 1:
        raise Nd2Error("Metadata record does not hold exactly one top-level structure")
    value = next(iter(items.values()))
    if not isinstance(value, dict):
        raise Nd2Error("Metadata record top level is not a structure")
    return value


def load_record(source, chunks, names, required=True):
    """Decode the first present chunk among ``names`` (LV preferred)."""
    for name in names:
        if name in chunks:
            items, kind = decode_metadata(source, chunks[name])
            return top_struct(items), name, kind
    if required:
        raise Nd2Error(f"Required metadata chunk missing: {' or '.join(names)}")
    return None, None, None


def _integer(record, key, minimum=0):
    value = record.get(key)
    if not isinstance(value, int) or isinstance(value, bool) or value < minimum:
        raise Nd2Error(f"Image attribute {key} missing or invalid: {value!r}")
    return value


def _unwrap(value):
    """XML records wrap structures in a single ``no_name`` child; LV ones do not."""
    while (isinstance(value, dict) and len(value) == 1
           and next(iter(value)) in ("no_name", "") and isinstance(next(iter(value.values())), dict)):
        value = next(iter(value.values()))
    return value


def _flags(value):
    if isinstance(value, (bytes, bytearray)):
        return [bool(byte) for byte in value]
    if isinstance(value, dict) and value:
        return [bool(flag) for flag in value.values()]
    return None


def experiment_loops(experiment):
    """Flatten the experiment tree (outermost first) into loop descriptions.

    Examples
    --------
    >>> tree = {'eType': 4, 'uLoopPars': {'uiCount': 5, 'dZStep': 0.5}, 'ppNextLevelEx': {}}
    >>> experiment_loops(tree)
    [{'type': 4, 'count': 5, 'valid': None, 'parameters': {'uiCount': 5, 'dZStep': 0.5}}]
    """
    loops = []
    node = _unwrap(experiment)
    while isinstance(node, dict) and node:
        if not isinstance(node.get("eType"), int):
            raise Nd2Error("Experiment level without an integer eType")
        parameters = _unwrap(node.get("uLoopPars", {}))
        if not isinstance(parameters, dict):
            raise Nd2Error("Experiment loop parameters are not a structure")
        count = parameters.get("uiCount")
        loops.append({"type": node["eType"], "count": count,
                      "valid": _flags(node.get("pItemValid")), "parameters": parameters})
        children = node.get("ppNextLevelEx") or {}
        if not isinstance(children, dict) or len(children) > 1:
            raise Nd2Error("Experiment level with parallel sub-levels is not supported")
        node = next(iter(children.values())) if children else None
    return loops


def loop_axis(loop):
    """Return ``(axis_name, size, step, unit)`` for a sequence loop, or None.

    Spectral loops (eType 6) describe channels stored as components of each
    frame, so they are not sequence axes.
    """
    kind, parameters = loop["type"], loop["parameters"]
    if kind == SPECTRAL_LOOP:
        return None
    if kind not in LOOP_AXES:
        raise Nd2Error(f"Unknown experiment loop type {kind}")
    if kind == NE_TIME_LOOP:
        periods = [_unwrap(value) for value in (parameters.get("pPeriod") or {}).values()]
        valid = _flags(parameters.get("pPeriodValid")) or [True] * len(periods)
        if len(valid) != len(periods):
            raise Nd2Error("NE time loop period flags do not match its periods")
        size = sum(period.get("uiCount", 0) for period, ok in zip(periods, valid) if ok)
    else:
        size = loop["count"]
        if not isinstance(size, int):
            raise Nd2Error(f"Experiment loop type {kind} has no uiCount")
        if loop["valid"] is not None and len(loop["valid"]) == size:
            size = sum(loop["valid"])
    if kind == Z_LOOP:
        return "Z", size, parameters.get("dZStep"), "um"
    if kind == XY_LOOP:
        return "P", size, None, None
    return "T", size, parameters.get("dPeriod") if kind == TIME_LOOP else None, "ms"


def sequence_axes(experiment, sequence_count):
    """Map the frame sequence onto named axes (outermost first, last fastest).

    Falls back to one flat ``S`` (sequence) axis with an explanatory note when the
    loop sizes do not multiply to the number of stored frames.

    Examples
    --------
    >>> axes, notes = sequence_axes(None, 3)
    >>> [(axis['name'], axis['size']) for axis in axes]
    [('S', 3)]
    """
    flat = [{"name": "S", "size": sequence_count, "step": None, "unit": None,
             "source": "frame sequence order"}]
    if not experiment:
        return flat, ["no experiment record: frames kept as a flat sequence"]
    try:
        axes = []
        for loop in experiment_loops(experiment):
            axis = loop_axis(loop)
            if axis is None or axis[1] == 1:
                continue
            name, size, step, unit = axis
            while any(existing["name"] == name for existing in axes):
                name += "'"
            axes.append({"name": name, "size": size, "step": step, "unit": unit,
                         "source": f"experiment loop eType {loop['type']}"})
    except Nd2Error as error:
        return flat, [f"experiment not mapped ({error}): frames kept as a flat sequence"]
    product = math.prod(axis["size"] for axis in axes)
    if product != sequence_count:
        return flat, [(f"experiment loops give {product} frames but {sequence_count} are stored: "
                      "frames kept as a flat sequence")]
    return axes or flat, []


def channel_list(picture, components):
    """Name each stored component from the picture-plane description."""
    planes = (picture or {}).get("sPicturePlanes") or {}
    plane_items = planes.get("sPlaneNew") or planes.get("sPlane") or {}
    descriptions = [_unwrap(value) for value in plane_items.values() if isinstance(value, dict)]
    counts = [description.get("uiCompCount", 1) for description in descriptions]
    if descriptions and len(descriptions) == components and all(count == 1 for count in counts):
        return [{"index": index, "name": description.get("sDescription", ""),
                 "color_rgb": description.get("uiColor"), "component_of": None}
                for index, description in enumerate(descriptions)]
    if len(descriptions) == 1 and counts[0] == components:
        name = descriptions[0].get("sDescription", "")
        return [{"index": index, "name": f"{name} [component {index}]", "color_rgb": None,
                 "component_of": name} for index in range(components)]
    return [{"index": index, "name": f"component {index}", "color_rgb": None,
             "component_of": None} for index in range(components)]


def julian_day_to_iso(day):
    """Convert a Julian day number to an ISO 8601 UTC string.

    Examples
    --------
    >>> julian_day_to_iso(2440587.5)
    '1970-01-01T00:00:00+00:00'
    """
    seconds = (day - JULIAN_UNIX_EPOCH) * 86400.0
    moment = datetime.datetime.fromtimestamp(round(seconds, 3), datetime.UTC)
    return moment.isoformat()


def read_structure(source):
    """Index and decode an open ND2 file; return an :class:`Nd2File`.

    Rejects anything whose frame layout cannot be proven: compression flag other
    than 2, tiles, bit depths other than 8/16, or frame chunks whose length is not
    exactly ``8 + uiWidthBytes * uiHeight``.
    """
    file_size = os.fstat(source.fileno()).st_size
    version, chunks, walked, unreferenced = index_chunks(source, file_size)
    attributes, attributes_source, _ = load_record(
        source, chunks, ("ImageAttributesLV!", "ImageAttributes!"))
    width = _integer(attributes, "uiWidth", 1)
    height = _integer(attributes, "uiHeight", 1)
    components = _integer(attributes, "uiComp", 1)
    bits = _integer(attributes, "uiBpcInMemory", 1)
    bits_significant = _integer(attributes, "uiBpcSignificant", 1)
    row_stride = _integer(attributes, "uiWidthBytes", 1)
    sequence_count = _integer(attributes, "uiSequenceCount", 1)
    compression = attributes.get("eCompression", UNCOMPRESSED)
    if compression != UNCOMPRESSED:
        raise Nd2Error(f"Compressed ND2 frames (eCompression {compression}) are not supported")
    if bits not in (8, 16) or bits_significant > bits:
        raise Nd2Error(f"Unsupported sample depth: {bits} bits in memory, {bits_significant} used")
    if attributes.get("ePixelType", 1) != 1:
        raise Nd2Error(f"Unsupported pixel type {attributes.get('ePixelType')}")
    for key, full in (("uiTileWidth", width), ("uiTileHeight", height)):
        if attributes.get(key, full) not in (0, full):
            raise Nd2Error("Tiled ND2 frames are not supported")
    bytes_per_sample = bits // 8
    row_bytes = width * components * bytes_per_sample
    if row_stride < row_bytes or row_bytes > MAX_ROW_BYTES:
        raise Nd2Error(f"Row stride {row_stride} cannot hold {row_bytes} bytes of samples")
    frame_bytes = FRAME_PREFIX_BYTES + row_stride * height
    frames, timestamps = [], []
    for index in range(sequence_count):
        chunk = chunks.get(f"ImageDataSeq|{index}!")
        if chunk is None:
            raise Nd2Error(f"Frame chunk ImageDataSeq|{index}! is missing")
        if chunk.length != frame_bytes:
            raise Nd2Error(f"Frame {index} holds {chunk.length} bytes, expected {frame_bytes} "
                           "(compressed or unknown layout)")
        source.seek(chunk.data_offset)
        timestamps.append(struct.unpack("<d", read_exact(source, 8))[0])
        frames.append(chunk)
    extra = [name for name in chunks if name.startswith("ImageDataSeq|")
             and name not in {chunk.name for chunk in frames}]
    if extra:
        raise Nd2Error(f"Frame chunks beyond uiSequenceCount: {', '.join(sorted(extra)[:5])}")
    calibration, _, _ = load_record(source, chunks, ("ImageCalibrationLV|0!", "ImageCalibration|0!"),
                                    required=False)
    picture, _, _ = load_record(source, chunks, ("ImageMetadataSeqLV|0!", "ImageMetadataSeq|0!"),
                                required=False)
    experiment, _, _ = load_record(source, chunks, ("ImageMetadataLV!", "ImageMetadata!"),
                                   required=False)
    text_info, _, _ = load_record(source, chunks, ("ImageTextInfoLV!", "ImageTextInfo!"),
                                  required=False)
    axes, notes = sequence_axes(experiment, sequence_count)
    return Nd2File(
        version=version, file_size=file_size, chunks=chunks, walked=walked,
        unreferenced=unreferenced, attributes=attributes, attributes_source=attributes_source,
        width=width, height=height, components=components, bytes_per_sample=bytes_per_sample,
        bits_significant=bits_significant, row_stride=row_stride, sequence_count=sequence_count,
        frames=frames, timestamps_ms=timestamps, axes=axes, axis_notes=notes,
        channels=channel_list(picture, components), calibration=calibration or {},
        picture=picture or {}, experiment=experiment or {}, text_info=text_info or {})


def sequence_indices(axes, index):
    """Split a flat frame index into per-axis indices (last axis fastest).

    Examples
    --------
    >>> sequence_indices([{'name': 'T', 'size': 4}, {'name': 'Z', 'size': 5}], 7)
    {'T': 1, 'Z': 2}
    """
    result = {}
    for axis in reversed(axes):
        index, result[axis["name"]] = divmod(index, axis["size"])
    return dict(reversed(list(result.items())))


def jsonable(value):
    """Make decoded metadata JSON-safe (bytes summarised, non-finite floats as text).

    Examples
    --------
    >>> jsonable({'a': float('nan'), 'b': b'hi'})
    {'a': 'NaN', 'b': {'base64': 'aGk=', 'length': 2}}
    """
    if isinstance(value, dict):
        return {key: jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [jsonable(item) for item in value]
    if isinstance(value, float) and not math.isfinite(value):
        return "NaN" if math.isnan(value) else ("Infinity" if value > 0 else "-Infinity")
    if isinstance(value, (bytes, bytearray)):
        if len(value) <= MAX_INLINE_BYTES:
            return {"base64": base64.b64encode(value).decode("ascii"), "length": len(value)}
        return {"length": len(value), "sha256": hashlib.sha256(value).hexdigest()}
    return value


def file_sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def physical_sizes(nd2):
    calibration = nd2.calibration
    size = calibration.get("dCalibration")
    valid = calibration.get("bValid", True)
    pixel = size if valid and isinstance(size, float) and size > 0 else None
    sizes = {"x": {"value": pixel, "unit": "um", "source": "ImageCalibration dCalibration"},
             "y": {"value": pixel * calibration.get("dAspect", 1.0) if pixel else None, "unit": "um",
                   "source": "dCalibration * dAspect"}}
    for axis in nd2.axes:
        if axis["name"] == "Z":
            sizes["z"] = {"value": axis["step"], "unit": "um", "source": "Z loop dZStep"}
    return sizes


def summary(nd2, source_path, sha256):
    """Build the JSON-ready description shared by ``inspect`` and ``metadata.json``."""
    picture = nd2.picture
    absolute = picture.get("dTimeAbsolute")
    stamps = nd2.timestamps_ms
    monotonic = all(later >= earlier for earlier, later in itertools.pairwise(stamps))
    text = {key: value for key, value in nd2.text_info.items()
            if isinstance(value, str) and value.strip()}
    return {
        "source_file": str(source_path),
        "source_sha256": sha256,
        "format": "Nikon NIS-Elements ND2",
        "version": nd2.version,
        "variant": "chunked ND2 (magic 0x0ABECEDA), uncompressed frames",
        "image": {
            "width": nd2.width, "height": nd2.height, "components": nd2.components,
            "dtype": "uint8" if nd2.bytes_per_sample == 1 else "uint16",
            "bits_in_memory": nd2.bytes_per_sample * 8, "bits_significant": nd2.bits_significant,
            "row_stride_bytes": nd2.row_stride, "sequence_count": nd2.sequence_count,
            "component_order": "as stored (interleaved per pixel); no RGB/BGR reordering",
            "attributes_chunk": nd2.attributes_source,
        },
        "axes": nd2.axes + [
            {"name": "C", "size": nd2.components, "step": None, "unit": None,
             "source": "uiComp (interleaved components)"},
            {"name": "Y", "size": nd2.height, "step": physical_sizes(nd2)["y"]["value"], "unit": "um",
             "source": "uiHeight"},
            {"name": "X", "size": nd2.width, "step": physical_sizes(nd2)["x"]["value"], "unit": "um",
             "source": "uiWidth"}],
        "axis_notes": nd2.axis_notes,
        "channels": nd2.channels,
        "physical_sizes": physical_sizes(nd2),
        "acquisition": {
            "objective": nd2.calibration.get("sObjective") or picture.get("wsObjectiveName"),
            "objective_na": picture.get("dObjectiveNA"),
            "objective_magnification": picture.get("dObjectiveMag"),
            "refractive_index": picture.get("dRefractIndex1"),
            "zoom": picture.get("dZoom"),
            "start_julian_day": absolute,
            "start_utc_if_julian_day_is_utc": julian_day_to_iso(absolute)
            if isinstance(absolute, float) and absolute > 0 else None,
            "frame_time_ms_first": stamps[0] if stamps else None,
            "frame_time_ms_last": stamps[-1] if stamps else None,
            "frame_times_monotonic": monotonic,
            "text_info": text,
        },
        "chunks": {
            "walked": len(nd2.walked), "in_map": len(nd2.chunks),
            "unreferenced": [{"name": chunk.name, "offset": chunk.offset, "length": chunk.length}
                             for chunk in nd2.unreferenced],
        },
    }


def write_npy_header(target, dtype, height, width):
    header = (f"{{'descr': {dtype!r}, 'fortran_order': False, "
              f"'shape': ({height}, {width}), }}").encode("ascii")
    prefix = b"\x93NUMPY\x01\x00"
    padding = (-(len(prefix) + 2 + len(header) + 1)) % 64
    header += b" " * padding + b"\n"
    target.write(prefix + struct.pack("<H", len(header)) + header)


def write_frame(source, nd2, frame, targets):
    """Write the selected components of one frame; ``targets`` maps component → file."""
    size = nd2.bytes_per_sample
    step = nd2.components * size
    row_bytes = nd2.width * step
    dtype = "|u1" if size == 1 else "<u2"
    for target in targets.values():
        write_npy_header(target, dtype, nd2.height, nd2.width)
    for row in range(nd2.height):
        source.seek(frame.data_offset + FRAME_PREFIX_BYTES + row * nd2.row_stride)
        data = read_exact(source, row_bytes)
        for component, target in targets.items():
            if nd2.components == 1:
                target.write(data)
                continue
            samples = bytearray(nd2.width * size)
            for byte in range(size):
                samples[byte::size] = data[component * size + byte::step]
            target.write(samples)


def plane_name(indices, component):
    parts = [f"{name.lower().replace(chr(39), 'b')}{value:04d}" for name, value in indices.items()]
    return "plane_" + "_".join(parts + [f"c{component:02d}"]) + ".npy"


def safe_name(name):
    """Turn a chunk name into a file-name stem.

    Examples
    --------
    >>> safe_name("ImageDataSeq|0!")
    'ImageDataSeq_0'
    """
    return "".join(char if char.isalnum() or char in "-_." else "_" for char in name.rstrip("!"))


def extract(source_path, output, force=False, frames=None, components=None,
            max_bytes=MAX_FILE_BYTES):
    """Extract planes, ``planes.csv``, ``metadata.json`` and original metadata blocks.

    Returns the metadata dictionary that was written.
    """
    if output.exists() and not force:
        raise Nd2Error(f"Output folder exists (use --force): {output}")
    with open_checked(source_path, max_bytes) as source:
        nd2 = read_structure(source)
        frames = list(range(nd2.sequence_count)) if frames is None else frames
        components = list(range(nd2.components)) if components is None else components
        for index in frames:
            if not 0 <= index < nd2.sequence_count:
                raise Nd2Error(f"Frame index {index} outside 0..{nd2.sequence_count - 1}")
        for component in components:
            if not 0 <= component < nd2.components:
                raise Nd2Error(f"Component index {component} outside 0..{nd2.components - 1}")
        sha256 = file_sha256(source_path)
        metadata = summary(nd2, source_path, sha256)
        output.mkdir(parents=True, exist_ok=True)
        original = output / "metadata_original"
        original.mkdir(exist_ok=True)
        decoded, outputs = {}, []
        for chunk in sorted(nd2.chunks.values(), key=lambda item: item.offset):
            if chunk.name.startswith("ImageDataSeq|"):
                continue
            data = read_chunk_data(source, chunk)
            kind = "xml" if data.lstrip(b"\xff\xfe")[:1] == b"<" else (
                "lv" if data[:1] == b"\x0b" else "bin")
            name = f"metadata_original/{safe_name(chunk.name)}.{kind}"
            (output / name).write_bytes(data)
            outputs.append(name)
            entry = {"offset": chunk.offset, "length": chunk.length, "file": name,
                     "sha256": hashlib.sha256(data).hexdigest()}
            try:
                if kind == "lv":
                    entry["decoded"] = jsonable(parse_lv(data))
                elif kind == "xml":
                    items, repaired = parse_variant_xml(data)
                    entry["decoded"] = jsonable(items)
                    entry["utf8_repaired"] = repaired
                elif chunk.name in ("CustomData|AcqTimesCache!", "CustomData|Z!") and len(data) % 8 == 0:
                    entry["decoded"] = list(struct.unpack(f"<{len(data) // 8}d", data))
            except Nd2Error as error:
                entry["decode_error"] = str(error)
            decoded[chunk.name] = entry
        (output / "metadata_decoded.json").write_text(
            json.dumps(decoded, indent=1, ensure_ascii=False, allow_nan=False), encoding="utf-8")
        outputs.append("metadata_decoded.json")
        rows = []
        for index in frames:
            frame = nd2.frames[index]
            indices = sequence_indices(nd2.axes, index)
            names = {component: plane_name(indices, component) for component in components}
            handles = {}
            try:
                for component, name in names.items():
                    handles[component] = (output / name).open("wb")
                write_frame(source, nd2, frame, handles)
            finally:
                for handle in handles.values():
                    handle.close()
            for component, name in names.items():
                rows.append({"frame": index, **{f"{axis}_index": value for axis, value in indices.items()},
                             "c_index": component, "channel": nd2.channels[component]["name"],
                             "file": name, "height": nd2.height, "width": nd2.width,
                             "dtype": metadata["image"]["dtype"],
                             "time_ms": repr(nd2.timestamps_ms[index]),
                             "sha256": file_sha256(output / name)})
                outputs.append(name)
    columns = list(rows[0]) if rows else ["frame", "file"]
    with (output / "planes.csv").open("w", encoding="utf-8", newline="") as stream:
        stream.write(",".join(columns) + "\n")
        for row in rows:
            stream.write(",".join(_csv_field(row[column]) for column in columns) + "\n")
    outputs.append("planes.csv")
    metadata["outputs"] = outputs + ["metadata.json"]
    metadata["reader"] = {"name": READER_NAME, "version": READER_VERSION}
    metadata["planes_note"] = ("one .npy per frame and component: raw unscaled integers, "
                               "little-endian, shape (height, width); time_ms is the 8-byte "
                               "float64 stored before the pixels of each frame")
    (output / "metadata.json").write_text(
        json.dumps(jsonable(metadata), indent=2, ensure_ascii=False, allow_nan=False),
        encoding="utf-8")
    return metadata


def _csv_field(value):
    text = str(value)
    if any(char in text for char in ',"\n\r'):
        text = '"' + text.replace('"', '""') + '"'
    return text


def open_checked(path, max_bytes=MAX_FILE_BYTES):
    """Open ``path`` for binary reading after the size check."""
    size = Path(path).stat().st_size
    if size > max_bytes:
        raise Nd2Error(f"File is {size} bytes, above the {max_bytes}-byte limit (see --max-bytes)")
    return open(path, "rb")


def inspect(path, max_bytes=MAX_FILE_BYTES):
    """Return the JSON-ready summary of an ND2 file."""
    with open_checked(path, max_bytes) as source:
        nd2 = read_structure(source)
    return jsonable(summary(nd2, path, file_sha256(path)))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--max-bytes", type=int, default=MAX_FILE_BYTES,
                        help="Refuse larger files (default 4 GiB)")
    commands = parser.add_subparsers(dest="command", required=True)
    inspect_parser = commands.add_parser("inspect", help="Print a JSON summary")
    inspect_parser.add_argument("source", type=Path)
    extract_parser = commands.add_parser("extract", help="Write planes, planes.csv and metadata")
    extract_parser.add_argument("source", type=Path)
    extract_parser.add_argument("--output", type=Path, required=True)
    extract_parser.add_argument("--force", action="store_true",
                                help="Reuse an existing output folder (files are replaced)")
    extract_parser.add_argument("--frame", type=int, action="append",
                                help="Zero-based frame (sequence) index; repeatable; default all")
    extract_parser.add_argument("--component", type=int, action="append",
                                help="Zero-based component index; repeatable; default all")
    args = parser.parse_args(argv)
    try:
        if args.command == "inspect":
            print(json.dumps(inspect(args.source, args.max_bytes), indent=2))
        else:
            extract(args.source, args.output, args.force, args.frame, args.component, args.max_bytes)
    except (OSError, Nd2Error) as error:
        print(f"ND2: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
