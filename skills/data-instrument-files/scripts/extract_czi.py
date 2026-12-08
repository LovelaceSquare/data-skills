# SPDX-License-Identifier: MIT
"""Inspect ZEISS CZI files and extract their uncompressed subblocks as raw .npy planes.

The reader walks every segment of the file (ZISRAWFILE, ZISRAWDIRECTORY,
ZISRAWSUBBLOCK, ZISRAWMETADATA, ZISRAWATTDIR, ZISRAWATTACH, DELETED),
checks that the subblock directory and the subblock segments agree, and
writes one raw .npy array per full-resolution subblock together with a tidy
planes.csv index, metadata.json and the global XML metadata saved verbatim.
Pyramid (subsampled) subblocks are listed and skipped, never mixed with the
full-resolution planes. Compressed subblocks (JPEG, LZW, JPEG XR, zstd,
camera-specific) and pixel types other than Gray8/Gray16 are rejected.

Layout facts were reverse engineered from the local ZEISS sample files only.
Independent implementation using only the Python standard library.

Author: written for the Ada data readers, 2026. Licence: MIT.
"""

import argparse
import csv
import hashlib
import json
import os
import struct
import sys
import xml.etree.ElementTree as ET
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

READER_NAME = "extract_czi.py"
READER_VERSION = "1.0.0"
MAX_FILE_BYTES = 4 * 1024 ** 3
MAX_XML_BYTES = 256 * 1024 * 1024
MAX_DIRECTORY_ENTRIES = 10_000_000
MAX_DIMENSIONS = 16
MAX_PLANE_BYTES = 1024 ** 3
SEGMENT_HEADER_BYTES = 32
SEGMENT_ID_BYTES = 16
SUBBLOCK_HEADER_BYTES = 256      # fixed part before metadata/data in every sample
SUBBLOCK_SIZES_BYTES = 16        # MetadataSize, AttachmentSize (int32) + DataSize (int64)
DIRECTORY_HEADER_BYTES = 128     # EntryCount (int32) + 124 reserved bytes
ATTDIR_HEADER_BYTES = 256        # EntryCount (int32) + 252 reserved bytes
METADATA_HEADER_BYTES = 256      # XmlSize, AttachmentSize (int32) + 248 reserved bytes
ATTACH_HEADER_BYTES = 256
ATTACHMENT_ENTRY_BYTES = 128
DIRECTORY_ENTRY_FIXED_BYTES = 32
DIMENSION_ENTRY_BYTES = 20
CHUNK_BYTES = 1024 * 1024

FILE_SEGMENT = "ZISRAWFILE"
DIRECTORY_SEGMENT = "ZISRAWDIRECTORY"
SUBBLOCK_SEGMENT = "ZISRAWSUBBLOCK"
METADATA_SEGMENT = "ZISRAWMETADATA"
ATTDIR_SEGMENT = "ZISRAWATTDIR"
ATTACH_SEGMENT = "ZISRAWATTACH"
DELETED_SEGMENT = "DELETED"
KNOWN_SEGMENTS = {FILE_SEGMENT, DIRECTORY_SEGMENT, SUBBLOCK_SEGMENT, METADATA_SEGMENT,
                  ATTDIR_SEGMENT, ATTACH_SEGMENT, DELETED_SEGMENT}

# Pixel type codes. Only 0 and 1 are confirmed on local samples (with the XML
# PixelType text Gray8/Gray16); the other names only make rejection messages clearer.
PIXEL_TYPES = {
    0: ("Gray8", "|u1", 1),
    1: ("Gray16", "<u2", 2),
}
UNSUPPORTED_PIXEL_TYPES = {
    2: "Gray32Float", 3: "Bgr24", 4: "Bgr48", 8: "Bgr96Float", 9: "Bgra32",
    10: "Gray64ComplexFloat", 11: "Bgr192ComplexFloat", 12: "Gray32", 13: "Gray64",
}
# Compression codes. Only 0 occurs in the samples; the names of the others come
# from prior general knowledge and are used only to word the rejection.
COMPRESSION_NAMES = {
    0: "uncompressed", 1: "JPEG", 2: "LZW", 4: "JPEG XR",
    5: "zstd (ZEISS id 5)", 6: "zstd with header (ZEISS id 6)",
}
DIMENSION_MEANINGS = {
    "X": "x pixel", "Y": "y pixel", "Z": "focal plane", "C": "channel", "T": "time point",
    "S": "scene", "M": "mosaic tile", "H": "phase", "I": "illumination", "R": "rotation",
    "V": "view", "B": "block (legacy)", "A": "acquisition (unverified)",
}


class CziError(ValueError):
    """Invalid CZI container or unsupported CZI variant."""


@dataclass(frozen=True)
class Segment:
    offset: int
    name: str
    allocated: int
    used: int


@dataclass(frozen=True)
class Dimension:
    name: str
    start: int
    size: int
    start_coordinate: float
    stored_size: int


@dataclass(frozen=True)
class DirectoryEntry:
    pixel_type: int
    file_position: int
    file_part: int
    compression: int
    pyramid_type: int
    dimensions: tuple
    raw: bytes

    def dimension(self, name):
        for dimension in self.dimensions:
            if dimension.name == name:
                return dimension
        return None


@dataclass(frozen=True)
class Subblock:
    index: int
    entry: DirectoryEntry
    metadata_offset: int
    metadata_size: int
    data_offset: int
    data_size: int
    attachment_size: int


@dataclass(frozen=True)
class CziFile:
    file_size: int
    header: dict
    segments: tuple
    subblocks: tuple
    metadata_xml: bytes
    attachments: tuple


def read_exact(source, size):
    """Read exactly `size` bytes from a binary stream.

    Parameters
    ----------
    source : binary file object
        Stream positioned where the bytes start.
    size : int
        Number of bytes required, 0 or more.

    Returns
    -------
    bytes
        Exactly `size` bytes.

    Raises
    ------
    CziError
        If the stream ends first.

    Examples
    --------
    >>> import io
    >>> read_exact(io.BytesIO(b"ZISRAW"), 3)
    b'ZIS'
    >>> read_exact(io.BytesIO(b"ZI"), 3)
    Traceback (most recent call last):
    extract_czi.CziError: Unexpected end of file (needed 3 bytes, got 2)
    """
    data = source.read(size)
    if len(data) != size:
        raise CziError(f"Unexpected end of file (needed {size} bytes, got {len(data)})")
    return data


def compression_name(code):
    """Return a readable name for a CZI subblock compression code.

    Parameters
    ----------
    code : int
        Value of the 32-bit Compression field of a directory entry.

    Returns
    -------
    str
        Name of the scheme; "uncompressed" only for 0.

    Examples
    --------
    >>> compression_name(0)
    'uncompressed'
    >>> compression_name(4)
    'JPEG XR'
    >>> compression_name(150)
    'camera-specific compression 150'
    """
    if code in COMPRESSION_NAMES:
        return COMPRESSION_NAMES[code]
    if 100 <= code < 1000:
        return f"camera-specific compression {code}"
    if code >= 1000:
        return f"system-specific raw/compression {code}"
    return f"unknown compression {code}"


def pixel_type_name(code):
    """Return the name of a CZI pixel type code ("Gray16" for 1).

    Examples
    --------
    >>> pixel_type_name(0), pixel_type_name(1), pixel_type_name(3)
    ('Gray8', 'Gray16', 'Bgr24')
    """
    if code in PIXEL_TYPES:
        return PIXEL_TYPES[code][0]
    return UNSUPPORTED_PIXEL_TYPES.get(code, f"unknown pixel type {code}")


def parse_directory_entry(buffer, offset=0):
    """Decode one "DV" directory entry (fixed 32 bytes + 20 bytes per dimension).

    Parameters
    ----------
    buffer : bytes
        Bytes holding the entry.
    offset : int, default 0
        Position of the entry's "DV" schema mark in `buffer`.

    Returns
    -------
    (DirectoryEntry, int)
        The entry and the offset just after it.

    Raises
    ------
    CziError
        Unknown schema, too many dimensions, duplicate or invalid dimensions,
        or a buffer that ends inside the entry.

    Examples
    --------
    >>> import struct
    >>> raw = b"DV" + struct.pack("<iqiiBB4si", 1, 544, 0, 0, 0, 0, bytes(4), 2)
    >>> raw += struct.pack("<4siifi", b"X", 0, 4, 0.0, 4)
    >>> raw += struct.pack("<4siifi", b"Y", 0, 2, 0.0, 2)
    >>> entry, end = parse_directory_entry(raw)
    >>> entry.pixel_type, entry.file_position, [d.name for d in entry.dimensions], end
    (1, 544, ['X', 'Y'], 72)
    """
    if len(buffer) < offset + DIRECTORY_ENTRY_FIXED_BYTES:
        raise CziError("Directory entry is truncated")
    if buffer[offset:offset + 2] != b"DV":
        raise CziError(f"Unsupported directory entry schema {buffer[offset:offset + 2]!r}")
    pixel_type, position, part, compression, pyramid, _spare, _spare4, count = (
        struct.unpack_from("<iqiiBB4si", buffer, offset + 2))
    if not 0 < count <= MAX_DIMENSIONS:
        raise CziError(f"Directory entry has {count} dimensions (limit {MAX_DIMENSIONS})")
    end = offset + DIRECTORY_ENTRY_FIXED_BYTES + count * DIMENSION_ENTRY_BYTES
    if len(buffer) < end:
        raise CziError("Directory entry dimensions are truncated")
    dimensions = []
    for index in range(count):
        name_raw, start, size, coordinate, stored = struct.unpack_from(
            "<4siifi", buffer, offset + DIRECTORY_ENTRY_FIXED_BYTES + index * DIMENSION_ENTRY_BYTES)
        name = name_raw.rstrip(b"\0")
        if len(name) != 1 or not name.isalpha() or not name.isupper():
            raise CziError(f"Invalid dimension name {name_raw!r}")
        if size <= 0 or stored <= 0:
            raise CziError(f"Dimension {name.decode()} has a non-positive size")
        dimensions.append(Dimension(name.decode("ascii"), start, size, coordinate, stored))
    names = [dimension.name for dimension in dimensions]
    if len(set(names)) != len(names):
        raise CziError(f"Duplicate dimension in directory entry: {names}")
    entry = DirectoryEntry(pixel_type, position, part, compression, pyramid,
                           tuple(dimensions), bytes(buffer[offset:end]))
    return entry, end


def segment_at(source, offset, file_size):
    """Read and check the 32-byte segment header at `offset`."""
    source.seek(offset)
    raw = read_exact(source, SEGMENT_HEADER_BYTES)
    name_raw = raw[:SEGMENT_ID_BYTES]
    name = name_raw.rstrip(b"\0")
    try:
        name_text = name.decode("ascii")
    except UnicodeDecodeError:
        name_text = ""
    if name_text not in KNOWN_SEGMENTS or b"\0" in name:
        raise CziError(f"Unknown segment id {name_raw!r} at byte {offset}")
    allocated, used = struct.unpack_from("<qq", raw, SEGMENT_ID_BYTES)
    if allocated < 0 or used < 0 or (used > allocated and name_text != DELETED_SEGMENT):
        raise CziError(f"Invalid sizes in segment {name_text} at byte {offset}")
    if offset + SEGMENT_HEADER_BYTES + allocated > file_size:
        raise CziError(f"Segment {name_text} at byte {offset} extends beyond the end of the file")
    return Segment(offset, name_text, allocated, used)


def walk_segments(source, file_size):
    """Return every segment from byte 0 to the end of the file, in order."""
    segments = []
    offset = 0
    while offset < file_size:
        segment = segment_at(source, offset, file_size)
        segments.append(segment)
        offset += SEGMENT_HEADER_BYTES + segment.allocated
    return segments


def parse_file_header(source, segment):
    source.seek(segment.offset + SEGMENT_HEADER_BYTES)
    raw = read_exact(source, 80)
    major, minor = struct.unpack_from("<ii", raw, 0)
    primary_guid, file_guid = raw[16:32], raw[32:48]
    part, directory, metadata, pending, attdir = struct.unpack_from("<iqqiq", raw, 48)
    if (major, minor) != (1, 0):
        raise CziError(f"Unsupported CZI version {major}.{minor} (expected 1.0)")
    if part != 0 or primary_guid != file_guid:
        raise CziError("Multi-part CZI files are unsupported")
    if pending:
        raise CziError("The file header says an update is pending (file was not closed cleanly)")
    return {"version": f"{major}.{minor}", "file_guid": file_guid.hex(),
            "directory_position": directory, "metadata_position": metadata,
            "attachment_directory_position": attdir}


def check_xml_bytes(raw, what):
    if b"<!DOCTYPE" in raw or b"<!ENTITY" in raw:
        raise CziError(f"{what}: XML DTDs and custom entities are unsupported")
    try:
        return ET.fromstring(raw)
    except ET.ParseError as error:
        raise CziError(f"{what}: XML is not well formed ({error})") from error


def read_subblock(source, segment, index, entry):
    """Check one ZISRAWSUBBLOCK segment against its directory entry."""
    source.seek(segment.offset + SEGMENT_HEADER_BYTES)
    head = read_exact(source, SUBBLOCK_HEADER_BYTES)
    metadata_size, attachment_size, data_size = struct.unpack_from("<iiq", head, 0)
    if metadata_size < 0 or attachment_size < 0 or data_size < 0:
        raise CziError(f"Subblock {index} has negative sizes")
    if SUBBLOCK_SIZES_BYTES + len(entry.raw) > SUBBLOCK_HEADER_BYTES:
        raise CziError(f"Subblock {index} has a directory entry longer than the "
                       "256-byte fixed header (layout not seen in samples)")
    embedded, _end = parse_directory_entry(head, SUBBLOCK_SIZES_BYTES)
    if embedded.raw != entry.raw:
        raise CziError(f"Subblock {index}: directory entry and subblock header disagree")
    if SUBBLOCK_HEADER_BYTES + metadata_size + data_size + attachment_size > segment.used:
        raise CziError(f"Subblock {index}: metadata, data and attachment exceed the segment")
    metadata_offset = segment.offset + SEGMENT_HEADER_BYTES + SUBBLOCK_HEADER_BYTES
    return Subblock(index, entry, metadata_offset, metadata_size,
                    metadata_offset + metadata_size, data_size, attachment_size)


def read_attachment_entry(raw):
    if raw[:2] != b"A1":
        raise CziError(f"Unsupported attachment entry schema {raw[:2]!r}")
    position, part = struct.unpack_from("<qi", raw, 12)
    return {
        "name": raw[48:128].split(b"\0", 1)[0].decode("utf-8", "replace"),
        "content_type": raw[40:48].split(b"\0", 1)[0].decode("ascii", "replace"),
        "content_guid": raw[24:40].hex(),
        "file_position": position,
        "file_part": part,
    }


def index_czi(source):
    """Walk and validate a CZI file opened in binary mode.

    Parameters
    ----------
    source : binary file object
        Seekable stream at any position (it is rewound).

    Returns
    -------
    CziFile
        Segments, file header, checked subblocks (directory order), global
        XML bytes and the attachment directory.

    Raises
    ------
    CziError
        Wrong signature, truncated or overlapping segments, directory and
        subblocks that disagree, or unsupported container variants.

    Examples
    --------
    >>> import io
    >>> index_czi(io.BytesIO(b"\\x89HDF\\r\\n\\x1a\\n" + bytes(600)))
    Traceback (most recent call last):
    extract_czi.CziError: Not a CZI file: no ZISRAWFILE segment at byte 0
    """
    file_size = source.seek(0, os.SEEK_END)
    source.seek(0)
    if source.read(SEGMENT_ID_BYTES) != FILE_SEGMENT.encode().ljust(SEGMENT_ID_BYTES, b"\0"):
        raise CziError("Not a CZI file: no ZISRAWFILE segment at byte 0")
    segments = walk_segments(source, file_size)
    by_offset = {segment.offset: segment for segment in segments}
    counts = Counter(segment.name for segment in segments)
    if counts[FILE_SEGMENT] != 1:
        raise CziError("Expected exactly one ZISRAWFILE segment")
    header = parse_file_header(source, segments[0])

    def located(position, name, required):
        if position == 0 and not required:
            return None
        segment = by_offset.get(position)
        if segment is None or segment.name != name:
            raise CziError(f"File header points to byte {position}, which is not a {name} segment")
        return segment

    directory = located(header["directory_position"], DIRECTORY_SEGMENT, True)
    metadata = located(header["metadata_position"], METADATA_SEGMENT, True)
    attdir = located(header["attachment_directory_position"], ATTDIR_SEGMENT, False)

    source.seek(directory.offset + SEGMENT_HEADER_BYTES)
    (entry_count,) = struct.unpack("<i", read_exact(source, 4))
    if not 0 <= entry_count <= MAX_DIRECTORY_ENTRIES:
        raise CziError(f"Invalid directory entry count {entry_count}")
    source.seek(directory.offset + SEGMENT_HEADER_BYTES)
    directory_raw = read_exact(source, directory.used)
    position = DIRECTORY_HEADER_BYTES
    entries = []
    for _ in range(entry_count):
        entry, position = parse_directory_entry(directory_raw, position)
        entries.append(entry)

    subblock_segments = {s.offset: s for s in segments if s.name == SUBBLOCK_SEGMENT}
    if len(subblock_segments) != entry_count:
        raise CziError(f"Directory lists {entry_count} subblocks but the file holds "
                       f"{len(subblock_segments)} subblock segments")
    seen = set()
    subblocks = []
    for index, entry in enumerate(entries):
        if entry.file_part != 0:
            raise CziError("Subblocks stored in other file parts are unsupported")
        segment = subblock_segments.get(entry.file_position)
        if segment is None or entry.file_position in seen:
            raise CziError(f"Directory entry {index} does not point to its own subblock segment")
        seen.add(entry.file_position)
        subblocks.append(read_subblock(source, segment, index, entry))

    source.seek(metadata.offset + SEGMENT_HEADER_BYTES)
    xml_size, xml_attachment = struct.unpack("<ii", read_exact(source, 8))
    if not 0 < xml_size <= MAX_XML_BYTES or xml_attachment < 0:
        raise CziError("Invalid global metadata size")
    if METADATA_HEADER_BYTES + xml_size + xml_attachment > metadata.used:
        raise CziError("Global metadata exceeds its segment")
    source.seek(metadata.offset + SEGMENT_HEADER_BYTES + METADATA_HEADER_BYTES)
    metadata_xml = read_exact(source, xml_size)

    attachments = []
    if attdir is not None:
        source.seek(attdir.offset + SEGMENT_HEADER_BYTES)
        (count,) = struct.unpack("<i", read_exact(source, 4))
        if count < 0 or ATTDIR_HEADER_BYTES + count * ATTACHMENT_ENTRY_BYTES > attdir.used:
            raise CziError("Invalid attachment directory")
        source.seek(attdir.offset + SEGMENT_HEADER_BYTES + ATTDIR_HEADER_BYTES)
        table = read_exact(source, count * ATTACHMENT_ENTRY_BYTES)
        for number_ in range(count):
            item = read_attachment_entry(table[number_ * ATTACHMENT_ENTRY_BYTES:
                                               (number_ + 1) * ATTACHMENT_ENTRY_BYTES])
            segment = by_offset.get(item["file_position"])
            if item["file_part"] != 0 or segment is None or segment.name != ATTACH_SEGMENT:
                raise CziError(f"Attachment {item['name']!r} does not point to an attachment segment")
            source.seek(segment.offset + SEGMENT_HEADER_BYTES)
            (data_size,) = struct.unpack("<q", read_exact(source, 8))
            if not 0 <= data_size <= segment.used - ATTACH_HEADER_BYTES:
                raise CziError(f"Attachment {item['name']!r} data exceeds its segment")
            item["data_offset"] = segment.offset + SEGMENT_HEADER_BYTES + ATTACH_HEADER_BYTES
            item["data_size"] = data_size
            attachments.append(item)
    return CziFile(file_size, header, tuple(segments), tuple(subblocks), metadata_xml,
                   tuple(attachments))


def is_pyramid(entry):
    """True for subsampled (pyramid) subblocks: stored size below logical size."""
    x, y = entry.dimension("X"), entry.dimension("Y")
    return bool(entry.pyramid_type) or x.size != x.stored_size or y.size != y.stored_size


def plane_problem(subblock):
    """Return why a full-resolution subblock cannot be extracted, or None."""
    entry = subblock.entry
    if entry.compression != 0:
        name = compression_name(entry.compression)
        if entry.compression == 4:
            return ("JPEG XR compressed subblocks are unsupported (compression id 4); "
                    "no JPEG XR decoder in this reader")
        if entry.compression in (5, 6):
            return (f"zstd compressed subblocks are unsupported ({name}); "
                    "this reader only extracts uncompressed pixels")
        return f"Compressed subblocks are unsupported ({name})"
    if entry.pixel_type not in PIXEL_TYPES:
        return f"Pixel type {pixel_type_name(entry.pixel_type)} is unsupported (only Gray8, Gray16)"
    for dimension in entry.dimensions:
        if dimension.name not in "XY" and (dimension.size != 1 or dimension.stored_size != 1):
            return f"Subblocks spanning several {dimension.name} indices are unsupported"
    width, height = entry.dimension("X").stored_size, entry.dimension("Y").stored_size
    expected = width * height * PIXEL_TYPES[entry.pixel_type][2]
    if subblock.data_size != expected:
        return (f"Data size {subblock.data_size} disagrees with {width}x{height} "
                f"{pixel_type_name(entry.pixel_type)} ({expected} bytes); padded or packed layout")
    if expected > MAX_PLANE_BYTES:
        return "Plane exceeds the reader memory limit"
    return None


def split_planes(czi):
    """Split subblocks into full-resolution planes and skipped pyramid levels.

    Raises
    ------
    CziError
        A subblock without X or Y, an unsupported full-resolution subblock
        (compression, pixel type, layout) or two planes with the same indices.
    """
    planes, skipped = [], []
    keys = set()
    for subblock in czi.subblocks:
        if subblock.entry.dimension("X") is None or subblock.entry.dimension("Y") is None:
            raise CziError(f"Subblock {subblock.index} lacks an X or Y dimension")
        if is_pyramid(subblock.entry):
            skipped.append(subblock)
            continue
        problem = plane_problem(subblock)
        if problem:
            raise CziError(f"Subblock {subblock.index}: {problem}")
        key = tuple((d.name, d.start) for d in subblock.entry.dimensions if d.name not in "XY")
        key += (("X", subblock.entry.dimension("X").start), ("Y", subblock.entry.dimension("Y").start))
        if key in keys:
            raise CziError(f"Subblock {subblock.index} repeats the indices of another subblock")
        keys.add(key)
        planes.append(subblock)
    return planes, skipped


def number(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def text_of(node, path):
    found = node.find(path) if node is not None else None
    if found is None or found.text is None:
        return None
    return found.text.strip()


def parse_global_metadata(root):
    """Pick sizes, channels, scaling and times from the global XML (raw strings kept)."""
    if root.tag != "ImageDocument" or root.find("Metadata") is None:
        raise CziError("Global metadata is not an ImageDocument")
    image = root.find("Metadata/Information/Image")
    sizes = {}
    if image is not None:
        for child in image:
            if child.tag.startswith("Size") and len(child) == 0 and child.text:
                sizes[child.tag[4:]] = int(child.text)
    channels = []
    if image is not None:
        for channel in image.findall("Dimensions/Channels/Channel"):
            item = {"id": channel.get("Id"), "name": channel.get("Name")}
            for field in ("Fluor", "ExcitationWavelength", "EmissionWavelength", "ExposureTime",
                          "PixelType", "ComponentBitCount", "AcquisitionMode",
                          "IlluminationType", "ContrastMethod"):
                value = text_of(channel, field)
                if value is not None:
                    item[field] = value
            channels.append(item)
    scaling = {}
    for distance in root.findall("Metadata/Scaling/Items/Distance"):
        value = text_of(distance, "Value")
        scaling[distance.get("Id")] = {
            "value_m_per_pixel": number(value), "raw_value": value,
            "default_unit_format": text_of(distance, "DefaultUnitFormat"),
        }
    scenes = []
    if image is not None:
        for scene in image.findall("Dimensions/S/Scenes/Scene"):
            scenes.append({"index": scene.get("Index"), "name": scene.get("Name"),
                           "center_position": text_of(scene, "CenterPosition")})
    acquisition = {
        "acquisition_date_and_time": text_of(image, "AcquisitionDateAndTime"),
        "t_start_time": text_of(image, "Dimensions/T/StartTime"),
        "t_interval_start": text_of(image, "Dimensions/T/Positions/Interval/Start"),
        "t_interval_increment": text_of(image, "Dimensions/T/Positions/Interval/Increment"),
        "z_interval_start": text_of(image, "Dimensions/Z/Positions/Interval/Start"),
        "z_interval_increment": text_of(image, "Dimensions/Z/Positions/Interval/Increment"),
    }
    return {
        "sizes": sizes,
        "pixel_type": text_of(image, "PixelType"),
        "component_bit_count": text_of(image, "ComponentBitCount"),
        "original_compression_method": text_of(image, "OriginalCompressionMethod"),
        "channels": channels,
        "scenes": scenes,
        "scaling": scaling,
        "acquisition": {key: value for key, value in acquisition.items() if value is not None},
    }


def subblock_tags(source, subblock):
    """Return (verbatim XML text, selected tag values) of a subblock's own metadata."""
    if not subblock.metadata_size:
        return "", {}
    source.seek(subblock.metadata_offset)
    raw = read_exact(source, subblock.metadata_size)
    root = check_xml_bytes(raw, f"Subblock {subblock.index} metadata")
    tags = {}
    for field in ("AcquisitionTime", "StageXPosition", "StageYPosition", "FocusPosition"):
        value = text_of(root, "Tags/" + field)
        if value is not None:
            tags[field] = value
    valid_bits = text_of(root, "DataSchema/ValidBitsPerPixel")
    if valid_bits is not None:
        tags["ValidBitsPerPixel"] = valid_bits
    return raw.decode("utf-8"), tags


def file_sha256(source):
    digest = hashlib.sha256()
    source.seek(0)
    while chunk := source.read(CHUNK_BYTES):
        digest.update(chunk)
    return digest.hexdigest()


def dimension_summary(subblocks):
    summary = {}
    for subblock in subblocks:
        for dimension in subblock.entry.dimensions:
            item = summary.setdefault(dimension.name, {"meaning": DIMENSION_MEANINGS.get(
                dimension.name, "unknown"), "indices": set(), "sizes": set(), "stored": set()})
            item["indices"].add(dimension.start)
            item["sizes"].add(dimension.size)
            item["stored"].add(dimension.stored_size)
    result = {}
    for name, item in summary.items():
        entry = {"meaning": item["meaning"]}
        if name in "XY":
            entry.update(start_min=min(item["indices"]), start_max=max(item["indices"]),
                         distinct_starts=len(item["indices"]), sizes=sorted(item["sizes"]),
                         stored_sizes=sorted(item["stored"]), unit="pixel")
        else:
            entry.update(count=len(item["indices"]), index_min=min(item["indices"]),
                         index_max=max(item["indices"]))
        result[name] = entry
    return result


def summarize(source, czi):
    """Build the JSON-ready description printed by `inspect` (no pixels read)."""
    root = check_xml_bytes(czi.metadata_xml, "Global metadata")
    segments = Counter(segment.name for segment in czi.segments)
    full = [s for s in czi.subblocks if not is_pyramid(s.entry)]
    pyramid = [s for s in czi.subblocks if is_pyramid(s.entry)]
    problems = sorted({p for p in (plane_problem(s) for s in full) if p})
    return {
        "format": "ZEISS CZI",
        "version": czi.header["version"],
        "file_size": czi.file_size,
        "source_sha256": file_sha256(source),
        "segments": dict(sorted(segments.items())),
        "subblocks": len(czi.subblocks),
        "full_resolution_subblocks": len(full),
        "pyramid_subblocks_skipped": len(pyramid),
        "pixel_types": dict(Counter(pixel_type_name(s.entry.pixel_type) for s in czi.subblocks)),
        "compression": dict(Counter(compression_name(s.entry.compression) for s in czi.subblocks)),
        "dimensions_full_resolution": dimension_summary(full),
        "extractable": not problems,
        "problems": problems,
        "global_metadata": parse_global_metadata(root),
        "attachments": list(czi.attachments),
    }


def npy_header(dtype, height, width):
    """Return the version 1.0 .npy header for a C-ordered 2-D array.

    Examples
    --------
    >>> header = npy_header("<u2", 2, 3)
    >>> header[:8], len(header) % 64
    (b'\\x93NUMPY\\x01\\x00', 0)
    """
    text = (f"{{'descr': {dtype!r}, 'fortran_order': False, "
            f"'shape': ({height}, {width}), }}").encode("ascii")
    prefix = b"\x93NUMPY\x01\x00"
    padding = (-(len(prefix) + 2 + len(text) + 1)) % 64
    text += b" " * padding + b"\n"
    return prefix + struct.pack("<H", len(text)) + text


def parse_selection(items, names):
    selection = {}
    for item in items or ():
        name, separator, value = item.partition("=")
        name = name.strip().upper()
        if not separator or name not in names or name in "XY":
            raise CziError(f"Use --select DIM=INDEX with DIM in {sorted(set(names) - set('XY'))}")
        try:
            selection[name] = int(value)
        except ValueError as error:
            raise CziError(f"Selection index must be an integer: {item!r}") from error
    return selection


def extract(source, source_path, czi, output, force=False, selection_items=None):
    """Write metadata.json, planes.csv, the verbatim XML and one .npy per plane.

    Parameters
    ----------
    source : binary file object
        The open CZI file that produced `czi`.
    source_path : pathlib.Path
        Its path (only the name is recorded).
    czi : CziFile
        Result of `index_czi(source)`.
    output : pathlib.Path
        Fresh directory (must not exist unless `force`).
    force : bool, default False
        Replace files of the same names in an existing directory.
    selection_items : list of str, optional
        Filters such as ["T=0", "S=1"].

    Returns
    -------
    dict
        The metadata written to metadata.json.

    Raises
    ------
    CziError
        Unsupported variants, bad selection or an existing output directory.
    """
    planes, skipped = split_planes(czi)
    names = [d.name for s in planes for d in s.entry.dimensions]
    order = list(dict.fromkeys(names))
    index_dims = [name for name in order if name not in "XY"]
    selection = parse_selection(selection_items, order)
    chosen = [p for p in planes
              if all(p.entry.dimension(k) is not None and p.entry.dimension(k).start == v
                     for k, v in selection.items())]
    if not chosen:
        raise CziError(f"No full-resolution plane matches the selection {selection}")
    summary = summarize(source, czi)
    if output.exists() and not force:
        raise CziError(f"Output directory {output} exists (use --force to replace its files)")
    output.mkdir(parents=True, exist_ok=force)
    mode = "wb" if force else "xb"

    xml_name = "metadata_original.xml"
    with (output / xml_name).open(mode) as target:
        target.write(czi.metadata_xml)

    rows, sub_xml = [], []
    for plane in chosen:
        entry = plane.entry
        x, y = entry.dimension("X"), entry.dimension("Y")
        dtype = PIXEL_TYPES[entry.pixel_type][1]
        stem = "plane_" + "_".join(f"{d}{entry.dimension(d).start}" for d in index_dims
                                   if entry.dimension(d) is not None)
        name = stem + ".npy"
        source.seek(plane.data_offset)
        data = read_exact(source, plane.data_size)
        with (output / name).open(mode) as target:
            target.write(npy_header(dtype, y.stored_size, x.stored_size))
            target.write(data)
        xml_text, tags = subblock_tags(source, plane)
        row = {"file": name, "subblock_index": plane.index}
        for dimension_name in index_dims:
            dimension = entry.dimension(dimension_name)
            row[dimension_name] = "" if dimension is None else dimension.start
            row[dimension_name + "_start_coordinate"] = (
                "" if dimension is None else repr(dimension.start_coordinate))
        row.update({
            "X_start": x.start, "Y_start": y.start, "X_size": x.size, "Y_size": y.size,
            "X_stored_size": x.stored_size, "Y_stored_size": y.stored_size,
            "height": y.stored_size, "width": x.stored_size,
            "pixel_type": pixel_type_name(entry.pixel_type), "dtype": dtype,
            "compression": entry.compression, "pyramid_type": entry.pyramid_type,
            "segment_offset": entry.file_position, "data_offset": plane.data_offset,
            "data_bytes": plane.data_size,
            "acquisition_time": tags.get("AcquisitionTime", ""),
            "stage_x_um": tags.get("StageXPosition", ""),
            "stage_y_um": tags.get("StageYPosition", ""),
            "focus_um": tags.get("FocusPosition", ""),
            "valid_bits_per_pixel": tags.get("ValidBitsPerPixel", ""),
            "plane_sha256": hashlib.sha256(data).hexdigest(),
        })
        rows.append(row)
        sub_xml.append({"subblock_index": plane.index, "file": name, "xml": xml_text})

    with (output / "planes.csv").open(mode[0], encoding="utf-8", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    with (output / "subblock_metadata.jsonl").open(mode[0], encoding="utf-8") as target:
        for item in sub_xml:
            target.write(json.dumps(item, ensure_ascii=False) + "\n")

    metadata = {
        "source_file": source_path.name,
        "source_sha256": summary["source_sha256"],
        "source_size": czi.file_size,
        "format": "ZEISS CZI",
        "version": czi.header["version"],
        "variant": "uncompressed " + "/".join(sorted(summary["pixel_types"])),
        "reader": {"name": READER_NAME, "version": READER_VERSION},
        "axes": {
            "plane": ["Y", "X"],
            "index_dimensions": index_dims,
            "dimensions": summary["dimensions_full_resolution"],
            "units": {"X_start/Y_start": "pixel in the global CZI pixel grid",
                      "stage_x_um/stage_y_um/focus_um": "micrometre (subblock metadata text)",
                      "scaling": "metre per pixel (Scaling/Items/Distance/Value)"},
        },
        "physical_sizes": summary["global_metadata"]["scaling"],
        "global_metadata": summary["global_metadata"],
        "segments": summary["segments"],
        "subblocks": summary["subblocks"],
        "planes_written": len(rows),
        "selection": selection,
        "skipped_subblocks": [{"subblock_index": s.index,
                               "reason": "pyramid/subsampled level (stored size < logical size)",
                               "pyramid_type": s.entry.pyramid_type,
                               "X": [s.entry.dimension("X").size, s.entry.dimension("X").stored_size],
                               "Y": [s.entry.dimension("Y").size, s.entry.dimension("Y").stored_size]}
                              for s in skipped],
        "compression": summary["compression"],
        "attachments_not_decoded": summary["attachments"],
        "outputs": ["metadata.json", "planes.csv", "subblock_metadata.jsonl", xml_name]
                   + [row["file"] for row in rows],
        "notes": "Pixel values are raw stored integers (little-endian); no scaling applied.",
    }
    with (output / "metadata.json").open(mode[0], encoding="utf-8") as target:
        target.write(json.dumps(metadata, ensure_ascii=False, indent=2) + "\n")
    return metadata


def open_checked(path, max_bytes):
    size = path.stat().st_size
    if size > max_bytes:
        raise CziError(f"File is {size} bytes, above the {max_bytes}-byte limit (--max-bytes)")
    return path.open("rb")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    subparsers = parser.add_subparsers(dest="command", required=True)
    inspect = subparsers.add_parser("inspect", help="Print a JSON summary of the CZI file")
    inspect.add_argument("source", type=Path)
    extract_parser = subparsers.add_parser("extract", help="Write raw .npy planes and metadata")
    extract_parser.add_argument("source", type=Path)
    extract_parser.add_argument("--output", type=Path, required=True,
                                help="Fresh output directory")
    extract_parser.add_argument("--force", action="store_true",
                                help="Replace the reader's files in an existing directory")
    extract_parser.add_argument("--select", action="append", metavar="DIM=INDEX",
                                help="Keep only planes with this index, e.g. T=0 (repeatable)")
    for sub in (inspect, extract_parser):
        sub.add_argument("--max-bytes", type=int, default=MAX_FILE_BYTES,
                         help="Refuse larger files (default 4 GiB)")
    sys.stdout.reconfigure(encoding="utf-8")  # JSON on stdout is UTF-8, whatever the console
    args = parser.parse_args(argv)
    try:
        with open_checked(args.source, args.max_bytes) as source:
            czi = index_czi(source)
            if args.command == "inspect":
                print(json.dumps(summarize(source, czi), ensure_ascii=False, indent=2))
            else:
                metadata = extract(source, args.source, czi, args.output, args.force, args.select)
                print(json.dumps({"output": str(args.output),
                                  "planes_written": metadata["planes_written"]}))
    except (OSError, CziError, UnicodeError) as error:
        print(f"CZI: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
