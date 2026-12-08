# SPDX-License-Identifier: MIT
"""Read Evident/Olympus FluoView .oir confocal image files.

An OIR file starts with the 16-byte signature ``OLYMPUSRAWFORMAT``. It holds a
sequence of chunks (pixel strips, per-frame XML, metadata blocks, a BMP
thumbnail) followed by an index of chunk offsets. Pixel planes are stored as
uncompressed little-endian 16-bit strips named
``<frame>_<channel uuid>_<strip number>`` where ``<frame>`` encodes the plane
position, e.g. ``t003_0_1`` or ``l002z004_0_1`` (t = time, z = Z, l = lambda,
1-based). The last metadata block lists every frame, strip and channel and
carries the image XML (channels, axes, pixel sizes).

Supported: files whose planes are 2-byte grayscale strips, with any
combination of TIMELAPSE, ZSTACK and LAMBDA axes and several channels, as
verified on FluoView FV1200-era (container version 1) and FV4000 (version 3)
samples. Rejected with a clear error: files without pixel strips (e.g. the
overview ``Map`` files of tiling runs, whose image lives in a sidecar), any
other pixel depth, unknown chunk/section types, strips that are not
contiguous, missing planes, inconsistent sizes and truncated files.

The reference ("REF_LSM0") images stored next to the series are not part
of the series and are not exported; their count is reported.

Independent implementation using only the Python standard library.

Examples
--------
>>> parse_frame_name("l002t004_0_1")
{'l': 1, 't': 3}
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import struct
import sys
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path
from typing import BinaryIO

READER_NAME = "extract_oir"
READER_VERSION = "1.0.0"

MAGIC = b"OLYMPUSRAWFORMAT"
FLUOVIEW_TAG = b"FLUOVIEW"
HEADER_SIZE = 0x60
HEADER_FORMAT = "<16sIIIIQQQIIQ8sII8s"
KNOWN_CONTAINER_VERSIONS = (1, 3)

MAX_FILE_BYTES = 4 * 1024**3
MAX_CHUNKS = 2_000_000
MAX_NAME_BYTES = 4096
MAX_METADATA_BYTES = 512 * 1024**2
MAX_ITEMS = 1_000_000

CHUNK_METADATA = 0
CHUNK_FRAME_XML = 1
CHUNK_THUMBNAIL = 2
CHUNK_STRIP = 3
CHUNK_MARKER = 5
INDEX_MARK = 0xFFFFFFFF

AXIS_BY_LETTER = {"t": "TIMELAPSE", "z": "ZSTACK", "l": "LAMBDA"}
LETTER_BY_AXIS = {v: k for k, v in AXIS_BY_LETTER.items()}
AXIS_UNITS = {"TIMELAPSE": "s", "ZSTACK": "um", "LAMBDA": "nm"}
AXIS_LABELS = {"TIMELAPSE": "time", "ZSTACK": "z", "LAMBDA": "lambda"}
FRAME_RE = re.compile(r"^((?:[a-z]\d{3})+)_0_1$")
STRIP_RE = re.compile(r"^(.+)_([0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12})_(\d+)$")
REFERENCE_PREFIX = "REF_LSM0"

SECTION_XML = {1: "fileinfo", 2: "imageProperties", 3: "annotation", 4: "overlay", 14: "eventList"}


class OirError(ValueError):
    """Raised when an OIR file is malformed or uses an unsupported variant."""


@dataclass
class Strip:
    """One pixel strip chunk."""

    name: str
    frame: str
    channel_id: str
    number: int
    chunk_offset: int
    data_offset: int
    plane_offset: int
    length: int


@dataclass
class Channel:
    """A channel described in ``commonimage:imageInfo``."""

    id: str
    order: int
    name: str
    depth: int
    bit_counts: int
    color_type: str
    image_type: str
    length_um: dict[str, float | None]
    emission_range_nm: tuple[int, int] | None


@dataclass
class Axis:
    """A scan axis (TIMELAPSE, ZSTACK or LAMBDA)."""

    name: str
    size: int
    start: float
    end: float
    step: float

    @property
    def unit(self) -> str:
        return AXIS_UNITS[self.name]


@dataclass
class Plane:
    """One XY plane: position on every axis, channel and its strips."""

    indices: dict[str, int]
    channel: int
    strips: list[Strip]


@dataclass
class OirFile:
    """A parsed OIR file."""

    path: Path
    size: int
    container_version: int
    width: int
    height: int
    channels: list[Channel]
    axes: list[Axis]
    planes: list[Plane]
    reference_strips: int
    xml_blocks: dict[str, bytes]
    acquisition: dict[str, object]
    chunk_counts: dict[str, int] = field(default_factory=dict)

    @property
    def dimension_order(self) -> list[str]:
        """Axis labels used in plane indices and file names."""
        return [AXIS_LABELS[a.name] for a in self.axes] + ["channel"]


def read_exact(handle: BinaryIO, offset: int, size: int) -> bytes:
    """Read exactly ``size`` bytes at ``offset``.

    Parameters
    ----------
    handle : BinaryIO
        Binary file object.
    offset, size : int
        Absolute position and byte count.

    Returns
    -------
    bytes
        The requested bytes.

    Raises
    ------
    OirError
        If the file ends early.

    Examples
    --------
    >>> import io
    >>> read_exact(io.BytesIO(b"OLYMPUS"), 1, 3)
    b'LYM'
    """
    if offset < 0 or size < 0:
        raise OirError(f"invalid read request: offset {offset}, size {size}")
    handle.seek(offset)
    data = handle.read(size)
    if len(data) != size:
        raise OirError(f"truncated file: needed {size} bytes at offset {offset}, got {len(data)}")
    return data


def parse_frame_name(frame: str) -> dict[str, int]:
    """Decode a frame name into 0-based axis indices.

    Parameters
    ----------
    frame : str
        Frame name such as ``t001_0_1`` or ``l003z002_0_1``.

    Returns
    -------
    dict[str, int]
        Axis letter -> 0-based index, in the order found in the name.

    Raises
    ------
    OirError
        If the name does not follow the verified pattern.

    Examples
    --------
    >>> parse_frame_name("t032_0_1")
    {'t': 31}
    """
    match = FRAME_RE.match(frame)
    if not match:
        raise OirError(f"unsupported frame name {frame!r}")
    letters = match.group(1)
    result: dict[str, int] = {}
    for k in range(0, len(letters), 4):
        letter, number = letters[k], int(letters[k + 1 : k + 4])
        if letter not in AXIS_BY_LETTER or letter in result or number < 1:
            raise OirError(f"unsupported frame name {frame!r}")
        result[letter] = number - 1
    return result


def read_header(handle: BinaryIO, file_size: int) -> dict[str, int]:
    """Read and check the 96-byte OIR header.

    Parameters
    ----------
    handle : BinaryIO
        Binary file object.
    file_size : int
        Actual size of the file in bytes.

    Returns
    -------
    dict[str, int]
        ``container_version``, ``index_offset``, ``index_count``.

    Raises
    ------
    OirError
        On a wrong signature, unknown constants or a size mismatch.

    Examples
    --------
    >>> import io
    >>> try:
    ...     read_header(io.BytesIO(b"II*\\x00" + bytes(200)), 204)
    ... except OirError as error:
    ...     print(error)
    not an OIR file (signature is not OLYMPUSRAWFORMAT)
    """
    if file_size < HEADER_SIZE:
        raise OirError(f"file of {file_size} bytes is too small for an OIR header")
    fields = struct.unpack(HEADER_FORMAT, read_exact(handle, 0, HEADER_SIZE))
    (magic, c12, c0, c1, c2, stored_size, index_offset, index_count, c1b, c0b, _thumb,
     tag, version, c2b, filler) = fields
    if magic != MAGIC:
        raise OirError("not an OIR file (signature is not OLYMPUSRAWFORMAT)")
    if (c12, c0, c1, c2, c1b, c0b, c2b) != (12, 0, 1, 2, 1, 0, 2) or tag != FLUOVIEW_TAG or filler != b"\xff" * 8:
        raise OirError("unknown OIR header layout (fixed header fields differ from verified samples)")
    if version not in KNOWN_CONTAINER_VERSIONS:
        raise OirError(f"unknown OIR container version {version} (verified: {KNOWN_CONTAINER_VERSIONS})")
    if stored_size != file_size:
        raise OirError(f"file size is {file_size} bytes but the header declares {stored_size} (truncated or altered copy)")
    if index_count > MAX_CHUNKS or index_offset + 4 + 8 * index_count != file_size:
        raise OirError("chunk index does not end exactly at the end of the file")
    return {"container_version": version, "index_offset": index_offset, "index_count": index_count}


def _walk(handle: BinaryIO, header: dict[str, int]):
    """Walk every chunk from 0x60 to the index and cross-check the index."""
    pos = HEADER_SIZE
    end = header["index_offset"]
    strips: list[Strip] = []
    metadata: list[tuple[int, int]] = []
    positions: list[int] = []
    counts = {"strip": 0, "frame_xml": 0, "thumbnail": 0, "metadata": 0, "marker": 0}
    while pos < end:
        if len(positions) > MAX_CHUNKS:
            raise OirError("too many chunks")
        a, b = struct.unpack("<II", read_exact(handle, pos, 8))
        positions.append(pos)
        if b == CHUNK_STRIP:
            plane_offset, length, name_len = struct.unpack("<III", read_exact(handle, pos + 8, 12))
            if name_len > MAX_NAME_BYTES or a != name_len + 12:
                raise OirError(f"malformed strip chunk at offset {pos}")
            raw_name = read_exact(handle, pos + 20, name_len)
            data_len, four = struct.unpack("<II", read_exact(handle, pos + 20 + name_len, 8))
            if data_len != length or four != 4:
                raise OirError(f"strip chunk at offset {pos} has inconsistent lengths")
            try:
                name = raw_name.decode("ascii")
            except UnicodeDecodeError as error:
                raise OirError(f"non-ASCII strip name at offset {pos}") from error
            match = STRIP_RE.match(name)
            if not match:
                raise OirError(f"unsupported strip name {name!r}")
            positions.append(pos + 20 + name_len)
            data_offset = pos + 28 + name_len
            strips.append(Strip(name, match.group(1), match.group(2), int(match.group(3)), pos,
                                data_offset, plane_offset, length))
            counts["strip"] += 1
            pos = data_offset + length
        elif a == 0 and b == CHUNK_MARKER:
            counts["marker"] += 1
            pos += 8
        elif b in (CHUNK_METADATA, CHUNK_FRAME_XML, CHUNK_THUMBNAIL):
            if b == CHUNK_METADATA:
                metadata.append((pos + 8, a))
                counts["metadata"] += 1
            elif b == CHUNK_FRAME_XML:
                counts["frame_xml"] += 1
            else:
                counts["thumbnail"] += 1
            pos += 8 + a
        else:
            raise OirError(f"unknown chunk type ({a}, {b}) at offset {pos}")
    if pos != end:
        raise OirError(f"chunks end at {pos}, not at the index offset {end}")
    index_raw = read_exact(handle, end, 4 + 8 * header["index_count"])
    if struct.unpack_from("<I", index_raw)[0] != INDEX_MARK:
        raise OirError("chunk index marker missing")
    index = list(struct.unpack_from(f"<{header['index_count']}Q", index_raw, 4))
    if sorted(index) != sorted(positions):
        raise OirError("chunk index does not match the chunks found in the file")
    return strips, metadata, index, counts


class _Cursor:
    def __init__(self, data: bytes) -> None:
        self.data = data
        self.pos = 0

    def u32(self) -> int:
        if self.pos + 4 > len(self.data):
            raise OirError("metadata block ends inside a number")
        (value,) = struct.unpack_from("<I", self.data, self.pos)
        self.pos += 4
        return value

    def count(self) -> int:
        value = self.u32()
        if value > MAX_ITEMS:
            raise OirError(f"metadata list of {value} items exceeds the limit")
        return value

    def string(self) -> bytes:
        size = self.u32()
        if self.pos + size > len(self.data):
            raise OirError("metadata block ends inside a string")
        value = self.data[self.pos : self.pos + size]
        self.pos += size
        return value

    def text(self) -> str:
        try:
            return self.string().decode("ascii")
        except UnicodeDecodeError as error:
            raise OirError("non-ASCII name in metadata block") from error


def parse_metadata_block(data: bytes) -> dict[str, object]:
    """Parse a metadata block (chunk type 0) into its sections.

    Parameters
    ----------
    data : bytes
        Block payload.

    Returns
    -------
    dict
        Keys: XML section names, ``frames``, ``strips``, ``strips_per_plane``,
        ``reference_strips``, ``channel_xml`` (list of (lsmChannel, imageDefinition)),
        ``luts``.

    Raises
    ------
    OirError
        On an unknown section or if the block is not consumed exactly.

    Examples
    --------
    >>> parse_metadata_block(b"")["frames"]
    {}
    """
    cur = _Cursor(data)
    out: dict[str, object] = {"frames": {}, "strips": {}, "strips_per_plane": {}, "reference_strips": {},
                              "channel_xml": [], "luts": [], "frame_ranges": [], "references": []}
    while cur.pos < len(data):
        if cur.pos + 36 > len(data):
            raise OirError("metadata block ends inside a section header")
        section, two = struct.unpack_from("<II", data, cur.pos)
        if two != 2:
            raise OirError(f"metadata section {section} has an unknown header")
        cur.pos += 36
        if section in SECTION_XML:
            out[SECTION_XML[section]] = cur.string()
        elif section in (5, 11):
            for _ in range(cur.count()):
                out["luts"].append((cur.text(), cur.string()))
        elif section in (6, 7):
            target = out["frames"] if section == 6 else out["strips"]
            for _ in range(cur.count()):
                name = cur.text()
                target[name] = cur.u32()
        elif section in (8, 13):
            target = out["strips_per_plane"] if section == 8 else out["reference_strips"]
            for _ in range(cur.count()):
                name = cur.text()
                target[name] = cur.u32()
        elif section == 9:
            for _ in range(cur.count()):
                out["frame_ranges"].append((cur.u32(), cur.text(), cur.text()))
        elif section == 10:
            for _ in range(cur.count()):
                kind = cur.text()
                if kind != "LSM":
                    raise OirError(f"unsupported channel group type {kind!r}")
                for _ in range(cur.count()):
                    out["channel_xml"].append((cur.string(), cur.string()))
        elif section == 12:
            for _ in range(cur.count()):
                out["references"].append((cur.text(), cur.u32()))
        else:
            raise OirError(f"unknown metadata section {section}")
    if cur.pos != len(data):
        raise OirError("metadata block not consumed exactly")
    return out


def _parse_xml(raw: bytes, what: str) -> ET.Element:
    if b"<!DOCTYPE" in raw or b"<!ENTITY" in raw:
        raise OirError(f"{what} XML contains a DTD/entity declaration; refused")
    try:
        return ET.fromstring(raw)
    except ET.ParseError as error:
        raise OirError(f"{what} XML is malformed: {error}") from error


def _local(tag: str) -> str:
    return tag.rsplit("}", 1)[-1]


def _child(element: ET.Element, name: str) -> ET.Element | None:
    for child in element:
        if _local(child.tag) == name:
            return child
    return None


def _child_text(element: ET.Element, *path: str) -> str | None:
    node: ET.Element | None = element
    for name in path:
        node = _child(node, name) if node is not None else None
    return None if node is None or node.text is None else node.text.strip()


def _first_text(root: ET.Element, name: str) -> str | None:
    for element in root.iter():
        if _local(element.tag) == name and element.text and element.text.strip():
            return element.text.strip()
    return None


def _number(text: str | None, what: str, kind=float):
    if text is None:
        raise OirError(f"{what} missing in image XML")
    try:
        return kind(text)
    except ValueError as error:
        raise OirError(f"{what} is not a number: {text!r}") from error


def _image_info(root: ET.Element):
    info = next((el for el in root.iter() if _local(el.tag) == "imageInfo"), None)
    if info is None:
        raise OirError("imageProperties XML has no imageInfo element")
    width = _number(_child_text(info, "width"), "image width", int)
    height = _number(_child_text(info, "height"), "image height", int)
    channels: list[Channel] = []
    for phase in (el for el in info if _local(el.tag) == "phase"):
        for group in (el for el in phase if _local(el.tag) == "group"):
            for ch in (el for el in group if _local(el.tag) == "channel"):
                lengths = {k: (None if _child_text(ch, "length", k) is None
                               else _number(_child_text(ch, "length", k), f"channel length {k}"))
                           for k in "xyz"}
                for k in "xyz":
                    unit = _child_text(ch, "pixelUnit", k)
                    if unit not in (None, "MICRO_METER"):
                        raise OirError(f"unsupported pixel unit {unit!r}")
                emission = None
                start = next((el.text for el in ch.iter() if _local(el.tag) == "startWavelength"), None)
                stop = next((el.text for el in ch.iter() if _local(el.tag) == "endWavelength"), None)
                if start is not None and stop is not None:
                    emission = (_number(start, "start wavelength", int), _number(stop, "end wavelength", int))
                channels.append(Channel(
                    id=ch.attrib.get("id", ""),
                    order=_number(ch.attrib.get("order"), "channel order", int),
                    name=_child_text(ch, "name") or "",
                    depth=_number(_child_text(ch, "imageDefinition", "depth"), "channel depth", int),
                    bit_counts=_number(_child_text(ch, "imageDefinition", "bitCounts"), "bitCounts", int),
                    color_type=_child_text(ch, "imageDefinition", "colorType") or "",
                    image_type=_child_text(ch, "imageDefinition", "imageType") or "",
                    length_um=lengths,
                    emission_range_nm=emission,
                ))
    axes: list[Axis] = []
    for ax in (el for el in info if _local(el.tag) == "axis"):
        name = _child_text(ax, "axis")
        if name not in LETTER_BY_AXIS:
            raise OirError(f"unsupported axis {name!r}")
        axes.append(Axis(name, _number(_child_text(ax, "maxSize"), f"{name} maxSize", int),
                         _number(_child_text(ax, "startPosition"), f"{name} start"),
                         _number(_child_text(ax, "endPosition"), f"{name} end"),
                         _number(_child_text(ax, "step"), f"{name} step")))
    if not channels:
        raise OirError("imageInfo lists no channel")
    return width, height, channels, axes


def _acquisition(xml_blocks: dict[str, bytes], root: ET.Element) -> dict[str, object]:
    result: dict[str, object] = {}
    for key in ("creationDateTime", "systemName", "systemVersion"):
        result[key] = _first_text(root, key)
    lens = next((el for el in root.iter() if _local(el.tag) == "objectiveLens"), None)
    if lens is not None:
        result["objective"] = {k: _first_text(lens, k) for k in ("name", "magnification", "naValue", "immersion")}
    lasers = []
    for el in root.iter():
        if _local(el.tag) == "wavelength" and el.text and el.text.strip() not in lasers:
            lasers.append(el.text.strip())
    result["laser_wavelengths_nm_listed_in_xml"] = lasers
    if "fileinfo" in xml_blocks:
        info = _parse_xml(xml_blocks["fileinfo"], "fileinfo")
        result["file_format_version"] = _first_text(info, "version")
    return result


def open_oir(path: str | os.PathLike, max_bytes: int = MAX_FILE_BYTES) -> OirFile:
    """Parse and validate an OIR file (pixels are read with :func:`read_plane`).

    Parameters
    ----------
    path : str or os.PathLike
        The ``.oir`` file.
    max_bytes : int
        Refuse larger files.

    Returns
    -------
    OirFile
        Structure, channels, axes, planes and the original XML blocks.

    Raises
    ------
    OirError
        If the file is not an OIR file or uses an unsupported variant.

    Examples
    --------
    >>> try:
    ...     open_oir(__file__)
    ... except OirError as error:
    ...     print(error)
    not an OIR file (signature is not OLYMPUSRAWFORMAT)
    """
    path = Path(path)
    if not path.is_file():
        raise OirError(f"file not found: {path}")
    size = path.stat().st_size
    if size > max_bytes:
        raise OirError(f"file is {size} bytes, above the limit of {max_bytes} (use --max-bytes)")
    with path.open("rb") as handle:
        header = read_header(handle, size)
        strips, metadata_chunks, index, counts = _walk(handle, header)
        if not strips:
            raise OirError("file contains no pixel strips (e.g. an overview 'Map' file whose image is stored in a "
                           "sidecar); not supported")
        if not metadata_chunks:
            raise OirError("file contains no metadata block")
        start, length = metadata_chunks[-1]
        if length > MAX_METADATA_BYTES:
            raise OirError(f"metadata block of {length} bytes exceeds the limit")
        meta = parse_metadata_block(read_exact(handle, start, length))
    xml_blocks: dict[str, bytes] = {k: meta[k] for k in SECTION_XML.values() if k in meta}
    for k, (channel_xml, definition_xml) in enumerate(meta["channel_xml"]):
        xml_blocks[f"lsmChannel_{k}"] = channel_xml
        xml_blocks[f"imageDefinition_{k}"] = definition_xml
    for k, (_uuid, lut) in enumerate(meta["luts"]):
        xml_blocks[f"lut_{k}"] = lut
    if "imageProperties" not in xml_blocks:
        raise OirError("metadata block lacks the imageProperties XML")
    root = _parse_xml(xml_blocks["imageProperties"], "imageProperties")
    width, height, channels, axes = _image_info(root)

    # Strips: every strip listed in section 7 must exist and point to its own chunk.
    by_name = {s.name: s for s in strips}
    if len(by_name) != len(strips):
        raise OirError("duplicate strip names")
    if set(meta["strips"]) != set(by_name):
        raise OirError("strip list in the metadata does not match the strips in the file")
    for name, number in meta["strips"].items():
        if number >= len(index) or index[number] != by_name[name].chunk_offset:
            raise OirError(f"metadata index of strip {name!r} does not point to its chunk")

    channel_pos = {c.id: k for k, c in enumerate(channels)}
    grouped: dict[tuple[str, str], list[Strip]] = {}
    reference = 0
    for s in strips:
        if s.frame.startswith(REFERENCE_PREFIX):
            reference += 1
            continue
        grouped.setdefault((s.frame, s.channel_id), []).append(s)
    frames = sorted({frame for frame, _ in grouped})
    if {f for f in meta["frames"] if not f.startswith(REFERENCE_PREFIX)} != set(frames):
        raise OirError("frame list in the metadata does not match the strips in the file")

    present_axes = [a for a in axes if a.size > 1 or any(LETTER_BY_AXIS[a.name] in parse_frame_name(f) for f in frames)]
    letters = [LETTER_BY_AXIS[a.name] for a in present_axes]
    for frame in frames:
        indices = parse_frame_name(frame)
        if sorted(indices) != sorted(letters):
            raise OirError(f"frame {frame!r} does not match the axes declared in the image XML ({letters})")
        for a in present_axes:
            if indices[LETTER_BY_AXIS[a.name]] >= a.size:
                raise OirError(f"frame {frame!r} lies outside {a.name} size {a.size}")
    expected_frames = 1
    for a in present_axes:
        expected_frames *= a.size
    if len(frames) != expected_frames:
        raise OirError(f"{len(frames)} frames found, the axes declare {expected_frames} (incomplete acquisition?)")

    plane_bytes = width * height * 2
    planes: list[Plane] = []
    for frame in frames:
        for ch_id in {cid for f, cid in grouped if f == frame} - set(channel_pos):
            raise OirError(f"strip channel {ch_id} is not described in the image XML")
        indices = parse_frame_name(frame)
        for k, channel in enumerate(channels):
            if channel.depth != 2:
                raise OirError(f"channel {channel.name}: pixel depth {channel.depth} bytes is not supported (only 2)")
            if channel.bit_counts > 16 or channel.color_type != "GlayScale":
                raise OirError(f"channel {channel.name}: unsupported image definition")
            group = grouped.get((frame, channel.id))
            if not group:
                raise OirError(f"plane {frame!r} channel {channel.name} has no strips")
            group.sort(key=lambda s: s.number)
            if [s.number for s in group] != list(range(len(group))):
                raise OirError(f"plane {frame!r} channel {channel.name}: strip numbers are not 0..n-1")
            if meta["strips_per_plane"].get(channel.id) != len(group):
                raise OirError(f"plane {frame!r} channel {channel.name}: strip count differs from metadata")
            running = 0
            for s in group:
                if s.plane_offset != running:
                    raise OirError(f"plane {frame!r} channel {channel.name}: strips are not contiguous")
                running += s.length
            if running != plane_bytes:
                raise OirError(f"plane {frame!r} channel {channel.name}: {running} bytes, expected {plane_bytes}")
            planes.append(Plane({L: indices[L] for L in letters}, k, group))
    order = [LETTER_BY_AXIS[a.name] for a in present_axes]
    planes.sort(key=lambda p: tuple(p.indices[L] for L in order) + (p.channel,))
    return OirFile(path, size, header["container_version"], width, height, channels, present_axes, planes,
                   reference, xml_blocks, _acquisition(xml_blocks, root), counts)


def read_plane(oir: OirFile, plane: Plane) -> bytes:
    """Return the raw plane: ``height*width`` little-endian uint16, row-major.

    Parameters
    ----------
    oir : OirFile
        Result of :func:`open_oir`.
    plane : Plane
        One element of ``oir.planes``.

    Returns
    -------
    bytes
        ``2 * height * width`` bytes.

    Raises
    ------
    OirError
        If the file changed or is truncated.

    Examples
    --------
    >>> callable(read_plane)
    True
    """
    out = bytearray()
    with oir.path.open("rb") as handle:
        for s in plane.strips:
            out += read_exact(handle, s.data_offset, s.length)
    return bytes(out)


def plane_label(oir: OirFile, plane: Plane) -> str:
    """File-name stem for a plane, e.g. ``plane_t003_c0``.

    Examples
    --------
    >>> callable(plane_label)
    True
    """
    parts = []
    for a in oir.axes:
        width = max(3, len(str(a.size - 1)))
        parts.append(f"{LETTER_BY_AXIS[a.name]}{plane.indices[LETTER_BY_AXIS[a.name]]:0{width}d}")
    parts.append(f"c{plane.channel}")
    return "plane_" + "_".join(parts)


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def describe(oir: OirFile, sha256: str) -> dict[str, object]:
    """JSON-serialisable description (used by ``inspect`` and metadata.json).

    Examples
    --------
    >>> callable(describe)
    True
    """
    first = oir.channels[0]
    axes = []
    for a in oir.axes:
        axes.append({"name": AXIS_LABELS[a.name], "oir_axis": a.name, "size": a.size, "unit": a.unit,
                     "start": a.start, "end": a.end, "step": a.step,
                     "values_start_plus_index_times_step": [a.start + i * a.step for i in range(a.size)]})
    return {
        "reader": READER_NAME,
        "reader_version": READER_VERSION,
        "source_file": oir.path.name,
        "source_sha256": sha256,
        "format": "Olympus/Evident OIR (OLYMPUSRAWFORMAT)",
        "container_version": oir.container_version,
        "variant": "uncompressed 16-bit strips",
        "dimensions": {"x": oir.width, "y": oir.height, **{AXIS_LABELS[a.name]: a.size for a in oir.axes},
                       "channel": len(oir.channels)},
        "dimension_order": ["y", "x"] + oir.dimension_order,
        "plane_count": len(oir.planes),
        "dtype": "uint16 little-endian",
        "physical_size": {"x": first.length_um["x"], "y": first.length_um["y"], "z": first.length_um["z"],
                          "unit": "um"},
        "axes": axes,
        "channels": [{"index": k, "id": c.id, "order": c.order, "name": c.name, "bit_counts": c.bit_counts,
                      "depth_bytes": c.depth, "image_type": c.image_type,
                      "emission_range_nm": list(c.emission_range_nm) if c.emission_range_nm else None,
                      "pixel_size_um": c.length_um} for k, c in enumerate(oir.channels)],
        "reference_strips_not_exported": oir.reference_strips,
        "chunk_counts": oir.chunk_counts,
        "acquisition": oir.acquisition,
    }


def write_npy(handle: BinaryIO, data: bytes, height: int, width: int) -> None:
    """Write raw little-endian uint16 samples as a version-1.0 ``.npy`` file.

    Examples
    --------
    >>> import io
    >>> buffer = io.BytesIO()
    >>> write_npy(buffer, b"\\x01\\x00\\x02\\x00", 1, 2)
    >>> value = buffer.getvalue()
    >>> value[:6], len(value) % 64 == 4, value[-4:]
    (b'\\x93NUMPY', True, b'\\x01\\x00\\x02\\x00')
    """
    if len(data) != 2 * height * width:
        raise OirError("plane size does not match its shape")
    header = f"{{'descr': '<u2', 'fortran_order': False, 'shape': ({height}, {width}), }}".encode("ascii")
    prefix = b"\x93NUMPY\x01\x00"
    header += b" " * ((-(len(prefix) + 2 + len(header) + 1)) % 64) + b"\n"
    handle.write(prefix + struct.pack("<H", len(header)) + header)
    handle.write(data)


def _select(oir: OirFile, channels: list[int] | None, picks: list[str] | None) -> list[Plane]:
    wanted: dict[str, set[int]] = {}
    for pick in picks or []:
        letter, _, value = pick.partition("=")
        if letter not in [LETTER_BY_AXIS[a.name] for a in oir.axes] or not value.isdigit():
            raise OirError(f"invalid --index {pick!r} (use e.g. t=0 with an axis of this file)")
        wanted.setdefault(letter, set()).add(int(value))
    if channels is not None:
        for c in channels:
            if not 0 <= c < len(oir.channels):
                raise OirError(f"channel {c} does not exist ({len(oir.channels)} channels)")
    selected = [p for p in oir.planes
                if (channels is None or p.channel in channels)
                and all(p.indices[L] in values for L, values in wanted.items())]
    if not selected:
        raise OirError("selection matches no plane")
    return selected


def extract(oir: OirFile, output: Path, force: bool = False, channels: list[int] | None = None,
            picks: list[str] | None = None) -> dict[str, object]:
    """Write planes (.npy), planes.csv, metadata.json and the original XML.

    Parameters
    ----------
    oir : OirFile
        Parsed file.
    output : Path
        Directory to create (must not exist unless ``force``).
    force : bool
        Allow an existing directory; files written by the reader are replaced.
    channels : list[int] or None
        0-based channel indices to export (all if None).
    picks : list[str] or None
        Axis selections such as ``["t=0", "l=2"]`` (0-based).

    Returns
    -------
    dict
        The metadata written to ``metadata.json``.

    Examples
    --------
    >>> callable(extract)
    True
    """
    selected = _select(oir, channels, picks)
    if output.exists() and not force:
        raise OirError(f"output directory {output} exists (use --force)")
    output.mkdir(parents=True, exist_ok=force)
    mode = "wb" if force else "xb"
    sha = _sha256_file(oir.path)
    outputs: list[str] = []
    rows = []
    for plane in selected:
        data = read_plane(oir, plane)
        name = plane_label(oir, plane) + ".npy"
        with (output / name).open(mode) as handle:
            write_npy(handle, data, oir.height, oir.width)
        row = {AXIS_LABELS[a.name]: plane.indices[LETTER_BY_AXIS[a.name]] for a in oir.axes}
        row.update({"channel": plane.channel, "channel_name": oir.channels[plane.channel].name, "file": name,
                    "height": oir.height, "width": oir.width, "dtype": "<u2",
                    "sha256": hashlib.sha256(data).hexdigest()})
        rows.append(row)
        outputs.append(name)
    with (output / "planes.csv").open(mode.replace("b", ""), newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    outputs.append("planes.csv")
    for key, raw in oir.xml_blocks.items():
        name = f"metadata_original_{key}.xml"
        with (output / name).open(mode) as handle:
            handle.write(raw)
        outputs.append(name)
    meta = describe(oir, sha)
    meta["planes_sha256_of"] = "raw little-endian uint16 bytes of the plane"
    meta["outputs"] = outputs + ["metadata.json"]
    with (output / "metadata.json").open(mode.replace("b", ""), encoding="utf-8") as handle:
        json.dump(meta, handle, indent=2)
        handle.write("\n")
    return meta


def main(argv: list[str] | None = None) -> int:
    """Command-line entry point."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p_inspect = sub.add_parser("inspect", help="print a JSON summary")
    p_inspect.add_argument("source", type=Path)
    p_inspect.add_argument("--max-bytes", type=int, default=MAX_FILE_BYTES)
    p_extract = sub.add_parser("extract", help="write planes and metadata to a new directory")
    p_extract.add_argument("source", type=Path)
    p_extract.add_argument("--output", type=Path, required=True)
    p_extract.add_argument("--force", action="store_true")
    p_extract.add_argument("--max-bytes", type=int, default=MAX_FILE_BYTES)
    p_extract.add_argument("--channel", type=int, action="append", help="0-based channel index (repeatable)")
    p_extract.add_argument("--index", action="append", metavar="AXIS=I",
                           help="0-based axis selection, e.g. t=0, z=2, l=4 (repeatable)")
    args = parser.parse_args(argv)
    try:
        oir = open_oir(args.source, args.max_bytes)
        if args.command == "inspect":
            print(json.dumps(describe(oir, _sha256_file(oir.path)), indent=2))
        else:
            meta = extract(oir, args.output, args.force, args.channel, args.index)
            print(json.dumps({"output": str(args.output), "files": len(meta["outputs"])}))
    except (OirError, OSError) as error:
        print(f"OIR: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
