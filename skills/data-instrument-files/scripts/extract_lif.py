# SPDX-License-Identifier: MIT
"""Inspect Leica LIF v2 and extract one raw XY plane as a NumPy array.

Format facts: https://openreadout.github.io/openreadout/formats/lif.html
Independent implementation using only the Python standard library.
"""

import argparse
import json
import os
import struct
import sys
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path

MAX_XML_BYTES = 64 * 1024 * 1024
MAX_BLOCK_ID_UNITS = 4096
MAX_READ_ROW_BYTES = 64 * 1024 * 1024
AXIS_NAMES = {1: "x", 2: "y", 3: "z", 4: "t", 5: "lambda", 10: "tile"}
FLIM_PATH = "Data/SingleMoleculeDetection"


class LifError(ValueError):
    """Invalid container or unsupported image layout."""


@dataclass(frozen=True)
class MemoryBlock:
    offset: int
    length: int


@dataclass(frozen=True)
class Plane:
    block_offset: int
    width: int
    height: int
    sample_bytes: int
    pixel_stride: int
    row_stride: int


def read_exact(source, size):
    data = source.read(size)
    if len(data) != size:
        raise LifError("Unexpected end of file")
    return data


def header_sizes(source):
    marker, header_length, delimiter = struct.unpack("<IIB", read_exact(source, 9))
    if marker != 0x70 or delimiter != 0x2A:
        raise LifError(f"Invalid LIF header marker at byte {source.tell() - 9}")
    return header_length


def index_lif(source):
    file_size = os.fstat(source.fileno()).st_size
    header_length = header_sizes(source)
    (xml_units,) = struct.unpack("<I", read_exact(source, 4))
    xml_bytes = xml_units * 2
    if header_length != xml_bytes + 5 or not 0 < xml_bytes <= MAX_XML_BYTES:
        raise LifError("Invalid XML header length or header exceeds the reader limit")
    xml_raw = read_exact(source, xml_bytes)
    xml_text = xml_raw.decode("utf-16-le").removeprefix("\ufeff")
    if "<!DOCTYPE" in xml_text or "<!ENTITY" in xml_text:
        raise LifError("XML DTDs and custom entities are unsupported")
    root = ET.fromstring(xml_text)
    if root.tag != "LMSDataContainerHeader" or root.get("Version") != "2":
        raise LifError("Expected Leica LIF container version 2")

    blocks = {}
    while source.tell() < file_size:
        header_length = header_sizes(source)
        length, delimiter, name_units = struct.unpack("<QBI", read_exact(source, 13))
        if (delimiter != 0x2A or name_units > MAX_BLOCK_ID_UNITS
                or header_length != name_units * 2 + 14):
            raise LifError("Invalid LIF memory-block header")
        name = read_exact(source, name_units * 2).decode("utf-16-le")
        offset = source.tell()
        if offset + length > file_size:
            raise LifError(f"Memory block {name!r} extends beyond the end of the file")
        if length:
            if not name or name in blocks:
                raise LifError(f"Missing or duplicate non-empty memory-block ID: {name!r}")
            blocks[name] = MemoryBlock(offset, length)
        source.seek(length, os.SEEK_CUR)
    return xml_raw, root, blocks


def list_images(root):
    images = []
    todo = [(node, ()) for node in reversed(root.findall("Element"))]
    while todo:
        node, path = todo.pop()
        path = (*path, node.get("Name", ""))
        image = node.find("Data/Image")
        flim = node.find(FLIM_PATH)
        if image is not None or (flim is not None and flim.get("IsImage") == "true"):
            dimensions = [] if image is None else image.findall(
                "ImageDescription/Dimensions/DimensionDescription"
            )
            channels = [] if image is None else image.findall(
                "ImageDescription/Channels/ChannelDescription"
            )
            memory = node.find("Memory")
            images.append({
                "index": len(images),
                "element_path": list(path),
                "kind": "image" if image is not None else "flim",
                "dimensions": [dict(dim.attrib) for dim in dimensions],
                "channels": [dict(channel.attrib) for channel in channels],
                "memory": {} if memory is None else dict(memory.attrib),
            })
        todo.extend((child, path) for child in reversed(node.findall("Children/Element")))
    return images


def integer(element, field, default=None):
    raw = element.get(field, default)
    try:
        result = int(raw)
    except (TypeError, ValueError) as error:
        raise LifError(f"Missing or invalid {field}: {raw!r}") from error
    if result < 0:
        raise LifError(f"Negative {field}: {raw!r}")
    return result


def require_zero_bit_increment(record):
    if integer(record, "BitInc", "0"):
        raise LifError("Bit-packed samples or axes are unsupported")


def plane_layout(image, blocks, selection):
    if image["kind"] != "image":
        raise LifError("Raw FLIM/TCSPC extraction is unsupported")
    dimensions = {}
    for dimension in image["dimensions"]:
        axis = AXIS_NAMES.get(integer(dimension, "DimID"))
        if axis is None or axis in dimensions:
            raise LifError("Unsupported or duplicate dimension; use a more complete reader")
        require_zero_bit_increment(dimension)
        count = integer(dimension, "NumberOfElements")
        if not count:
            raise LifError("Dimension has zero elements")
        dimensions[axis] = (count, integer(dimension, "BytesInc"))
    if "x" not in dimensions or "y" not in dimensions:
        raise LifError("Image does not have both X and Y dimensions")

    channels = image["channels"]
    if not 0 <= selection.channel < len(channels):
        raise LifError(f"Choose a channel index from 0 to {len(channels) - 1}")
    resolutions = set()
    channel_starts = []
    for channel in channels:
        require_zero_bit_increment(channel)
        if integer(channel, "DataType") != 0:
            raise LifError("Only unsigned integer channels are supported")
        resolutions.add(integer(channel, "Resolution"))
        channel_starts.append(integer(channel, "BytesInc"))
    if len(resolutions) != 1 or not resolutions <= {8, 12, 16}:
        raise LifError("Only equal-depth 8-, 12- and 16-bit channels are supported")
    sample_bytes = 1 if resolutions == {8} else 2

    # Prove that this is one of the regular dense layouts before interpreting pixels.
    # Sorting by stride supports both planar and pixel-interleaved channels and
    # does not assume a particular nesting order for Z, T and wavelength.
    steps = [(stride, count) for count, stride in dimensions.values() if count > 1]
    ordered_starts = sorted(channel_starts)
    if len(channels) > 1:
        channel_stride = ordered_starts[1] - ordered_starts[0]
        if channel_stride <= 0 or ordered_starts != [
            i * channel_stride for i in range(len(channels))
        ]:
            raise LifError("Channel start offsets are not a regular sequence")
        steps.append((channel_stride, len(channels)))
    elif ordered_starts != [0]:
        raise LifError("The sole channel does not start at byte zero")

    expected = sample_bytes
    for stride, count in sorted(steps):
        if stride != expected:
            raise LifError("Padded, overlapping, packed or sparse sample layouts are unsupported")
        expected *= count
    mem_id = image["memory"].get("MemoryBlockID")
    if mem_id not in blocks:
        raise LifError(f"Image block {mem_id!r} is absent")
    block = blocks[mem_id]
    if expected != block.length or integer(image["memory"], "Size") != block.length:
        raise LifError("Image geometry, XML memory size and payload length disagree")

    offset = block.offset + channel_starts[selection.channel]
    indices = {"z": selection.z, "t": selection.time,
               "lambda": selection.wavelength, "tile": selection.tile}
    for axis, index in indices.items():
        count, stride = dimensions.get(axis, (1, 0))
        if not 0 <= index < count:
            raise LifError(f"Choose an index from 0 to {count - 1} for {axis}")
        offset += index * stride

    width, pixel_stride = dimensions["x"]
    height, row_stride = dimensions["y"]
    row_bytes = (width - 1) * pixel_stride + sample_bytes
    if row_bytes > MAX_READ_ROW_BYTES:
        raise LifError("Reading one X row would exceed the reader memory limit")
    return Plane(offset, width, height, sample_bytes, pixel_stride, row_stride)


def write_npy(source, target, plane):
    dtype = "|u1" if plane.sample_bytes == 1 else "<u2"
    header = (
        f"{{'descr': {dtype!r}, 'fortran_order': False, "
        f"'shape': ({plane.height}, {plane.width}), }}"
    ).encode("ascii")
    prefix = b"\x93NUMPY\x01\x00"
    padding = (-(len(prefix) + 2 + len(header) + 1)) % 64
    header += b" " * padding + b"\n"
    target.write(prefix + struct.pack("<H", len(header)) + header)

    row_bytes = (plane.width - 1) * plane.pixel_stride + plane.sample_bytes
    for y in range(plane.height):
        source.seek(plane.block_offset + y * plane.row_stride)
        row = read_exact(source, row_bytes)
        if plane.width == 1 or plane.pixel_stride == plane.sample_bytes:
            target.write(row)
        else:
            samples = bytearray(plane.width * plane.sample_bytes)
            for component in range(plane.sample_bytes):
                samples[component::plane.sample_bytes] = row[component::plane.pixel_stride]
            target.write(samples)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    inspect = subparsers.add_parser("inspect", help="List LIF images, axes and channels as JSON")
    inspect.add_argument("source", type=Path)
    inspect.add_argument("--xml-out", type=Path, help="Save the original UTF-16LE metadata bytes")
    extract = subparsers.add_parser("plane", help="Save one XY plane as an unscaled .npy array")
    extract.add_argument("source", type=Path)
    extract.add_argument("--out", type=Path, required=True)
    for option in ("image", "channel", "z", "time", "wavelength", "tile"):
        extract.add_argument("--" + option, default=0, type=int, help="Zero-based index")

    args = parser.parse_args()
    try:
        with args.source.open("rb") as source:
            xml_raw, root, blocks = index_lif(source)
            images = list_images(root)
            if args.command == "inspect":
                if args.xml_out:
                    with args.xml_out.open("xb") as target:
                        target.write(xml_raw)
                print(json.dumps({"version": 2, "images": images}, indent=2))
            else:
                if not 0 <= args.image < len(images):
                    raise LifError(f"Choose an image index from 0 to {len(images) - 1}")
                if args.out.suffix.lower() != ".npy":
                    raise LifError("Use a .npy extension for the plane output")
                plane = plane_layout(images[args.image], blocks, args)
                target = args.out.open("xb")
                try:
                    with target:
                        write_npy(source, target, plane)
                except (OSError, LifError):
                    args.out.unlink(missing_ok=True)
                    raise
    except (OSError, LifError, UnicodeError, ET.ParseError) as error:
        print(f"LIF: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
