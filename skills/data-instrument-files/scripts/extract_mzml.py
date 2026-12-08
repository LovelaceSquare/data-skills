# SPDX-License-Identifier: MIT
"""Extract numeric arrays and their metadata from plain or indexed PSI mzML 1.1."""
import argparse
import base64
import binascii
import gzip
import json
import math
import re
import struct
import sys
import xml.etree.ElementTree as ET
import zlib
from pathlib import Path

NS = "{http://psi.hupo.org/ms/mzml}"
NUMERIC = {
    "MS:1000521": "f", "MS:1000523": "d", "MS:1000519": "i", "MS:1000522": "q"
}
CORE_ROLES = {"MS:1000514": "mz", "MS:1000515": "intensity", "MS:1000595": "time"}
RAW, ZLIB = "MS:1000576", "MS:1000574"
NUMPRESS = {
    "MS:1002312", "MS:1002313", "MS:1002314", "MS:1002746", "MS:1002747", "MS:1002748"
}
RECORDS = {"spectrumList": "spectrum", "chromatogramList": "chromatogram"}
HEADERS = {
    "cvList", "fileDescription", "sampleList", "softwareList", "scanSettingsList",
    "instrumentConfigurationList", "dataProcessingList",
}


def tag(node):
    return node.tag.removeprefix(NS)


def count(node, key):
    try:
        result = int(node.attrib[key])
    except (KeyError, ValueError) as exc:
        raise ValueError(f"{tag(node)} requires a numeric {key}") from exc
    if result < 0:
        raise ValueError(f"{tag(node)} has negative {key}")
    return result


def params(node, groups):
    values = []
    for child in node:
        kind = tag(child)
        if kind in {"cvParam", "userParam"}:
            values.append({"kind": kind, **child.attrib})
        elif kind == "referenceableParamGroupRef":
            ref = child.get("ref")
            if ref not in groups:
                raise ValueError(f"unresolved parameter group {ref!r}")
            values.extend(groups[ref])
    return values


def metadata(node, groups):
    return {
        "tag": tag(node),
        "attributes": dict(node.attrib),
        "params": params(node, groups),
        "children": [
            metadata(child, groups)
            for child in node
            if tag(child) not in {
                "cvParam", "userParam", "referenceableParamGroupRef", "binaryDataArrayList"
            }
        ],
    }


def array_values(node, groups, length, max_points):
    array_params = params(node, groups)
    codes = {item.get("accession") for item in array_params}
    dtypes = codes.intersection(NUMERIC)
    compressions = codes.intersection({RAW, ZLIB, *NUMPRESS})
    if len(dtypes) != 1 or len(compressions) != 1:
        raise ValueError(f"unsupported or ambiguous array precision/compression ({sorted(codes - {None})})")
    compression = compressions.pop()
    if compression in NUMPRESS:
        raise ValueError("MS-Numpress is outside this reader; export without Numpress")
    roles = codes.intersection(CORE_ROLES)
    if len(roles) > 1:
        raise ValueError(f"ambiguous array role ({sorted(roles)})")
    role = CORE_ROLES[roles.pop()] if roles else "auxiliary"
    if role != "auxiliary" and "arrayLength" in node.attrib and count(node, "arrayLength") != length:
        raise ValueError(f"{role} array length differs from defaultArrayLength")
    if role == "auxiliary" and "arrayLength" in node.attrib:
        length = count(node, "arrayLength")
    if length > max_points:
        raise ValueError(f"array length {length} exceeds --max-points {max_points}")

    binary = node.findall(NS + "binary")
    if len(binary) != 1 or len(binary[0]):
        raise ValueError("binaryDataArray must have exactly one binary payload")
    payload = re.sub(r"[ \t\r\n]+", "", binary[0].text or "")
    if len(payload) != count(node, "encodedLength"):
        raise ValueError("encodedLength does not match base64 text length")
    packed = base64.b64decode(payload, validate=True)
    dtype = NUMERIC[dtypes.pop()]
    value_size = struct.calcsize("<" + dtype)
    expected = length * value_size
    if compression == ZLIB:
        decoder = zlib.decompressobj()
        packed = decoder.decompress(packed, expected + 1)
        if decoder.unused_data or decoder.unconsumed_tail or not decoder.eof:
            raise ValueError("invalid or oversized zlib stream")
    if len(packed) != expected:
        raise ValueError(f"decoded array has {len(packed)} bytes; expected {expected}")

    values = [values[0] for values in struct.iter_unpack("<" + dtype, packed)]
    if dtype in {"f", "d"} and any(not math.isfinite(value) for value in values):
        raise ValueError("non-finite float in array; JSONL requires finite numbers")
    return {"role": role, "attributes": dict(node.attrib), "params": array_params, "values": values}


def record(node, groups, max_points):
    kind = tag(node)
    length = count(node, "defaultArrayLength")
    arrays = node.find(NS + "binaryDataArrayList")
    if arrays is None and length == 0:
        decoded = []
    elif arrays is None:
        raise ValueError("missing binaryDataArrayList")
    else:
        entries = arrays.findall(NS + "binaryDataArray")
        if len(entries) != count(arrays, "count"):
            raise ValueError("binaryDataArrayList count does not match the records")
        decoded = [array_values(entry, groups, length, max_points) for entry in entries]
    axis = "mz" if kind == "spectrum" else "time"
    for role in (axis, "intensity"):
        found = sum(array["role"] == role for array in decoded)
        if found != 1 and (length != 0 or found > 1):
            raise ValueError(f"expected one {role} array, found {found}")
    return {"kind": kind, "metadata": metadata(node, groups), "arrays": decoded}


def read_mzml(handle, max_points):
    stack, groups, record_counts = [], {}, {}
    mzml_seen = False
    for event, node in ET.iterparse(handle, events=("start", "end")):
        name = tag(node)
        if event == "start":
            parent = stack[-1].tag if stack else None
            if not stack and node.tag not in {NS + "mzML", NS + "indexedmzML"}:
                raise ValueError("input is not a PSI mzML file")
            stack.append(node)
            if name == "mzML" and parent in {None, NS + "indexedmzML"}:
                if mzml_seen or not re.fullmatch(r"1\.1\.\d+", node.get("version", "")):
                    raise ValueError("expected a single mzML 1.1.x document")
                mzml_seen = True
                yield {"kind": "mzML", "attributes": dict(node.attrib)}
            elif name == "run" and parent == NS + "mzML":
                yield {"kind": "run", "attributes": dict(node.attrib)}
            elif name in RECORDS and parent == NS + "run":
                record_counts[node] = 0
                yield {"kind": name, "attributes": dict(node.attrib)}
            continue

        stack.pop()
        parent = stack[-1] if stack else None
        if parent is None:
            continue
        if name == "referenceableParamGroup" and tag(parent) == "referenceableParamGroupList":
            identifier = node.get("id")
            if not identifier or identifier in groups:
                raise ValueError(f"invalid or duplicate parameter group id {identifier!r}")
            groups[identifier] = params(node, groups)
            yield {"kind": name, "attributes": dict(node.attrib), "params": groups[identifier]}
            parent.remove(node)
        elif name in HEADERS and tag(parent) == "mzML":
            yield {"kind": name, "metadata": metadata(node, groups)}
            parent.remove(node)
        elif parent in record_counts and RECORDS[tag(parent)] == name:
            record_counts[parent] += 1
            try:
                yield record(node, groups, max_points)
            except (ValueError, binascii.Error, zlib.error) as exc:
                raise ValueError(f"{name} {node.get('id', '?')!r}: {exc}") from exc
            parent.remove(node)
        elif node in record_counts:
            if record_counts.pop(node) != count(node, "count"):
                raise ValueError(f"{name} count does not match the records")
            parent.remove(node)
    if not mzml_seen:
        raise ValueError("no mzML document inside the index wrapper")


def extract(source, target, max_points):
    if source.resolve() == target.resolve():
        raise ValueError("input and output must differ")
    with source.open("rb") as original:
        magic = original.read(2)
        original.seek(0)
        with gzip.GzipFile(fileobj=original) if magic == b"\x1f\x8b" else original as handle:
            # Exclusive creation keeps prior outputs intact; clean up incomplete output.
            destination = target.open("x", encoding="utf-8", newline="\n")
            try:
                with destination:
                    for item in read_mzml(handle, max_points):
                        destination.write(json.dumps(item, ensure_ascii=False, allow_nan=False) + "\n")
            except BaseException:
                target.unlink()
                raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="mzML or gzip-compressed mzML")
    parser.add_argument("target", type=Path, help="new JSON Lines file")
    parser.add_argument("--max-points", type=int, default=5_000_000, help="per-array point limit")
    options = parser.parse_args()
    if options.max_points < 1:
        parser.error("--max-points must be positive")
    try:
        extract(options.source, options.target, options.max_points)
    except (OSError, ValueError, ET.ParseError, EOFError, zlib.error) as exc:
        print(f"mzML: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
