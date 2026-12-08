# SPDX-License-Identifier: MIT
"""Inspect and extract WITec Project (.wip) and WITec Data (.wid) files.

Supported containers: ``WIT_PR06`` and ``WIT_PRCT`` projects and ``WIT_DATA``
data files, read as a generic tree of tagged values. Extracted objects:
``TDGraph`` (single spectra, lines and maps; float32 or uint16 values),
``TDBitmap`` (video images, 32-bit words) and ``TDText`` (RTF streams). The
spectral axis is exported as the raw CCD pixel index plus wavelengths and
Raman shifts computed from the stored calibration. The spectrograph
(Czerny-Turner, type 1) model was checked against a WITec Project FIVE 5.1
text export (1600 pixels, max |error| < 1e-9 cm-1); free-polynomial (type 2)
axes are still exported as clearly marked UNVERIFIED columns.

Format knowledge comes only from the bytes of the local samples (own reverse
engineering, 2026-11-27); no third-party reader code or vendor document was
used. Author: Ada for A. Gomez Sanchez, 2026. Licence: MIT.
"""

import argparse
import csv
import hashlib
import json
import math
import os
import shutil
import struct
import sys
from array import array
from dataclasses import dataclass, field
from pathlib import Path

MAGICS = {
    b"WIT_PR06": ("WITec Project", "WIT_PR06"),
    b"WIT_PRCT": ("WITec Project", "WIT_PRCT"),
    b"WIT_DATA": ("WITec Data", "WIT_DATA"),
}
MAGIC_SIZE = 8
TAG_TAIL = struct.Struct("<Iqq")  # type code, data start, data end
# Tag type code -> (struct code, item size, name); 0 is a list of tags, 9 strings.
SCALAR_TYPES = {
    2: ("d", 8, "float64"),
    3: ("f", 4, "float32"),
    5: ("i", 4, "int32"),
    6: ("H", 2, "uint16"),
    7: ("B", 1, "uint8"),
    8: ("?", 1, "bool"),
}
LIST_TYPE = 0
STRING_TYPE = 9
# GraphData/BitmapData DataType code -> (array code, item size, name).
GRAPH_DATA_TYPES = {6: ("H", 2, "uint16"), 9: ("f", 4, "float32")}
BITMAP_DATA_TYPES = {2: ("I", 4, "uint32 packed colour word")}
SPECTROGRAPH, FREE_POLYNOMIAL = 1, 2
TEXT_ENCODING = "cp1252"
DEFAULT_MAX_BYTES = 512 * 1024 * 1024
DEFAULT_CSV_VALUE_LIMIT = 5_000_000
MAX_NAME_LENGTH = 4096
MAX_DEPTH = 64
MAX_TAGS = 2_000_000
COPY_CHUNK = 16 * 1024 * 1024
READER_NAME = "extract_witec.py"
UNVERIFIED = ("Computed by this reader from the stored calibration with its own model; "
              "not checked against any WITec export. Use the pixel index as the reference.")
VERIFIED = ("Spectrograph (type 1) model checked against a WITec Project FIVE 5.1 text export "
            "of the same spectrum (1600 pixels, max |error| < 1e-9 cm-1).")
VERIFIED_COLUMNS = ("pixel_index", "wavelength_nm", "raman_shift_cm-1")
UNVERIFIED_COLUMNS = ("pixel_index", "wavelength_nm_UNVERIFIED", "raman_shift_cm-1_UNVERIFIED")


class WitecError(ValueError):
    """Malformed data or an unsupported WITec variant."""


@dataclass
class Tag:
    """One node of the WITec tag tree (values stay on disk until read)."""

    name: str
    type_code: int
    start: int
    end: int
    header_offset: int
    children: list = field(default_factory=list)

    @property
    def size(self):
        return self.end - self.start

    def child(self, name, required=True):
        """Return the only direct child called `name` (None if absent and not required)."""
        matches = [tag for tag in self.children if tag.name == name]
        if len(matches) > 1:
            raise WitecError(f"Tag {self.name!r} has {len(matches)} children named {name!r}.")
        if not matches:
            if required:
                raise WitecError(f"Tag {self.name!r} lacks the required child {name!r}.")
            return None
        return matches[0]


def exact_read(source, length):
    data = source.read(length)
    if len(data) != length:
        raise WitecError(f"Unexpected end of input at byte {source.tell()}.")
    return data


def parse_tag_header(raw, offset=0):
    """Decode one tag header from bytes.

    Parameters
    ----------
    raw : bytes
        Buffer holding the header (name length, name, type, start, end).
    offset : int, default 0
        Position of the header inside `raw`.

    Returns
    -------
    tuple of (str, int, int, int, int)
        Name, type code, data start, data end (absolute file offsets) and the
        offset just after the header.

    Raises
    ------
    WitecError
        If the buffer is too short or the name length is out of range.

    Examples
    --------
    >>> header = struct.pack("<I", 7) + b"Version" + struct.pack("<Iqq", 5, 39, 43)
    >>> parse_tag_header(header)
    ('Version', 5, 39, 43, 31)
    """
    if offset + 4 > len(raw):
        raise WitecError("Truncated tag header.")
    name_length, = struct.unpack_from("<I", raw, offset)
    if name_length > MAX_NAME_LENGTH:
        raise WitecError(f"Tag name length {name_length} at byte {offset} is out of range.")
    tail = offset + 4 + name_length
    if tail + TAG_TAIL.size > len(raw):
        raise WitecError("Truncated tag header.")
    name = raw[offset + 4:tail].decode(TEXT_ENCODING, errors="replace")
    type_code, start, end = TAG_TAIL.unpack_from(raw, tail)
    return name, type_code, start, end, tail + TAG_TAIL.size


def read_tag(source, offset, limit):
    source.seek(offset)
    head = source.read(4)
    if len(head) != 4:
        raise WitecError(f"Unexpected end of input at byte {offset}.")
    name_length, = struct.unpack("<I", head)
    if name_length > MAX_NAME_LENGTH or offset + 4 + name_length + TAG_TAIL.size > limit:
        raise WitecError(f"Invalid tag header at byte {offset}.")
    raw = head + exact_read(source, name_length + TAG_TAIL.size)
    name, type_code, start, end, header_end = parse_tag_header(raw)
    header_end += offset
    # Every sample stores the value immediately after its header and inside its parent.
    if start != header_end or not start <= end <= limit:
        raise WitecError(f"Tag {name!r} at byte {offset} has an invalid extent [{start}, {end}).")
    return Tag(name, type_code, start, end, offset)


def parse_tree(source, file_size):
    """Read and validate the whole tag tree; returns (magic, root tag, tag count)."""
    source.seek(0)
    magic = source.read(MAGIC_SIZE)
    if len(magic) < MAGIC_SIZE or magic not in MAGICS:
        if magic.startswith(b"WIT_"):
            raise WitecError(f"Unsupported WITec signature {magic!r}.")
        raise WitecError("Not a WITec file: expected WIT_PR06, WIT_PRCT or WIT_DATA signature.")
    root = read_tag(source, MAGIC_SIZE, file_size)
    if root.end != file_size:
        raise WitecError(f"Root tag ends at byte {root.end}, file has {file_size} bytes.")
    if root.type_code != LIST_TYPE or root.name != MAGICS[magic][0]:
        raise WitecError(f"Root tag {root.name!r} does not match signature {magic!r}.")
    count = 1
    stack = [(root, 1)]
    while stack:
        parent, depth = stack.pop()
        if depth > MAX_DEPTH:
            raise WitecError("Tag tree is deeper than the supported limit.")
        offset = parent.start
        while offset < parent.end:
            tag = read_tag(source, offset, parent.end)
            parent.children.append(tag)
            count += 1
            if count > MAX_TAGS:
                raise WitecError("Tag count exceeds the supported limit.")
            if tag.type_code == LIST_TYPE:
                stack.append((tag, depth + 1))
            elif tag.type_code in SCALAR_TYPES and tag.size % SCALAR_TYPES[tag.type_code][1]:
                raise WitecError(f"Tag {tag.name!r} size {tag.size} is not a multiple of its item size.")
            offset = tag.end
        if offset != parent.end:
            raise WitecError(f"Children of {parent.name!r} overrun its end.")
    return magic, root, count


def read_values(source, tag):
    """Return the decoded values of a non-list tag as a list."""
    source.seek(tag.start)
    raw = exact_read(source, tag.size)
    if tag.type_code in SCALAR_TYPES:
        code, item_size, _ = SCALAR_TYPES[tag.type_code]
        return list(struct.unpack(f"<{tag.size // item_size}{code}", raw))
    if tag.type_code == STRING_TYPE:
        values, offset = [], 0
        while offset < len(raw):
            if offset + 4 > len(raw):
                raise WitecError(f"Truncated string length in {tag.name!r}.")
            length, = struct.unpack_from("<I", raw, offset)
            if offset + 4 + length > len(raw):
                raise WitecError(f"String in {tag.name!r} overruns its tag.")
            values.append(raw[offset + 4:offset + 4 + length].decode(TEXT_ENCODING, errors="replace"))
            offset += 4 + length
        return values
    raise WitecError(f"Tag {tag.name!r} has unsupported type code {tag.type_code}.")


def scalar(source, parent, name, required=True):
    tag = parent.child(name, required)
    if tag is None:
        return None
    values = read_values(source, tag)
    if len(values) != 1:
        raise WitecError(f"Expected one value in {name!r}, found {len(values)}.")
    return values[0]


def json_number(value):
    return value if not isinstance(value, float) or math.isfinite(value) else repr(value)


def spectrograph_wavelength(pixel, n_c, lambda_c, gamma, delta, order, groove_nm, pixel_mm, focal_mm):
    """Wavelength of a CCD pixel from a Czerny-Turner model (type 1 calibration).

    ``order * lambda = groove_nm * (sin(alpha) + sin(beta))`` with a fixed
    deviation angle `gamma` between incident and diffracted beams, the grating
    angle set so that pixel `n_c` sees `lambda_c` (``alpha = theta - gamma/2``,
    ``beta_c = theta + gamma/2``), and a detector tilted by `delta`. Checked
    against a WITec Project FIVE 5.1 text export of the same spectrum: max
    |error| below 1e-9 cm-1 over 1600 pixels (Raman shift).

    Parameters
    ----------
    pixel : float
        Zero-based CCD pixel index.
    n_c, lambda_c : float
        Centre pixel and its wavelength in nm.
    gamma, delta : float
        Deviation angle and detector tilt in rad.
    order, groove_nm, pixel_mm, focal_mm : float
        Diffraction order, groove spacing (nm), pixel width (mm), focal length (mm).

    Returns
    -------
    float
        Wavelength in nm.

    Examples
    --------
    >>> round(spectrograph_wavelength(800, 800, 600.0, 0.43, 0.0, 1, 1666.67, 0.016, 300.0), 6)
    600.0
    """
    half_gamma = gamma / 2
    theta = math.asin(order * lambda_c / (2 * groove_nm * math.cos(half_gamma)))
    alpha, beta_c = theta - half_gamma, theta + half_gamma
    offset_mm = (pixel - n_c) * pixel_mm
    eta = math.atan2(offset_mm * math.cos(delta), focal_mm + offset_mm * math.sin(delta))
    return groove_nm / order * (math.sin(alpha) + math.sin(beta_c + eta))


def polynomial_wavelength(pixel, coefficients):
    """Evaluate a free polynomial calibration (type 2): sum(c_k * pixel**k), in nm.

    Examples
    --------
    >>> polynomial_wavelength(2, [500.0, 0.5, 0.25])
    502.0
    """
    return sum(coefficient * pixel ** power for power, coefficient in enumerate(coefficients))


class WitecReader:
    """Parse a WITec file and describe its data objects.

    Parameters
    ----------
    path : str or Path
        A .wip or .wid file.
    max_bytes : int, default 512 MiB
        Files above this size are refused. Values are never loaded whole:
        the tree is read by seeking and data are streamed on export.

    Raises
    ------
    WitecError
        On a wrong signature, a truncated or inconsistent tree, or an
        unsupported object layout.
    """

    def __init__(self, path, max_bytes=DEFAULT_MAX_BYTES):
        self.path = Path(path)
        self.file_size = self.path.stat().st_size
        if self.file_size > max_bytes:
            raise WitecError(f"File has {self.file_size} bytes, above the {max_bytes}-byte limit "
                             "(raise it with --max-bytes).")
        self.warnings = []
        with self.path.open("rb") as source:
            self.magic, self.root, self.tag_count = parse_tree(source, self.file_size)
            self.objects = self._read_objects(source)
        self.metadata = self._describe()

    # -- tree level -------------------------------------------------------
    def _read_objects(self, source):
        data = self.root.child("Data")
        names = {}
        bodies = {}
        for tag in data.children:
            kind, _, index = tag.name.rpartition(" ")
            if kind in ("DataClassName", "Data") and index.isdigit():
                target = names if kind == "DataClassName" else bodies
                if int(index) in target:
                    raise WitecError(f"Duplicate {tag.name!r}.")
                target[int(index)] = tag
            elif tag.name != "NumberOfData":
                self.warnings.append(f"Unrecognised tag {tag.name!r} under Data was skipped.")
        declared = scalar(source, data, "NumberOfData")
        if set(names) != set(bodies) or sorted(names) != list(range(len(names))) or declared != len(names):
            raise WitecError("DataClassName/Data entries are not a complete 0..NumberOfData-1 sequence.")
        objects = []
        for index in range(declared):
            class_name = read_values(source, names[index])
            if len(class_name) != 1:
                raise WitecError(f"DataClassName {index} must hold one string.")
            body = bodies[index]
            tdata = body.child("TData")
            objects.append({
                "index": index,
                "class": class_name[0],
                "id": scalar(source, tdata, "ID"),
                "caption": scalar(source, tdata, "Caption"),
                "tag": body,
            })
        ids = [item["id"] for item in objects]
        if len(set(ids)) != len(ids):
            raise WitecError("Data object IDs are not unique.")
        self._by_id = {item["id"]: item for item in objects}
        with_classes = []
        for item in objects:
            item["class_tag"] = item["tag"].child(item["class"], required=False)
            reader = {
                "TDGraph": self._graph,
                "TDBitmap": self._bitmap,
                "TDText": self._text,
            }.get(item["class"])
            item["exportable"] = False
            if reader is not None:
                if item["class_tag"] is None and item["class"] != "TDText":
                    raise WitecError(f"Object {item['index']} lacks its {item['class']} tag.")
                reader(source, item)
                item["exportable"] = True
            with_classes.append(item)
        for item in with_classes:
            if item["class"] == "TDGraph":
                self._resolve_graph_links(source, item)
        return with_classes

    def _linked(self, item_id, expected_class):
        if item_id == 0:
            return None
        target = self._by_id.get(item_id)
        if target is None:
            raise WitecError(f"Reference to missing data ID {item_id}.")
        if target["class"] != expected_class:
            raise WitecError(f"Data ID {item_id} is {target['class']}, expected {expected_class}.")
        return target

    # -- object readers ---------------------------------------------------
    @staticmethod
    def _array_block(source, parent, name, types, expected_ranges):
        block = parent.child(name)
        dimension = scalar(source, block, "Dimension")
        data_type = scalar(source, block, "DataType")
        ranges = read_values(source, block.child("Ranges"))
        data = block.child("Data")
        if data.type_code != 7:
            raise WitecError(f"{name} data is not stored as raw bytes.")
        if dimension != 2 or ranges != expected_ranges:
            raise WitecError(f"Unsupported {name} layout: Dimension {dimension}, Ranges {ranges}, "
                             f"expected 2 and {expected_ranges}.")
        if data_type not in types:
            raise WitecError(f"Unsupported {name} DataType {data_type}.")
        code, item_size, type_name = types[data_type]
        count = ranges[0] * ranges[1]
        if data.size != count * item_size:
            raise WitecError(f"{name} holds {data.size} bytes, expected {count} x {item_size}.")
        return {"offset": data.start, "bytes": data.size, "code": code, "item_size": item_size,
                "dtype": type_name, "data_type_code": data_type, "ranges": ranges}

    def _graph(self, source, item):
        tag = item["class_tag"]
        size_x, size_y, points = (scalar(source, tag, key) for key in ("SizeX", "SizeY", "SizeGraph"))
        if min(size_x, size_y, points) < 1:
            raise WitecError(f"TDGraph {item['index']} has empty dimensions.")
        item["size_x"], item["size_y"], item["points"] = size_x, size_y, points
        # Ranges is the C-order shape: x slowest, then y, then the spectral pixel.
        item["values"] = self._array_block(source, tag, "GraphData", GRAPH_DATA_TYPES,
                                           [size_x, size_y * points])
        links = {}
        for key in ("SpaceTransformationID", "SecondaryTransformationID", "XTransformationID",
                    "XInterpretationID", "ZInterpretationID"):
            links[key] = scalar(source, tag, key, required=False)
        item["links"] = links
        item["data_field_inverted"] = scalar(source, tag, "DataFieldInverted", required=False)
        for key in ("LineValid", "LineChanged"):
            flags = tag.child(key, required=False)
            values = read_values(source, flags) if flags is not None else None
            if values is not None and len(values) != size_y:
                raise WitecError(f"{key} has {len(values)} entries for {size_y} lines.")
            item[key] = values

    def _bitmap(self, source, item):
        tag = item["class_tag"]
        size_x, size_y = scalar(source, tag, "SizeX"), scalar(source, tag, "SizeY")
        if min(size_x, size_y) < 1:
            raise WitecError(f"TDBitmap {item['index']} has empty dimensions.")
        item["size_x"], item["size_y"] = size_x, size_y
        # Unlike graphs, bitmaps store Ranges as (rows = SizeY, columns = SizeX).
        item["values"] = self._array_block(source, tag, "BitmapData", BITMAP_DATA_TYPES, [size_y, size_x])
        item["links"] = {"SpaceTransformationID": scalar(source, tag, "SpaceTransformationID", False)}

    def _text(self, source, item):
        stream = item["tag"].child("TDStream")
        size = scalar(source, stream, "StreamSize")
        data = stream.child("StreamData")
        if data.type_code != 7 or data.size != size:
            raise WitecError(f"TDText {item['index']}: StreamSize {size} disagrees with {data.size} bytes.")
        item["values"] = {"offset": data.start, "bytes": data.size}

    def _resolve_graph_links(self, source, item):
        links = item["links"]
        axis = {"pixel_unit": "CCD pixel index (zero based)", "calibration": None, "unverified": UNVERIFIED}
        x_transform = self._linked(links.get("XTransformationID") or 0, "TDSpectralTransformation")
        x_interp = self._linked(links.get("XInterpretationID") or 0, "TDSpectralInterpretation")
        z_interp = self._linked(links.get("ZInterpretationID") or 0, "TDZInterpretation")
        space = self._linked(links.get("SpaceTransformationID") or 0, "TDSpaceTransformation")
        if x_transform is not None:
            axis["calibration"] = self._spectral_calibration(source, x_transform)
            if axis["calibration"]["model"] and axis["calibration"]["type_code"] == SPECTROGRAPH:
                del axis["unverified"]
                axis["verified"] = VERIFIED
        else:
            self.warnings.append(f"TDGraph {item['index']} has no spectral transformation; only pixel index.")
        if x_interp is not None:
            spectral = x_interp["class_tag"]
            axis["excitation_wavelength_nm"] = json_number(scalar(source, spectral, "ExcitationWaveLength"))
            axis["display_unit_index"] = scalar(source, x_interp["tag"].child("TDInterpretation"), "UnitIndex")
            axis["interpretation_caption"] = x_interp["caption"]
        item["axis"] = axis
        item["intensity_unit"] = None
        if z_interp is not None:
            item["intensity_unit"] = scalar(source, z_interp["class_tag"], "UnitName")
        item["space_transformation"] = self._space(source, space) if space else None

    def _spectral_calibration(self, source, target):
        tag = target["class_tag"]
        base = target["tag"].child("TDTransformation")
        kind = scalar(source, tag, "SpectralTransformationType")
        params = {}
        for child in tag.children:
            if child.type_code != LIST_TYPE and child.name not in ("Version",):
                values = [json_number(value) for value in read_values(source, child)]
                params[child.name] = values[0] if len(values) == 1 and child.name != "FreePolynom" else values
        calibration = {
            "data_id": target["id"],
            "caption": target["caption"],
            "type_code": kind,
            "standard_unit": scalar(source, base, "StandardUnit"),
            "is_calibrated": scalar(source, base, "IsCalibrated"),
            "parameters": params,
        }
        if kind == SPECTROGRAPH:
            calibration["model"] = "spectrograph (Czerny-Turner; checked against a WITec text export)"
            if any(value != 0 for value in params.get("Polynom", [])):
                calibration["model"] = None
                self.warnings.append(f"Calibration {target['id']} has a nonzero Polynom; converted axis omitted.")
        elif kind == FREE_POLYNOMIAL:
            calibration["model"] = "free polynomial in pixel index"
            coefficients = params.get("FreePolynom", [])
            if len(coefficients) != params.get("FreePolynomOrder", -2) + 1:
                calibration["model"] = None
                self.warnings.append(f"Calibration {target['id']}: polynomial order and coefficients disagree.")
        else:
            calibration["model"] = None
            self.warnings.append(f"Calibration {target['id']} has unknown type {kind}; converted axis omitted.")
        return calibration

    @staticmethod
    def _space(source, target):
        viewport = target["class_tag"].child("ViewPort3D")
        result = {"data_id": target["id"], "caption": target["caption"],
                  "unit": scalar(source, target["tag"].child("TDTransformation"), "StandardUnit")}
        for name in ("ModelOrigin", "WorldOrigin", "Scale", "Rotation"):
            result[name] = [json_number(value) for value in read_values(source, viewport.child(name))]
        return result

    # -- axis and description ---------------------------------------------
    @staticmethod
    def axis_columns(item):
        """CSV header for the axis: _UNVERIFIED unless the spectrograph model applies."""
        return UNVERIFIED_COLUMNS if "unverified" in item["axis"] else VERIFIED_COLUMNS

    def axis_rows(self, item):
        """Return [(pixel, wavelength_nm or None, shift_cm-1 or None)] for a graph."""
        calibration = item["axis"]["calibration"]
        excitation = item["axis"].get("excitation_wavelength_nm")
        rows = []
        for pixel in range(item["points"]):
            wavelength = None
            if calibration and calibration["model"]:
                p = calibration["parameters"]
                if calibration["type_code"] == SPECTROGRAPH:
                    wavelength = spectrograph_wavelength(pixel, p["nC"], p["LambdaC"], p["Gamma"], p["Delta"],
                                                         p["m"], p["d"], p["x"], p["f"])
                else:
                    wavelength = polynomial_wavelength(pixel, p["FreePolynom"])
            shift = None
            if wavelength and isinstance(excitation, float) and excitation > 0:
                shift = 1e7 / excitation - 1e7 / wavelength
            rows.append((pixel, wavelength, shift))
        return rows

    def _describe(self):
        family, variant = MAGICS[self.magic]
        system = self.root.child("SystemInformation", required=False)
        versions = []
        if system is not None:
            applications = system.child("ApplicationVersions", required=False)
            versions = [tag.name for tag in applications.children] if applications else []
        described = []
        for item in self.objects:
            entry = {key: item[key] for key in ("index", "class", "id", "caption", "exportable")}
            for key in ("size_x", "size_y", "points", "links", "data_field_inverted", "axis",
                        "intensity_unit", "space_transformation"):
                if key in item:
                    entry[key] = item[key]
            if "values" in item:
                entry["storage"] = {k: v for k, v in item["values"].items() if k != "code"}
            for key in ("LineValid", "LineChanged"):
                if item.get(key) is not None:
                    entry[key] = item[key]
            if item["class"] == "TDGraph":
                entry["layout"] = ("C order [x][y][pixel] (x = SizeX = Ranges[0], slowest): "
                                   "value index = pixel + points*(y + size_y*x)")
                if item["LineValid"] and not all(item["LineValid"]):
                    self.warnings.append(f"TDGraph {item['index']} has lines flagged invalid (LineValid, "
                                         "recorded raw; its mapping to x or y index is unverified).")
                if item["size_x"] * item["size_y"] > 1:
                    inverted = item["data_field_inverted"]
                    state = "absent" if inverted is None else f"={inverted}, recorded, not applied"
                    self.warnings.append(f"TDGraph {item['index']}: DataFieldInverted {state}; "
                                         "spatial coordinates are not computed (indices only).")
                if item["values"]["dtype"] == "uint16":
                    self.warnings.append(f"TDGraph {item['index']}: DataType 6 read as unsigned 16-bit "
                                         "(signedness inferred from samples, not documented).")
            described.append(entry)
        classes = sorted({item["class"] for item in self.objects})
        return {
            "reader": READER_NAME,
            "source_file": self.path.name,
            "source_bytes": self.file_size,
            "source_sha256": None,
            "format": family,
            "variant": variant,
            "application_versions": versions,
            "tag_count": self.tag_count,
            "object_classes": classes,
            "skipped_classes": sorted({item["class"] for item in self.objects if not item["exportable"]}),
            "objects": described,
            "warnings": self.warnings,
            "notes": ["Raw values, original order; no sorting, interpolation or orientation changes.",
                      ("Spectrograph (type 1) wavelength and Raman shift columns were checked against a "
                       "WITec text export; columns marked _UNVERIFIED (other calibrations) were not.")],
        }


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as source:
        for chunk in iter(lambda: source.read(COPY_CHUNK), b""):
            digest.update(chunk)
    return digest.hexdigest()


def safe_name(text, limit=60):
    cleaned = "".join(char if char.isalnum() or char in "-_." else "_" for char in text or "")
    return cleaned.strip("._")[:limit] or "untitled"


def float_text(value, dtype):
    if value is None:
        return ""
    if dtype == "float32":
        return format(value, ".9g")  # round-trips every float32 exactly
    return repr(value) if isinstance(value, float) else str(value)


def read_array(source, offset, count, code):
    values = array(code)
    source.seek(offset)
    values.frombytes(exact_read(source, count * values.itemsize))
    if sys.byteorder != "little":
        values.byteswap()
    return values


def export_graph(reader, item, folder, source, csv_value_limit):
    files = []
    storage = item["values"]
    points, size_x, size_y = item["points"], item["size_x"], item["size_y"]
    unit = item["intensity_unit"] or "unknown unit"
    axis = reader.axis_rows(item)
    axis_path = folder / "axis.csv"
    with axis_path.open("x", encoding="utf-8", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(reader.axis_columns(item))
        writer.writerows((p, float_text(w, "float64"), float_text(s, "float64")) for p, w, s in axis)
    files.append(axis_path.name)
    spectra = size_x * size_y
    if spectra == 1:
        path = folder / "spectrum.csv"
        values = read_array(source, storage["offset"], points, storage["code"])
        with path.open("x", encoding="utf-8", newline="") as output:
            writer = csv.writer(output)
            writer.writerow((*reader.axis_columns(item), f"intensity ({unit})"))
            for (pixel, wavelength, shift), value in zip(axis, values, strict=True):
                writer.writerow((pixel, float_text(wavelength, "float64"), float_text(shift, "float64"),
                                 float_text(value, storage["dtype"])))
        files.append(path.name)
    elif spectra * points <= csv_value_limit:
        path = folder / "spectra.csv"
        # LineValid/LineChanged stay in metadata only: which spatial index they
        # follow is not settled by the samples (see the report).
        with path.open("x", encoding="utf-8", newline="") as output:
            writer = csv.writer(output)
            writer.writerow(("x_index", "y_index", *[f"p{pixel}" for pixel in range(points)]))
            for spectrum in range(spectra):
                x_index, y_index = divmod(spectrum, size_y)
                values = read_array(source, storage["offset"] + spectrum * points * storage["item_size"],
                                    points, storage["code"])
                writer.writerow((x_index, y_index, *(float_text(v, storage["dtype"]) for v in values)))
        files.append(path.name)
    else:
        path = folder / "graph_data.bin"
        with path.open("xb") as output:
            source.seek(storage["offset"])
            remaining = storage["bytes"]
            while remaining:
                chunk = exact_read(source, min(COPY_CHUNK, remaining))
                output.write(chunk)
                remaining -= len(chunk)
        files.append(path.name)
        layout = {
            "file": path.name,
            "dtype": storage["dtype"],
            "byte_order": "little endian",
            "shape_c_order": [size_x, size_y, points],
            "index": "value index = pixel + points*(y + size_y*x)",
            "intensity_unit": unit,
            "note": "Exact copy of the GraphData bytes (too large for CSV with the current --csv-limit).",
        }
        layout_path = folder / "graph_layout.json"
        layout_path.write_text(json.dumps(layout, indent=2) + "\n", encoding="utf-8")
        files.append(layout_path.name)
    return files


def export_bitmap(item, folder, source):
    storage = item["values"]
    path = folder / "bitmap_words.csv"
    with path.open("x", encoding="utf-8", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(("row_index", *[f"c{column}" for column in range(item["size_x"])]))
        for row in range(item["size_y"]):
            words = read_array(source, storage["offset"] + row * item["size_x"] * 4, item["size_x"], "I")
            writer.writerow((row, *words))
    return [path.name]


def export_text(item, folder, source):
    storage = item["values"]
    source.seek(storage["offset"])
    path = folder / "text.rtf"
    with path.open("xb") as output:
        output.write(exact_read(source, storage["bytes"]))
    return [path.name]


def prepare_destination(destination, force):
    if destination.exists():
        if not force:
            raise WitecError(f"Output {destination} already exists (use --force to replace it).")
        marker = destination / "metadata.json"
        is_ours = False
        if destination.is_dir() and marker.is_file():
            try:
                is_ours = json.loads(marker.read_text(encoding="utf-8")).get("reader") == READER_NAME
            except (OSError, json.JSONDecodeError):
                is_ours = False
        if not destination.is_dir() or not (is_ours or not any(destination.iterdir())):
            raise WitecError(f"Refusing to replace {destination}: not an empty folder or an earlier "
                             f"{READER_NAME} output.")
    staging = destination.with_name(f"{destination.name}.partial-{os.getpid()}")
    if staging.exists():
        raise WitecError(f"Staging folder {staging} already exists.")
    staging.mkdir(parents=False)
    return staging


def export_all(reader, destination, force=False, csv_value_limit=DEFAULT_CSV_VALUE_LIMIT):
    """Write every exportable object to `destination` and return the metadata dict.

    Parameters
    ----------
    reader : WitecReader
        Parsed file.
    destination : Path
        New folder (an existing one is replaced only with `force` and only if
        it is empty or an earlier output of this reader).
    force : bool, default False
        Allow replacing an earlier output.
    csv_value_limit : int, default 5,000,000
        Graphs with more values are written as an exact binary copy plus a
        JSON layout instead of CSV.

    Returns
    -------
    dict
        The metadata written to metadata.json, with the source SHA-256.
    """
    destination = Path(destination)
    staging = prepare_destination(destination, force)
    try:
        metadata = dict(reader.metadata)
        metadata["source_sha256"] = sha256_file(reader.path)
        exported = []
        with reader.path.open("rb") as source:
            for item in reader.objects:
                if not item["exportable"]:
                    continue
                folder = staging / f"{item['index']:03d}_{item['class']}_{safe_name(item['caption'])}"
                folder.mkdir()
                if item["class"] == "TDGraph":
                    files = export_graph(reader, item, folder, source, csv_value_limit)
                elif item["class"] == "TDBitmap":
                    files = export_bitmap(item, folder, source)
                else:
                    files = export_text(item, folder, source)
                exported.append({"index": item["index"], "folder": folder.name, "files": files})
        metadata["exported"] = exported
        with (staging / "metadata.json").open("x", encoding="utf-8") as output:
            json.dump(metadata, output, indent=2, ensure_ascii=False, allow_nan=False)
            output.write("\n")
    except BaseException:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    if destination.exists():
        shutil.rmtree(destination)
    staging.rename(destination)
    return metadata


def tree_lines(tag, depth=0):
    """Yield an indented text line per tag (name, type code, data offset and size)."""
    yield f"{'  ' * depth}{tag.name} [type {tag.type_code}] @{tag.start} +{tag.size}"
    for child in tag.children:
        yield from tree_lines(child, depth + 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("input", type=Path)
    parser.add_argument("--output", type=Path, help="New folder for CSV data and metadata. Omit to inspect.")
    parser.add_argument("--force", action="store_true", help="Replace an earlier output of this reader.")
    parser.add_argument("--max-bytes", type=int, default=DEFAULT_MAX_BYTES,
                        help=f"Refuse larger inputs (default {DEFAULT_MAX_BYTES}).")
    parser.add_argument("--csv-limit", type=int, default=DEFAULT_CSV_VALUE_LIMIT,
                        help="Largest graph (values) written as CSV; bigger ones as exact binary.")
    parser.add_argument("--tree", action="store_true", help="Print the tag tree instead of metadata.")
    sys.stdout.reconfigure(encoding="utf-8")  # JSON on stdout is UTF-8, whatever the console
    args = parser.parse_args()
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")  # units such as "µm" on any console
    try:
        reader = WitecReader(args.input, max_bytes=args.max_bytes)
        if args.tree:
            print("\n".join(tree_lines(reader.root)))
        elif args.output is None:
            print(json.dumps(reader.metadata, indent=2, ensure_ascii=False, allow_nan=False))
        else:
            metadata = export_all(reader, args.output, args.force, args.csv_limit)
            print(f"Extracted {len(metadata['exported'])} objects to {args.output}")
            for warning in metadata["warnings"]:
                print(warning, file=sys.stderr)
    except (OSError, WitecError) as error:
        parser.exit(2, f"Cannot extract WITec file: {error}\n")


if __name__ == "__main__":
    main()
