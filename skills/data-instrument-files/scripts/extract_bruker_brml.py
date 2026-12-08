# SPDX-License-Identifier: MIT
"""Extract the measured scan from Bruker DIFFRAC.SUITE BRML files (ZIP of XML documents).

What is read
------------
``Experiment0/DataContainer.xml`` names the raw-data members (exactly one is supported).
In that ``RawData`` document the single ``DataRoute`` with ``RouteFlag="Measured"`` holds:

* ``ScanInformation``: scan name and mode, points, time per step, scan axes (start, stop,
  increment, unit) and fixed axes;
* ``<Datum>`` elements, one comma-separated record per point;
* ``DataViews``: the map from Datum positions to quantities.  ``FixedRawDataView`` gives
  per-point quantities such as ``MeasuredTime`` (s) and ``AbsorptionFactor``,
  ``VaryingRawDataView`` gives axis positions (``FieldDefinitions`` with ``AxisId`` and unit),
  ``RecordedRawDataView`` gives detector recordings with a ``Counts`` unit.

Columns are built from those views, so the 5-value layout of powder scans and the 7-value
layout of the GID detector scan are both read without positional guesses.  Values are kept
as written (``Decimal``).  Conditions come from ``FixedInformation`` (tube material,
wavelengths, generator voltage and current, detectors).

Safety
------
The ZIP is checked before anything is decompressed: at most 64 members, no absolute,
drive-letter, backslash or ``..`` paths, no duplicates, no encryption, and every member that is
read is limited to 64 MiB uncompressed (enforced while reading, not trusted from the
directory).  XML with a document type declaration or entity declaration is rejected.

Basis of the reverse engineering
--------------------------------
Original work from the XML of five public sample files and their paired exports (a TXT and a
CSV export from DIFFRAC.SUITE and two RAW4 files published beside their BRML).
"""

import argparse
import csv
import hashlib
import io
import json
import re
import sys
import xml.etree.ElementTree as ET
import zipfile
from decimal import Decimal, DecimalException
from pathlib import Path, PurePosixPath

SIZE_LIMIT = 64 * 1024 * 1024
MEMBER_LIMIT = 64 * 1024 * 1024
MAX_MEMBERS = 64
XSI = "{http://www.w3.org/2001/XMLSchema-instance}type"
UNITS = {"°": "deg", "s": "s", "": None}


class LocalXML(ET.TreeBuilder):
    def doctype(self, name, public_id, system_id):
        raise ValueError("Document type declarations are unsupported")


def _snake(name):
    """Turn a Bruker identifier into a lower-case column stem.

    >>> _snake("TwoTheta")
    'two_theta'
    >>> _snake("RandomAccess")
    'random_access'
    >>> _snake("maxPixelCount")
    'max_pixel_count'
    """
    name = re.sub(r"[^0-9A-Za-z]+", "_", name)
    name = re.sub(r"(?<=[a-z0-9])(?=[A-Z])", "_", name)
    return name.strip("_").lower()


def _check_members(archive):
    infos = archive.infolist()
    if len(infos) > MAX_MEMBERS:
        raise ValueError(f"ZIP has {len(infos)} members, more than {MAX_MEMBERS}")
    names = set()
    for info in infos:
        name = info.filename
        path = PurePosixPath(name)
        # orig_filename keeps backslashes that zipfile turns into "/" on Windows.
        if (not name or "\\" in info.orig_filename or "\0" in name or name.startswith("/")
                or re.match(r"^[A-Za-z]:", name) or ".." in path.parts):
            raise ValueError(f"Unsafe ZIP member path {name!r}")
        if name in names:
            raise ValueError(f"Duplicate ZIP member {name!r}")
        names.add(name)
        if info.flag_bits & 0x1:
            raise ValueError(f"Encrypted ZIP member {name!r}")
        if info.file_size > MEMBER_LIMIT:
            raise ValueError(f"ZIP member {name!r} declares more than 64 MiB uncompressed")
    return names


def _read_member(archive, names, name):
    if name not in names:
        raise ValueError(f"Missing BRML member {name!r}")
    with archive.open(name) as stream:
        content = stream.read(MEMBER_LIMIT + 1)
    if len(content) > MEMBER_LIMIT:
        raise ValueError(f"ZIP member {name!r} exceeds 64 MiB uncompressed")
    if re.search(rb"<!\s*(DOCTYPE|ENTITY)", content[:4096], re.IGNORECASE) or b"<!ENTITY" in content:
        raise ValueError(f"Document type or entity declarations are unsupported ({name})")
    return ET.fromstring(content, parser=ET.XMLParser(target=LocalXML()))


def _one(parent, path, what=None):
    found = parent.findall(path)
    if len(found) != 1:
        raise ValueError(f"Expected one {what or path}, found {len(found)}")
    return found[0]


def _text(parent, path):
    node = parent.find(path)
    return None if node is None else (node.text or "")


def _decimal(text, what):
    try:
        value = Decimal(text)
    except DecimalException:
        raise ValueError(f"Expected a number for {what}, found {text!r}") from None
    if not value.is_finite():
        raise ValueError(f"Non-finite number for {what}")
    return value


def _unit(text, what):
    if text not in UNITS:
        raise ValueError(f"Unsupported unit {text!r} for {what}")
    return UNITS[text]


def _views(route):
    """Return [(column, start, unit, description)] from the DataViews of a route."""
    views = _one(route, "DataViews")
    layout = []
    for view in views.findall("RawDataView"):
        kind = view.get(XSI)
        start, length = int(view.get("Start", "-1")), int(view.get("Length", "-1"))
        if start < 0 or length < 1:
            raise ValueError(f"Invalid Start/Length in {kind}")
        if kind == "FixedRawDataView":
            if length != 1:
                raise ValueError("Fixed views longer than one value are unsupported")
            logic = view.get("LogicName") or ""
            unit = _unit(view.get("Unit", ""), logic)
            stem = _snake(logic)
            layout.append((f"{stem}_{unit}" if unit else stem, start, unit or "dimensionless",
                           {"view": kind, "logic_name": logic}))
        elif kind == "VaryingRawDataView":
            varying = _one(view, "Varying")
            fields = varying.findall("FieldDefinitions")
            if len(fields) != length:
                raise ValueError(f"Varying view declares {length} values, {len(fields)} fields")
            logic = varying.get("LogicName") or ""
            prefix = "" if logic == "ScanAxes" else _snake(logic) + "_"
            for offset, field in enumerate(fields):
                axis = field.get("AxisId") or ""
                restriction = field.find("Restriction")
                raw_unit = restriction.get("Unit") if restriction is not None else None
                if raw_unit != "°":
                    raise ValueError(f"Unsupported unit {raw_unit!r} for axis {axis!r}")
                layout.append((f"{prefix}{_snake(axis)}_deg", start + offset, "deg",
                               {"view": kind, "logic_name": logic, "axis_id": axis,
                                "field_name": field.get("FieldName"),
                                "visible_name": _text(field, "VisibleName"),
                                "pos_spec": varying.get("PosSpec")}))
        elif kind == "RecordedRawDataView":
            if length != 1:
                raise ValueError("Recorded views with more than one value (1D/2D frames) "
                                 "are unsupported")
            recording = _one(view, "Recording")
            unit = recording.find("Unit")
            if unit is None or unit.get("Base") != "Counts" or unit.get("Prefix") != "None":
                raise ValueError("Only recordings in Counts are supported")
            for size_tag in ("Size/X", "Size/Y"):
                if _text(recording, size_tag) not in (None, "1"):
                    raise ValueError("Recordings larger than one value are unsupported")
            index = view.get("MeasuredDataIndex")
            name = ("intensity_counts" if index == "0"
                    else f"{_snake(recording.get('LogicName') or 'recording')}_counts")
            layout.append((name, start, "counts",
                           {"view": kind, "measured_data_index": index,
                            "logic_name": recording.get("LogicName"),
                            "visible_name": recording.get("VisibleName")}))
        else:
            raise ValueError(f"Unknown data view type {kind!r}")
    names = [entry[0] for entry in layout]
    if len(set(names)) != len(names):
        raise ValueError(f"Data views give duplicate column names {names}")
    if sorted(entry[1] for entry in layout) != list(range(len(layout))):
        raise ValueError("Data views do not cover the Datum positions one to one")
    if "intensity_counts" not in names:
        raise ValueError("No primary recording (MeasuredDataIndex 0)")
    return layout


def read_brml(source):
    """Read the measured scan of a Bruker BRML file.

    Parameters
    ----------
    source : str or Path
        Path to the ``.brml`` file.

    Returns
    -------
    tuple of (dict, dict)
        Metadata and the columns built from the data views, values as ``Decimal``.

    Raises
    ------
    ValueError
        For unsafe ZIP files, DOCTYPE, several raw-data members or data routes, unknown views
        or inconsistent point counts.
    """
    path = Path(source)
    with path.open("rb") as stream:
        data = stream.read(SIZE_LIMIT + 1)
    if len(data) > SIZE_LIMIT:
        raise ValueError(f"File exceeds the {SIZE_LIMIT}-byte limit for this reader (--max-bytes)")
    if not data.startswith(b"PK\x03\x04"):
        raise ValueError("Not a BRML file (missing ZIP signature)")
    try:
        archive = zipfile.ZipFile(io.BytesIO(data))
    except zipfile.BadZipFile as exc:
        raise ValueError(f"Damaged or truncated ZIP container: {exc}") from None
    with archive:
        names = _check_members(archive)
        container = _read_member(archive, names, "Experiment0/DataContainer.xml")
        if container.tag != "DataContainer":
            raise ValueError("Unexpected root in DataContainer.xml")
        references = [node.text for node in container.findall("RawDataReferenceList/string")]
        if len(references) != 1:
            raise ValueError(f"Expected one raw-data reference, found {len(references)} "
                             "(multi-scan BRML is unsupported)")
        raw = _read_member(archive, names, references[0])
    if raw.tag != "RawData":
        raise ValueError(f"Unexpected root {raw.tag!r} in {references[0]}")
    status = _text(raw, "MeasurementStatus")
    if status != "Measured":
        raise ValueError(f"Measurement status is {status!r}, expected 'Measured'")
    routes = raw.findall("DataRoutes/DataRoute")
    measured = [route for route in routes if route.get("RouteFlag") == "Measured"]
    if len(routes) != 1 or len(measured) != 1:
        raise ValueError(f"Expected exactly one measured DataRoute, found {len(routes)} routes")
    route = measured[0]
    scan = _one(route, "ScanInformation")
    layout = _views(route)
    width = len(layout)

    columns = {name: [] for name, *_ in layout}
    order = sorted(layout, key=lambda entry: entry[1])
    for number, datum in enumerate(route.findall("Datum"), 1):
        parts = (datum.text or "").split(",")
        if len(parts) != width:
            raise ValueError(f"Datum {number} has {len(parts)} values, expected {width}")
        for name, position, *_ in order:
            columns[name].append(_decimal(parts[position].strip(), f"{name} in Datum {number}"))
    points = len(columns["intensity_counts"])
    declared = int(_text(scan, "MeasurementPoints") or -1)
    subscans = route.findall("SubScans/SubScanInfo")
    measured_steps = sum(int(sub.get("MeasuredSteps", "-1")) for sub in subscans)
    if points == 0 or points != declared or points != measured_steps:
        raise ValueError(f"Point counts disagree: {points} Datum, MeasurementPoints "
                         f"{declared}, MeasuredSteps {measured_steps}")

    axes = {}
    for name, _, unit, info in layout:
        axes[name] = {"unit": unit, "encoding": "explicit (Datum values)", **info}
    scan_axes = []
    for axis in scan.findall("ScanAxes/ScanAxisInfo"):
        scan_axes.append({"axis_id": axis.get("AxisId"), "visible_name": axis.get("VisibleName"),
                          "unit": _unit(axis.get("Unit", ""), axis.get("AxisId")),
                          **{tag.lower(): _text(axis, tag) for tag in ("Start", "Stop", "Increment")}})
    fixed_axes = [{"axis_id": axis.get("AxisId"), "visible_name": axis.get("VisibleName"),
                   "unit": _unit(axis.get("Unit", ""), axis.get("AxisId")),
                   "position": _text(axis, "Position")}
                  for axis in scan.findall("FixedScanAxes/FixedScanAxisInfo")]

    tubes = raw.findall(".//FixedInformation//Tube")
    if len(tubes) != 1:
        raise ValueError(f"Expected one Tube in FixedInformation, found {len(tubes)}")
    tube = tubes[0]

    def quantity(node, tag):
        element = node.find(tag)
        if element is None:
            return None
        return {"value": element.get("Value"), "unit": element.get("Unit")}

    detectors = [{"visible_name": info.get("VisibleName"), "mode": info.get("DetectorMode"),
                  "type": info.get(XSI)} for info in raw.findall("FixedInformation/Detectors/InfoData")]
    info_items = [{"name": item.get("Name"), "value": item.get("Value"), "unit": item.get("Unit")}
                  for item in raw.findall(".//MeasurementDescriptionInfoData/InfoList/InfoItem")]
    identifier = container.find("Identifier")
    metadata = {
        "source_file": path.name,
        "source_sha256": hashlib.sha256(data).hexdigest(),
        "format": "Bruker BRML",
        "version": _text(container, "CreatingVersion"),
        "raw_data_member": references[0],
        "points": points,
        "scan": {
            "scan_name": scan.get("ScanName"), "visible_name": scan.get("VisibleName"),
            **{_snake(tag): _text(scan, tag) for tag in (
                "MeasurementPoints", "TimePerStep", "TimePerStepEffective", "ScanMode",
                "ScanModeVisibleName", "AppType", "EstimatedTime")},
            "scan_axes": scan_axes, "fixed_axes": fixed_axes,
            "subscans": [dict(sub.attrib) for sub in subscans],
        },
        "axes": axes,
        "signal": {"column": "intensity_counts", "unit": "counts",
                   "meaning": "Recording with MeasuredDataIndex 0, as written in the Datum"},
        "conditions": {
            "anode": _text(tube, "TubeMaterial"),
            "wavelengths": {key: quantity(tube, tag) for key, tag in (
                ("alpha1", "WaveLengthAlpha1"), ("alpha2", "WaveLengthAlpha2"),
                ("average", "WaveLengthAverage"), ("beta", "WaveLengthBeta"),
                ("alpha2_alpha1_ratio", "WaveLengthRatio"))},
            "voltage": quantity(tube, "Generator/Voltage"),
            "current": quantity(tube, "Generator/Current"),
            "detectors": detectors,
        },
        "header": {
            "measurement_status": status,
            "time_stamp_started": _text(raw, "TimeStampStarted"),
            "time_stamp_finished": _text(raw, "TimeStampFinished"),
            "identifier": None if identifier is None else dict(identifier.attrib),
            "measurement_description": info_items,
        },
    }
    return metadata, columns


def main():
    global SIZE_LIMIT  # the --max-bytes option overrides the module limit
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("source", type=Path)
    parser.add_argument("--output", type=Path, help="New directory for <name>.csv and metadata.json")
    parser.add_argument("--force", action="store_true", help="Reuse the directory and overwrite")
    parser.add_argument("--max-bytes", type=int, default=SIZE_LIMIT,
                        help=f"refuse inputs larger than this (default {SIZE_LIMIT})")
    sys.stdout.reconfigure(encoding="utf-8")  # JSON on stdout is UTF-8, whatever the console
    args = parser.parse_args()
    SIZE_LIMIT = args.max_bytes
    try:
        metadata, columns = read_brml(args.source)
        metadata_json = json.dumps(metadata, ensure_ascii=False, indent=2) + "\n"
        if args.output is None:
            print(metadata_json, end="")
            return
        args.output.mkdir(exist_ok=args.force)
        mode = "w" if args.force else "x"
        with (args.output / f"{args.source.stem}.csv").open(mode, encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(columns)
            writer.writerows(zip(*columns.values(), strict=True))
        with (args.output / "metadata.json").open(mode, encoding="utf-8") as stream:
            stream.write(metadata_json)
    except FileExistsError as exc:
        parser.exit(2, f"{parser.prog}: output already exists: {exc.filename} (use --force)\n")
    except (ValueError, OSError, ET.ParseError, DecimalException, zipfile.BadZipFile) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
