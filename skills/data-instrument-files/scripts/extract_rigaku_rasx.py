# SPDX-License-Identifier: MIT
"""Extract the one-dimensional scan stored in a Rigaku SmartLab Studio RASX file.

Supported variant
-----------------
A ZIP archive with exactly one scan:

* ``Data0/Profile0.txt``: UTF-8 text (optional byte-order mark), one point per line,
  tab-separated ``angle  intensity  attenuator-coefficient``.
* ``Data0/MesurementConditions0.xml`` (the vendor's spelling): general information,
  hardware configuration, axes, ``ScanInformation`` and the ``RASHeader`` key/value pairs.
* ``root.xml`` (optional; one public sample lacks it): version and per-member hashes.  It is
  recorded but its hashes are not checked.

Rejected instead of guessed: other members (for example ``Data1/...``, several profiles or
images), encrypted or oversized members, unsafe member paths, duplicate names, XML with a
DOCTYPE or entities, a point count different from ``DataCount``, a non-monotonic angle
column, intensity units other than counts or cps, and rows that are not three numbers.

Values are written as they appear in ``Profile0.txt`` (no rounding, no unit conversion).

Basis of the reverse engineering
--------------------------------
Original work from four public samples, opened with the standard ``zipfile`` module and
compared with paired exports of the same scans (``.ras``, binary ``.raw``, ``.txt``, ``.xy``).
No third-party reader code or online documentation was used.
"""

import argparse
import csv
import hashlib
import itertools
import json
import posixpath
import re
import sys
import xml.etree.ElementTree as ET
import zipfile
from decimal import Decimal, DecimalException
from pathlib import Path

SIZE_LIMIT = 64 * 1024 * 1024
MEMBER_LIMIT = 64
PROFILE = "Data0/Profile0.txt"
CONDITIONS = "Data0/MesurementConditions0.xml"
ROOT = "root.xml"
ALLOWED = {PROFILE, CONDITIONS, ROOT}
NUMBER = re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$")
TWO_THETA_AXES = {"TwoThetaTheta", "TwoThetaOmega", "TwoTheta", "TwoThetaChiPhi"}
INTENSITY_UNITS = {"counts": "intensity_counts", "cps": "intensity_cps"}


def axis_column(name, unit):
    """Column name for a scan axis.

    >>> axis_column("TwoThetaTheta", "deg")
    'two_theta_deg'
    >>> axis_column("Omega", "deg")
    'omega_deg'
    """
    if name in TWO_THETA_AXES:
        return f"two_theta_{unit}"
    slug = re.sub(r"(?<!^)(?=[A-Z])", "_", name).lower()
    return f"{re.sub(r'[^a-z0-9_]', '_', slug)}_{unit}"


def _number(text, what):
    if not NUMBER.match(text):
        raise ValueError(f"Expected a number for {what}, found {text!r}")
    value = Decimal(text)
    if not value.is_finite():
        raise ValueError(f"Non-finite number for {what}")
    return value


def _read_members(path):
    with zipfile.ZipFile(path) as archive:
        infos = archive.infolist()
        if len(infos) > MEMBER_LIMIT:
            raise ValueError(f"ZIP has {len(infos)} members, above the {MEMBER_LIMIT}-member limit")
        names = [info.filename for info in infos]
        if len(names) != len(set(names)):
            raise ValueError("ZIP has duplicate member names")
        members = {}
        for info in infos:
            name = info.filename
            if name.startswith(("/", "\\")) or ".." in name.split("/") or ":" in name or "\\" in name:
                raise ValueError(f"Unsafe ZIP member path {name!r}")
            if posixpath.normpath(name) != name.rstrip("/"):
                raise ValueError(f"Unsafe ZIP member path {name!r}")
            if info.is_dir():
                continue
            if name not in ALLOWED:
                raise ValueError(
                    f"Unsupported RASX content: member {name!r} (only one scan, "
                    f"{PROFILE} + {CONDITIONS} [+ {ROOT}], is supported)"
                )
            if info.flag_bits & 0x1:
                raise ValueError(f"Encrypted ZIP member {name!r}")
            if info.file_size > SIZE_LIMIT:
                raise ValueError(f"ZIP member {name!r} declares {info.file_size} bytes, above the limit")
            with archive.open(info) as stream:
                body = stream.read(SIZE_LIMIT + 1)
            if len(body) > SIZE_LIMIT:
                raise ValueError(f"ZIP member {name!r} is above the {SIZE_LIMIT}-byte limit")
            members[name] = body
    for required in (PROFILE, CONDITIONS):
        if required not in members:
            raise ValueError(f"Not a supported RASX file: member {required!r} is missing")
    return members


def _xml(body, name):
    if b"<!DOCTYPE" in body or b"<!ENTITY" in body:
        raise ValueError(f"{name} contains a DOCTYPE or entity declaration; refused")
    return ET.fromstring(body.decode("utf-8-sig"))


def _text(element, path):
    found = element.find(path)
    return None if found is None or found.text is None else found.text.strip()


def _children(root, path):
    element = root.find(path)
    if element is None:
        return {}
    return {child.tag: (child.text or "").strip() for child in element}


def _conditions(root):
    general = _children(root, "GeneralInformation")
    generator = _children(root, "HWConfigurations/XrayGenerator")
    categories = {
        item.get("Name"): item.get("SelectedUnit")
        for item in root.findall("HWConfigurations/Categories/Category")
    }
    axes = [dict(item.attrib) for item in root.findall("Axes/Axis")]
    scan_element = root.find("ScanInformation")
    if scan_element is None:
        raise ValueError("MesurementConditions0.xml has no ScanInformation")
    scan = {child.tag: (child.text or "").strip() for child in scan_element}
    pairs = {}
    for pair in root.findall("RASHeader/Pair"):
        strings = pair.findall("string")
        if len(strings) != 2:
            raise ValueError("RASHeader pair without exactly two strings")
        pairs[(strings[0].text or "").strip()] = strings[1].text or ""
    return general, generator, categories, axes, scan, pairs


def read_rasx(source):
    """Read a Rigaku RASX archive holding one scan.

    Parameters
    ----------
    source : str or pathlib.Path
        Path to the ``.rasx`` file.

    Returns
    -------
    tuple of (dict, dict)
        Metadata and three columns (angle, intensity, ``attenuator_coefficient``) as lists of
        ``Decimal`` written as in ``Profile0.txt``.

    Raises
    ------
    ValueError
        If the archive is too large, not a RASX file, holds an unsupported variant, or its
        profile disagrees with its own conditions.
    zipfile.BadZipFile
        If the archive is damaged.

    Examples
    --------
    >>> import tempfile, os
    >>> xml = ('<MeasurementConditions><ScanInformation><AxisName>TwoThetaTheta</AxisName>'
    ...        '<PositionUnit>deg</PositionUnit><IntensityUnit>counts</IntensityUnit>'
    ...        '<DataCount>2</DataCount></ScanInformation></MeasurementConditions>')
    >>> with tempfile.TemporaryDirectory() as folder:
    ...     path = os.path.join(folder, "x.rasx")
    ...     with zipfile.ZipFile(path, "w") as archive:
    ...         archive.writestr(PROFILE, "10.00\\t5\\t1\\r\\n10.02\\t7\\t1\\r\\n")
    ...         archive.writestr(CONDITIONS, xml)
    ...     metadata, columns = read_rasx(path)
    >>> list(columns), columns["intensity_counts"]
    (['two_theta_deg', 'intensity_counts', 'attenuator_coefficient'], [Decimal('5'), Decimal('7')])
    """
    path = Path(source)
    size = path.stat().st_size
    if size > SIZE_LIMIT:
        raise ValueError(f"{path.name} is {size} bytes, above the {SIZE_LIMIT}-byte limit")
    data = path.read_bytes()
    if data[:4] != b"PK\x03\x04":
        raise ValueError(f"{path.name} is not a RASX file (no ZIP signature)")
    members = _read_members(path)
    root = _xml(members[CONDITIONS], CONDITIONS)
    if root.tag != "MeasurementConditions":
        raise ValueError(f"Unexpected root element {root.tag!r} in {CONDITIONS}")
    general, generator, categories, axes, scan, pairs = _conditions(root)

    axis_name = scan.get("AxisName", "")
    position_unit = scan.get("PositionUnit", "")
    intensity_unit = scan.get("IntensityUnit", "")
    if not axis_name or position_unit != "deg":
        raise ValueError(f"Unsupported scan axis {axis_name!r} with unit {position_unit!r}")
    if intensity_unit not in INTENSITY_UNITS:
        raise ValueError(f"Unsupported intensity unit {intensity_unit!r}")
    if scan.get("UnequalySpaced", "false").lower() not in {"false", "true"}:
        raise ValueError("Unexpected UnequalySpaced value")
    try:
        declared = int(scan.get("DataCount", ""))
    except ValueError:
        raise ValueError("ScanInformation/DataCount is missing or not an integer") from None

    try:
        text = members[PROFILE].decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{PROFILE} is not UTF-8: {exc}") from None
    angle, intensity, attenuator = [], [], []
    for number, line in enumerate(text.splitlines(), start=1):
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) != 3:
            raise ValueError(f"{PROFILE} line {number}: expected 3 tab-separated values, found {len(fields)}")
        angle.append(_number(fields[0].strip(), f"angle on line {number}"))
        intensity.append(_number(fields[1].strip(), f"intensity on line {number}"))
        attenuator.append(_number(fields[2].strip(), f"attenuator coefficient on line {number}"))
    if not angle:
        raise ValueError(f"{PROFILE} holds no points")
    if len(angle) != declared:
        raise ValueError(f"{PROFILE} has {len(angle)} points but DataCount says {declared}")
    steps = [b - a for a, b in itertools.pairwise(angle)]
    if not (all(step > 0 for step in steps) or all(step < 0 for step in steps)):
        raise ValueError("Angle column is not strictly monotonic")

    root_info = None
    if ROOT in members:
        root_xml = _xml(members[ROOT], ROOT)
        root_info = {
            "present": True,
            "version": _text(root_xml, "Version") or root_xml.get("Version"),
            "hashes_checked": False,
        }
    axis_col = axis_column(axis_name, position_unit)
    signal_col = INTENSITY_UNITS[intensity_unit]
    metadata = {
        "source_file": path.name,
        "source_sha256": hashlib.sha256(data).hexdigest(),
        "format": "Rigaku RASX (ZIP)",
        "variant": "single scan: Data0/Profile0.txt + Data0/MesurementConditions0.xml"
        + (" + root.xml" if root_info else " (no root.xml)"),
        "points": len(angle),
        "axes": {axis_col: {"unit": position_unit, "scan_axis": axis_name, "stored": True}},
        "signal": {"name": signal_col, "unit": intensity_unit},
        "extra_columns": {"attenuator_coefficient": {"unit": "1", "meaning": "third column of Profile0.txt"}},
        "conditions": {
            "general": general,
            "xray_generator": generator,
            "hardware_units": categories,
            "axes": axes,
            "scan": scan,
        },
        "consistency": {
            "first_angle": str(angle[0]),
            "last_angle": str(angle[-1]),
            "last_angle_beyond_stop": _beyond(angle[-1], scan.get("Stop"), steps[0] if steps else 0),
        },
        "root_xml": root_info or {"present": False},
        "ras_header": pairs,
    }
    columns = {axis_col: angle, signal_col: intensity, "attenuator_coefficient": attenuator}
    return metadata, columns


def _beyond(last, stop, step):
    try:
        stop_value = Decimal(stop)
    except (TypeError, DecimalException):
        return None
    return bool(last > stop_value) if step > 0 else bool(last < stop_value)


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
        metadata, columns = read_rasx(args.source)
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
