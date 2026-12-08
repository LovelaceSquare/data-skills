# SPDX-License-Identifier: MIT
"""Extract the one-dimensional scan stored in a Rigaku RAS text file.

Supported variant
-----------------
One scan block::

    *RAS_DATA_START
    *RAS_HEADER_START
    *KEY "value"            (one per line; keys may contain letters, digits, _ and -)
    *RAS_HEADER_END
    *RAS_INT_START
    angle intensity attenuator-coefficient      (space-separated, one point per line)
    *RAS_INT_END
    *RAS_DATA_END

Text is read as UTF-8 when valid, otherwise as Shift-JIS (code page 932, used by Japanese
instrument software for some header values); the encoding used is recorded.

Tolerated and recorded in the metadata:

* extra end-marker lines after ``*RAS_DATA_END`` (one sample ends with ``*DSC_DATA_END``);
* missing ``*RAS_INT_END``/``*RAS_DATA_END`` when the file ends with a complete line
  (line break included) and the number of points equals ``*MEAS_DATA_COUNT``
  (``end_markers_missing: true``).

Rejected instead of guessed: a second scan block, any other line inside the header or the
data, a data row that is not three numbers, a point count different from
``*MEAS_DATA_COUNT``, a file cut in the middle of a line without end markers, a
non-monotonic angle column and units other than ``deg`` with ``counts`` or ``cps``.

Values are written as they appear in the file (no rounding, no unit conversion).

Basis of the reverse engineering
--------------------------------
Original work from four public samples: ``BC.ras`` was compared point by point with the
``.rasx``, binary ``.raw`` and ``.txt`` of the same scan, and the DyAl2 sample with its ``.xy``
and ``.asc`` exports.  No third-party reader code or online documentation was used.
"""

import argparse
import csv
import hashlib
import itertools
import json
import re
import sys
from decimal import Decimal, DecimalException
from pathlib import Path

SIZE_LIMIT = 64 * 1024 * 1024
HEADER_LINE = re.compile(r'^\*([A-Za-z0-9_-]+) "(.*)"$')
END_MARKER = re.compile(r"^\*[A-Z0-9_]+_END$")
NUMBER = re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$")
TWO_THETA_AXES = {"TwoThetaTheta", "TwoThetaOmega", "TwoTheta", "TwoThetaChiPhi"}
INTENSITY_UNITS = {"counts": "intensity_counts", "cps": "intensity_cps"}


def axis_column(name, unit):
    """Column name for a scan axis.

    >>> axis_column("TwoThetaOmega", "deg")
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


def _decode(data):
    """Decode as UTF-8 (byte-order mark allowed) or else Shift-JIS.

    >>> _decode("標準".encode("cp932"))
    ('標準', 'cp932')
    """
    try:
        return data.decode("utf-8-sig"), "utf-8"
    except UnicodeDecodeError:
        pass
    try:
        return data.decode("cp932"), "cp932"
    except UnicodeDecodeError as exc:
        raise ValueError(f"Text is neither UTF-8 nor Shift-JIS: {exc}") from None


def _count(header):
    text = header.get("MEAS_DATA_COUNT")
    if text is None:
        raise ValueError("Header has no *MEAS_DATA_COUNT")
    value = _number(text.strip(), "MEAS_DATA_COUNT")
    if value != value.to_integral_value() or value < 0:
        raise ValueError(f"*MEAS_DATA_COUNT is not a whole number: {text!r}")
    return int(value)


def read_ras(source):
    """Read a Rigaku RAS text file holding one scan.

    Parameters
    ----------
    source : str or pathlib.Path
        Path to the ``.ras`` file.

    Returns
    -------
    tuple of (dict, dict)
        Metadata and three columns (angle, intensity, ``attenuator_coefficient``) as lists of
        ``Decimal`` written as in the file.

    Raises
    ------
    ValueError
        If the file is too large, not RAS, truncated, or an unsupported variant.

    Examples
    --------
    >>> import tempfile, os
    >>> text = ('*RAS_DATA_START\\r\\n*RAS_HEADER_START\\r\\n*MEAS_DATA_COUNT "2"\\r\\n'
    ...         '*MEAS_SCAN_AXIS_X_INTERNAL "TwoThetaTheta"\\r\\n*MEAS_SCAN_UNIT_X "deg"\\r\\n'
    ...         '*MEAS_SCAN_UNIT_Y "counts"\\r\\n*RAS_HEADER_END\\r\\n*RAS_INT_START\\r\\n'
    ...         '10.00 5 1\\r\\n10.02 7 1\\r\\n*RAS_INT_END\\r\\n*RAS_DATA_END\\r\\n')
    >>> with tempfile.TemporaryDirectory() as folder:
    ...     path = os.path.join(folder, "x.ras")
    ...     with open(path, "w", newline="") as stream:
    ...         _ = stream.write(text)
    ...     metadata, columns = read_ras(path)
    >>> metadata["points"], columns["two_theta_deg"]
    (2, [Decimal('10.00'), Decimal('10.02')])
    """
    path = Path(source)
    size = path.stat().st_size
    if size > SIZE_LIMIT:
        raise ValueError(f"{path.name} is {size} bytes, above the {SIZE_LIMIT}-byte limit")
    data = path.read_bytes()
    if not data.lstrip(b"\xef\xbb\xbf \t\r\n").startswith(b"*RAS_DATA_START"):
        raise ValueError(f"{path.name} is not a Rigaku RAS file (no *RAS_DATA_START)")
    text, encoding = _decode(data)
    lines = text.splitlines()
    ends_with_newline = text.endswith(("\n", "\r"))
    index = 0
    while index < len(lines) and not lines[index].strip():
        index += 1
    if index >= len(lines) or lines[index].strip() != "*RAS_DATA_START":
        raise ValueError(f"{path.name} is not a Rigaku RAS file (no *RAS_DATA_START)")
    index += 1

    def expect(marker):
        nonlocal index
        if index >= len(lines) or lines[index].strip() != marker:
            found = lines[index].strip()[:60] if index < len(lines) else "end of file"
            raise ValueError(f"Expected {marker} on line {index + 1}, found {found!r}")
        index += 1

    expect("*RAS_HEADER_START")
    header = {}
    while True:
        if index >= len(lines):
            raise ValueError("File ends inside the header (truncated)")
        line = lines[index].rstrip()
        index += 1
        if line == "*RAS_HEADER_END":
            break
        match = HEADER_LINE.match(line)
        if not match:
            raise ValueError(f"Unexpected header line {index}: {line[:60]!r}")
        key, value = match.groups()
        if key in header:
            raise ValueError(f"Duplicate header key *{key}")
        header[key] = value
    expect("*RAS_INT_START")
    declared = _count(header)

    angle, intensity, attenuator = [], [], []
    closed = False
    while index < len(lines):
        line = lines[index].strip()
        index += 1
        if line == "*RAS_INT_END":
            closed = True
            break
        if line.startswith("*"):
            raise ValueError(f"Unexpected marker {line[:40]!r} inside the data on line {index}")
        fields = line.split()
        if len(fields) != 3:
            raise ValueError(f"Data line {index}: expected 3 values, found {len(fields)}")
        angle.append(_number(fields[0], f"angle on line {index}"))
        intensity.append(_number(fields[1], f"intensity on line {index}"))
        attenuator.append(_number(fields[2], f"attenuator coefficient on line {index}"))
    if len(angle) != declared:
        raise ValueError(
            f"{len(angle)} data points but *MEAS_DATA_COUNT says {declared}"
            + ("" if closed else " (file truncated)")
        )
    trailing = []
    if closed:
        expect("*RAS_DATA_END")
        for line in lines[index:]:
            line = line.strip()
            if not line:
                continue
            if line == "*RAS_DATA_START" or line == "*RAS_HEADER_START":
                raise ValueError("Several scan blocks in one RAS file are not supported")
            if not END_MARKER.match(line):
                raise ValueError(f"Unexpected content after *RAS_DATA_END: {line[:60]!r}")
            trailing.append(line)
    elif not ends_with_newline:
        raise ValueError("File ends in the middle of a data line without end markers (truncated)")
    if not angle:
        raise ValueError("The scan holds no points")
    steps = [b - a for a, b in itertools.pairwise(angle)]
    if not (all(step > 0 for step in steps) or all(step < 0 for step in steps)):
        raise ValueError("Angle column is not strictly monotonic")

    axis_name = header.get("MEAS_SCAN_AXIS_X_INTERNAL") or header.get("MEAS_SCAN_AXIS_X", "")
    unit_x = header.get("MEAS_SCAN_UNIT_X", "")
    unit_y = header.get("MEAS_SCAN_UNIT_Y", "")
    if not axis_name or unit_x != "deg":
        raise ValueError(f"Unsupported scan axis {axis_name!r} with unit {unit_x!r}")
    if unit_y not in INTENSITY_UNITS:
        raise ValueError(f"Unsupported intensity unit {unit_y!r}")
    axis_col = axis_column(axis_name, unit_x)
    signal_col = INTENSITY_UNITS[unit_y]
    wanted = [
        "FILE_TYPE", "FILE_VERSION", "FILE_SAMPLE", "FILE_OPERATOR", "FILE_COMMENT",
        "HW_XG_TARGET_NAME", "HW_XG_WAVE_LENGTH_ALPHA1", "HW_XG_WAVE_LENGTH_ALPHA2",
        "HW_XG_WAVE_LENGTH_BETA", "HW_XG_WAVE_LENGTH_UNIT", "MEAS_COND_XG_VOLTAGE",
        "MEAS_COND_XG_VOLTAGE_UNIT", "MEAS_COND_XG_CURRENT", "MEAS_COND_XG_CURRENT_UNIT",
        "MEAS_COND_XG_WAVE_TYPE", "MEAS_SCAN_AXIS_X", "MEAS_SCAN_MODE", "MEAS_SCAN_START",
        "MEAS_SCAN_STOP", "MEAS_SCAN_STEP", "MEAS_SCAN_SPEED", "MEAS_SCAN_SPEED_UNIT",
        "MEAS_SCAN_START_TIME", "MEAS_SCAN_END_TIME",
    ]
    metadata = {
        "source_file": path.name,
        "source_sha256": hashlib.sha256(data).hexdigest(),
        "format": "Rigaku RAS (text)",
        "variant": f"single scan, FILE_VERSION {header.get('FILE_VERSION', '?')}",
        "encoding": encoding,
        "points": len(angle),
        "axes": {axis_col: {"unit": unit_x, "scan_axis": axis_name, "stored": True}},
        "signal": {"name": signal_col, "unit": unit_y},
        "extra_columns": {"attenuator_coefficient": {"unit": "1", "meaning": "third data column"}},
        "conditions": {key: header[key] for key in wanted if key in header},
        "end_markers_missing": not closed,
        "trailing_markers": trailing,
        "consistency": {"first_angle": str(angle[0]), "last_angle": str(angle[-1])},
        "ras_header": header,
    }
    if not closed:
        metadata["warning"] = (
            "*RAS_INT_END and *RAS_DATA_END are missing; accepted because the point count "
            "matches *MEAS_DATA_COUNT and the last line is complete"
        )
    return metadata, {axis_col: angle, signal_col: intensity, "attenuator_coefficient": attenuator}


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
        metadata, columns = read_ras(args.source)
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
    except (ValueError, OSError, DecimalException) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
