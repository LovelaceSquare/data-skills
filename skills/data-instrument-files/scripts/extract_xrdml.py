# SPDX-License-Identifier: MIT
"""Extract one supported one-dimensional pattern from PANalytical XRDML."""

import argparse
import csv
import hashlib
import json
import sys
import xml.etree.ElementTree as ET
from decimal import Decimal, DecimalException, localcontext
from pathlib import Path

NAMESPACE = "http://www.xrdml.com/XRDMeasurement/"
SIGNALS = {
    "1.6": ("intensities", "Measured intensity including attenuation factors when present"),
    "2.1": ("counts", "Raw detector counts before attenuation or divergence correction"),
}
SCAN_AXES = {
    "Gonio": {"2Theta", "Omega"},
    "2Theta-Omega": {"2Theta", "Omega"},
    "2Theta": {"2Theta"},
    "Omega": {"Omega"},
}
SIZE_LIMIT = 64 * 1024 * 1024


class LocalXML(ET.TreeBuilder):
    def doctype(self, name, public_id, system_id):
        raise ValueError("Document type declarations are unsupported")


def read_pattern(source):
    """Return (metadata, CSV columns) in original scan order."""
    with Path(source).open("rb") as stream:
        xml = stream.read(SIZE_LIMIT + 1)
    if len(xml) > SIZE_LIMIT:
        raise ValueError("File exceeds the 64 MiB limit for this reader")

    root = ET.fromstring(xml, parser=ET.XMLParser(target=LocalXML()))
    namespace, separator, root_name = root.tag.partition("}")
    version = namespace.removeprefix("{" + NAMESPACE)
    if not separator or not namespace.startswith("{" + NAMESPACE):
        raise ValueError("Expected the XRDML namespace")
    if root_name != "xrdMeasurements" or version not in SIGNALS:
        raise ValueError("Supported XRDML versions are 1.6 and 2.1")

    def elements(parent, name):
        return parent.findall(namespace + "}" + name)

    def element(parent, name, required=True):
        matches = elements(parent, name)
        if not matches and not required:
            return None
        if len(matches) != 1:
            raise ValueError(f"Expected one {name}, found {len(matches)}")
        return matches[0]

    def numbers(node, size=None):
        raw = (node.text or "").split()
        values = [Decimal(value) for value in raw]
        if len(node) or not values or any(not value.is_finite() for value in values):
            raise ValueError(f"Expected finite numeric data in {node.tag.split('}')[-1]}")
        if size is not None and len(values) != size:
            raise ValueError(f"Expected {size} values, found {len(values)}")
        return values

    measurement = element(root, "xrdMeasurement")
    if measurement.get("measurementType") != "Scan" or measurement.get("measurementStepAxis"):
        raise ValueError("Only standalone Scan measurements are supported")
    scan = element(measurement, "scan")
    for node in (root, measurement, scan):
        if node.get("status") != "Completed":
            raise ValueError(f"Measurement or scan status is {node.get('status')}")

    if elements(scan, "nonAmbientPoints"):
        raise ValueError("Scans with per-point environmental measurements are unsupported")
    if scan.get("appendNumber") != "0":
        raise ValueError("Appended scans are unsupported")
    scan_axis = scan.get("scanAxis")
    if scan_axis not in SCAN_AXES:
        raise ValueError(f"Unsupported scan axis: {scan_axis!r}")
    data = element(scan, "dataPoints")
    signal_name, signal_description = SIGNALS[version]
    signal = element(data, signal_name)
    if signal.get("unit", "counts") != "counts":
        raise ValueError(f"Unsupported signal unit: {signal.get('unit')!r}")
    signal_values = numbers(signal)
    point_count = len(signal_values)

    columns = {}
    axes = {}
    for position in elements(data, "positions"):
        axis = position.get("axis")
        unit = position.get("unit")
        if not axis or not unit or axis in axes:
            raise ValueError(f"Missing unit or invalid or duplicate axis: {axis!r}")
        common = element(position, "commonPosition", False)
        values = element(position, "listPositions", False)
        start = element(position, "startPosition", False)
        end = element(position, "endPosition", False)
        if common is not None and len(position) == 1:
            axes[axis] = {"unit": unit, "fixed": str(numbers(common, 1)[0])}
            continue
        if axis not in SCAN_AXES[scan_axis] or unit != "deg":
            raise ValueError(f"Unsupported moving axis or unit: {axis!r} {unit!r}")
        if values is not None and len(position) == 1:
            columns[axis] = numbers(values, point_count)
            axes[axis] = {"unit": unit, "encoding": "explicit"}
        elif start is not None and end is not None and len(position) == 2:
            first = numbers(start, 1)[0]
            last = numbers(end, 1)[0]
            if point_count == 1 and first != last:
                raise ValueError(f"One point has two different endpoints on {axis}")
            with localcontext() as context:
                context.prec = 34
                step_count = max(point_count - 1, 1)
                columns[axis] = [
                    first + (last - first) * index / step_count
                    for index in range(point_count - 1)
                ] + [last]
            axes[axis] = {"unit": unit, "encoding": "uniform",
                          "start": str(first), "end": str(last)}
        else:
            raise ValueError(f"Unsupported coordinate encoding on {axis}")
    if set(columns) != SCAN_AXES[scan_axis]:
        raise ValueError(f"Moving axes {list(columns)} do not match {scan_axis}")
    columns[signal_name] = signal_values

    metadata = {
        "source_file": Path(source).name,
        "source_sha256": hashlib.sha256(xml).hexdigest(),
        "xrdml_version": version,
        "measurement_type": measurement.get("measurementType"),
        "scan_axis": scan_axis,
        "scan_mode": scan.get("mode"),
        "sample_mode": measurement.get("sampleMode"),
        "points": point_count,
        "axes": axes,
        "signal": {"column": signal_name, "unit": "counts",
                   "meaning": signal_description},
        "acquisition": {},
    }
    sample = element(root, "sample", False)
    if sample is not None:
        identifier = element(sample, "id", False)
        if identifier is not None:
            metadata["sample_id"] = identifier.text

    header = element(scan, "header", False)
    if header is not None:
        for field in ("startTimeStamp", "endTimeStamp"):
            timestamp = element(header, field, False)
            if timestamp is not None:
                metadata[field] = timestamp.text

    quantities = [
        ("countingTime", "commonCountingTime", "countingTimes", "seconds"),
        ("beamAttenuationFactor", "commonBeamAttenuationFactor", "beamAttenuationFactors", None),
    ]
    if version == "2.1":
        quantities.append(("divergenceCorrection", "commonDivergenceCorrection",
                           "divergenceCorrections", None))

    for column, common_tag, vector_tag, expected_unit in quantities:
        constant = element(data, common_tag, False)
        vector = element(data, vector_tag, False)
        if constant is not None and vector is not None:
            raise ValueError(f"Conflicting constant and per-point {column}")
        node = constant if constant is not None else vector
        if node is None:
            if column == "countingTime":
                raise ValueError("Expected counting time for the scan")
            continue
        if expected_unit and node.get("unit", expected_unit) != expected_unit:
            raise ValueError(f"Unsupported unit for {column}: {node.get('unit')!r}")
        values = numbers(node, 1 if constant is not None else point_count)
        if any(value <= 0 for value in values):
            raise ValueError(f"Expected positive values for {column}")
        info = {"unit": expected_unit or "dimensionless"}
        if constant is not None:
            info["constant"] = str(values[0])
        else:
            info["column"] = column
            columns[column] = values
        metadata["acquisition"][column] = info
    return metadata, columns


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--output", type=Path, help="Fresh directory for pattern.csv and metadata.json")
    sys.stdout.reconfigure(encoding="utf-8")  # JSON on stdout is UTF-8, whatever the console
    args = parser.parse_args()
    try:
        metadata, columns = read_pattern(args.source)
        metadata_json = json.dumps(metadata, ensure_ascii=False, indent=2) + "\n"
        if args.output is None:
            print(metadata_json, end="")
            return
        args.output.mkdir()
        with (args.output / "pattern.csv").open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(columns)
            writer.writerows(zip(*columns.values(), strict=True))
        (args.output / "metadata.json").write_text(metadata_json, encoding="utf-8")
    except (ValueError, OSError, ET.ParseError, DecimalException) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
