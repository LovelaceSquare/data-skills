# SPDX-License-Identifier: MIT
"""Read classic netCDF-3 files (CDF-1 and CDF-2 64-bit offset) with the stdlib.

Written for ANDI/AIA chromatography-MS exports (scan_acquisition_time,
total_intensity, scan_index, point_count, mass_values, intensity_values),
but it decodes any variable of a classic file, record variables included.
It does not read netCDF-4/HDF5 (signature "\\x89HDF") or CDF-5 (64-bit data).

Author: Ada for Adrián Gómez Sánchez / Lovelace's Square, 2026-11-27.
Licence: MIT. Version: 0.1.0.
Basis: the public classic netCDF binary layout (header grammar: magic,
numrecs, dim_list, gatt_list, var_list; big-endian values; 4-byte padding),
checked against BJ.CDF and CW.CDF (Zenodo 10.5281/zenodo.4971439).
"""
import argparse
import hashlib
import json
import struct
import sys
from pathlib import Path

SIZE_LIMIT = 2 * 1024 ** 3
ABSENT, NC_DIMENSION, NC_VARIABLE, NC_ATTRIBUTE = 0, 10, 11, 12
STREAMING = 0xFFFFFFFF
# nc_type -> (struct code, item size, name)
TYPES = {
    1: ("b", 1, "byte"), 2: ("c", 1, "char"), 3: ("h", 2, "short"),
    4: ("i", 4, "int"), 5: ("f", 4, "float"), 6: ("d", 8, "double"),
}
ANDI_MS = ("scan_acquisition_time", "total_intensity", "scan_index",
           "point_count", "mass_values", "intensity_values")


def _pad4(size):
    return (size + 3) // 4 * 4


class NetCDF3:
    """A parsed classic netCDF file; variables are decoded on request.

    Parameters
    ----------
    source : path-like
        File to open. It is read once into memory (limit SIZE_LIMIT, 2 GiB by default).

    Attributes
    ----------
    version : int
        1 (classic) or 2 (64-bit offset).
    numrecs : int
        Number of records along the unlimited dimension.
    dimensions : dict[str, int]
        Dimension lengths; the record dimension has its length set to numrecs.
    attributes : dict
        Global attributes (text as str, numbers as lists).
    variables : dict[str, dict]
        Per variable: dims, type, attributes, vsize, begin, is_record.

    Examples
    --------
    >>> cdf = NetCDF3("BJ.CDF")                       # doctest: +SKIP
    >>> len(cdf.values("scan_acquisition_time"))      # doctest: +SKIP
    5361
    """

    def __init__(self, source):
        path = Path(source)
        if path.stat().st_size > SIZE_LIMIT:
            raise ValueError(f"file exceeds the {SIZE_LIMIT}-byte limit for this reader (--max-bytes)")
        self.data = path.read_bytes()
        self.sha256 = hashlib.sha256(self.data).hexdigest()
        self.pos = 0
        magic = self._take(4)
        if magic[:3] != b"CDF":
            if magic == b"\x89HDF":
                raise ValueError("netCDF-4/HDF5 file: only classic netCDF-3 is supported")
            raise ValueError("not a netCDF file (missing 'CDF' signature)")
        self.version = magic[3]
        if self.version not in (1, 2):
            raise ValueError(f"unsupported netCDF variant byte {self.version} (CDF-5 or unknown)")
        self.numrecs = self._int()
        if self.numrecs == STREAMING:
            raise ValueError("streaming numrecs (0xFFFFFFFF) is unsupported")
        self.dim_names, self.dimensions, self.record_dim = [], {}, None
        for index, (name, length) in enumerate(self._list(NC_DIMENSION, self._dim)):
            if length == 0:
                if self.record_dim is not None:
                    raise ValueError("more than one unlimited dimension")
                self.record_dim = index
                length = self.numrecs
            self.dim_names.append(name)
            self.dimensions[name] = length
        self.attributes = dict(self._list(NC_ATTRIBUTE, self._attr))
        self.variables = dict(self._list(NC_VARIABLE, self._var))
        self.header_bytes = self.pos
        records = [v for v in self.variables.values() if v["is_record"]]
        if len(records) == 1:
            # One record variable: records are not padded to 4 bytes.
            self.recsize = records[0]["item"] * records[0]["per_record"]
        else:
            self.recsize = sum(v["vsize"] for v in records)
        self._check_extents()

    # -- low-level header grammar -------------------------------------
    def _take(self, size):
        end = self.pos + size
        if end > len(self.data):
            raise ValueError("file truncated inside the netCDF header")
        chunk = self.data[self.pos:end]
        self.pos = end
        return chunk

    def _int(self):
        return struct.unpack(">I", self._take(4))[0]

    def _name(self):
        size = self._int()
        if size > 1 << 16:
            raise ValueError("implausible name length in header")
        raw = self._take(_pad4(size))[:size]
        return raw.decode("utf-8")

    def _list(self, tag, item):
        kind, count = self._int(), self._int()
        if kind == ABSENT and count == 0:
            return []
        if kind != tag:
            raise ValueError(f"header list tag {kind} where {tag} was expected")
        if count > 1 << 20:
            raise ValueError("implausible header list length")
        return [item() for _ in range(count)]

    def _dim(self):
        return self._name(), self._int()

    def _values(self, nc_type, count, raw):
        code, size, _ = TYPES[nc_type]
        if nc_type == 2:
            return raw[:count].split(b"\x00", 1)[0].decode("latin-1")
        return list(struct.unpack(f">{count}{code}", raw[:count * size]))

    def _attr(self):
        name = self._name()
        nc_type, count = self._int(), self._int()
        if nc_type not in TYPES:
            raise ValueError(f"attribute {name!r} has unknown type {nc_type}")
        raw = self._take(_pad4(count * TYPES[nc_type][1]))
        return name, self._values(nc_type, count, raw)

    def _var(self):
        name = self._name()
        ndims = self._int()
        dimids = [self._int() for _ in range(ndims)]
        if any(d >= len(self.dim_names) for d in dimids):
            raise ValueError(f"variable {name!r} refers to an unknown dimension")
        attrs = dict(self._list(NC_ATTRIBUTE, self._attr))
        nc_type = self._int()
        if nc_type not in TYPES:
            raise ValueError(f"variable {name!r} has unknown type {nc_type}")
        vsize = self._int()
        begin = struct.unpack(">Q" if self.version == 2 else ">I",
                              self._take(8 if self.version == 2 else 4))[0]
        is_record = bool(dimids) and dimids[0] == self.record_dim
        shape = [self.dimensions[self.dim_names[d]] for d in dimids]
        per_record = 1
        for length in shape[1:] if is_record else shape:
            per_record *= length
        item = TYPES[nc_type][1]
        return name, {
            "dims": [self.dim_names[d] for d in dimids], "shape": shape,
            "type": TYPES[nc_type][2], "nc_type": nc_type, "attributes": attrs,
            "vsize": vsize, "begin": begin, "is_record": is_record,
            "per_record": per_record, "item": item,
        }

    def _check_extents(self):
        for name, var in self.variables.items():
            if var["begin"] < self.header_bytes:
                raise ValueError(f"variable {name!r} starts inside the header")
            if var["is_record"]:
                end = var["begin"] + max(self.numrecs - 1, 0) * self.recsize
                end += var["per_record"] * var["item"] if self.numrecs else 0
            else:
                end = var["begin"] + var["per_record"] * var["item"]
            if end > len(self.data):
                raise ValueError(f"file truncated: variable {name!r} ends at byte {end}, "
                                 f"file has {len(self.data)}")

    # -- data ---------------------------------------------------------
    def values(self, name):
        """Return a variable's values flattened in C order (text for char)."""
        if name not in self.variables:
            raise KeyError(f"no variable {name!r}")
        var = self.variables[name]
        code, size, _ = TYPES[var["nc_type"]]
        count = var["per_record"]
        if not var["is_record"]:
            raw = self.data[var["begin"]:var["begin"] + count * size]
            if var["nc_type"] == 2:
                return raw.decode("latin-1")
            return list(struct.unpack(f">{count}{code}", raw))
        out = []
        for record in range(self.numrecs):
            start = var["begin"] + record * self.recsize
            raw = self.data[start:start + count * size]
            if var["nc_type"] == 2:
                out.append(raw.decode("latin-1"))
            else:
                out.extend(struct.unpack(f">{count}{code}", raw))
        return out

    def header(self):
        """Return a JSON-ready description of dimensions, attributes and variables."""
        return {
            "format": "netCDF-3 " + ("classic (CDF-1)" if self.version == 1
                                     else "64-bit offset (CDF-2)"),
            "source_sha256": self.sha256,
            "numrecs": self.numrecs,
            "dimensions": self.dimensions,
            "global_attributes": self.attributes,
            "variables": {
                name: {k: var[k] for k in ("dims", "shape", "type", "attributes", "is_record")}
                for name, var in self.variables.items()
            },
        }


def andi_ms(cdf):
    """Return (scans, mz, intensity) from an ANDI/AIA MS file.

    scans is a list of dicts with time_s, tic, first, count.
    """
    missing = [n for n in ANDI_MS if n not in cdf.variables]
    if missing:
        raise ValueError(f"not an ANDI/AIA MS file; missing {missing}")
    times = cdf.values("scan_acquisition_time")
    tic = cdf.values("total_intensity")
    first = cdf.values("scan_index")
    counts = cdf.values("point_count")
    mz = cdf.values("mass_values")
    inten = cdf.values("intensity_values")
    if not len(times) == len(tic) == len(first) == len(counts):
        raise ValueError("per-scan ANDI variables have different lengths")
    if sum(counts) != len(mz) or len(mz) != len(inten):
        raise ValueError("point_count does not add up to mass_values length")
    scans = [{"time_s": t, "tic": i, "first": f, "count": c}
             for t, i, f, c in zip(times, tic, first, counts)]
    return scans, mz, inten


def main():
    global SIZE_LIMIT  # the --max-bytes option overrides the module limit
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("source", type=Path)
    parser.add_argument("--output", type=Path,
                        help="directory for header.json and, for ANDI MS, tic.csv and spectra.csv")
    parser.add_argument("--force", action="store_true", help="reuse an existing output directory")
    parser.add_argument("--max-bytes", type=int, default=SIZE_LIMIT,
                        help=f"refuse inputs larger than this (default {SIZE_LIMIT})")
    args = parser.parse_args()
    SIZE_LIMIT = args.max_bytes
    try:
        cdf = NetCDF3(args.source)
        header = cdf.header()
        header["source_file"] = args.source.name
        text = json.dumps(header, ensure_ascii=False, indent=2) + "\n"
        if args.output is None:
            sys.stdout.write(text)
            return
        if args.output.exists() and not args.force:
            raise ValueError(f"output folder {args.output} already exists (use --force)")
        args.output.mkdir(parents=True, exist_ok=True)
        mode = "w" if args.force else "x"
        with (args.output / "header.json").open(mode, encoding="utf-8") as stream:
            stream.write(text)
        if all(n in cdf.variables for n in ANDI_MS):
            scans, mz, inten = andi_ms(cdf)
            with (args.output / "tic.csv").open(mode, encoding="utf-8", newline="") as s:
                s.write("scan,time_s,total_intensity\n")
                for n, scan in enumerate(scans, 1):
                    s.write(f"{n},{scan['time_s']!r},{scan['tic']!r}\n")
            with (args.output / "spectra.csv").open(mode, encoding="utf-8", newline="") as s:
                s.write("scan,mz,intensity\n")
                for n, scan in enumerate(scans, 1):
                    for k in range(scan["first"], scan["first"] + scan["count"]):
                        s.write(f"{n},{mz[k]!r},{inten[k]!r}\n")
    except (ValueError, OSError, struct.error, UnicodeDecodeError) as exc:
        parser.exit(2, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
