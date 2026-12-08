# SPDX-License-Identifier: MIT
"""Inspect and extract Olympus FluoView .oib files (OLE2 compound file + OIF INI + TIFF planes).

An .oib packs the files of a FluoView "OIF" acquisition (the main UTF-16 INI
header plus the ``<name>.oif.files`` folder with one TIFF per plane and
.pty/.roi/.lut/.bmp side files) into a Microsoft Compound File Binary (OLE2)
container. The ``OibInfo.txt`` stream maps the container names
(``Stream00001``, ``Storage00001``) back to the original file names.

This module contains its own compound-file reader (header, FAT, DIFAT with
extra DIFAT sectors, MiniFAT and mini stream, directory tree, chain
validation), an INI parser, and a minimal classic-TIFF decoder (uncompressed,
8/16-bit grayscale only). Anything else is rejected with a clear message.

Independent implementation using only the Python standard library.
Author: Ada data-readers project, 2026. Licence: MIT.
"""

import argparse
import csv
import hashlib
import json
import math
import os
import re
import struct
import sys
from dataclasses import dataclass, field
from pathlib import Path

READER_NAME = "extract_oib.py"
READER_VERSION = "1.0.0"
MAX_FILE_BYTES = 4 * 1024 ** 3
MAX_STREAM_BYTES = 1024 ** 3
MAX_INI_BYTES = 16 * 1024 * 1024
MAX_DIRECTORY_ENTRIES = 1_000_000

CFB_SIGNATURE = bytes.fromhex("d0cf11e0a1b11ae1")
HEADER_BYTES = 512
DIFAT_IN_HEADER = 109
MAXREGSECT = 0xFFFFFFFA
DIFSECT = 0xFFFFFFFC
FATSECT = 0xFFFFFFFD
ENDOFCHAIN = 0xFFFFFFFE
FREESECT = 0xFFFFFFFF
NOSTREAM = 0xFFFFFFFF
ENTRY_BYTES = 128
ENTRY_TYPES = {0: "unused", 1: "storage", 2: "stream", 5: "root"}

OIB_INFO_STREAM = "OibInfo.txt"
PLANE_NAME = re.compile(r"s_((?:[A-Z]\d{3})+)\.tif", re.IGNORECASE)
PLANE_TOKEN = re.compile(r"([A-Z])(\d{3})", re.IGNORECASE)
# Axis letters FluoView uses in plane file names and AxisCode values.
PLANE_AXES = {"C": "c", "Z": "z", "T": "t", "L": "l"}
UNSUPPORTED_AXES = {"A": "angle", "P": "point", "Q": "unknown"}
PLAIN_NUMBER = re.compile(r"[-+]?(\d+(\.\d*)?|\.\d+)([eE][-+]?\d+)?")
# Seen in the FV1000 sample: "0,207.0" for 0.207 (locale decimal comma, then ".0").
DECIMAL_COMMA_NUMBER = re.compile(r"([-+]?\d+),(\d+)\.0")


class OibError(ValueError):
    """Invalid container, unsupported variant or inconsistent OIB content."""


def read_exact(source, size):
    """Read exactly ``size`` bytes from a binary file object or raise OibError.

    Examples
    --------
    >>> read_exact(io.BytesIO(b"abc"), 2)
    b'ab'
    """
    data = source.read(size)
    if len(data) != size:
        raise OibError("Unexpected end of file")
    return data


# ----------------------------------------------------------------------------
# Compound File Binary (OLE2) container
# ----------------------------------------------------------------------------

@dataclass(frozen=True)
class DirectoryEntry:
    """One directory entry of the compound file."""

    index: int
    name: str
    kind: str
    color: int
    left: int
    right: int
    child: int
    start: int
    size: int
    path: str = ""


@dataclass
class ContainerCheck:
    """Accounting produced while validating the container."""

    sector_owner: list = field(default_factory=list)
    mini_sector_owner: list = field(default_factory=list)
    unreferenced_allocated_sectors: int = 0
    free_sectors: int = 0


class CompoundFile:
    """Validated reader for an OLE2 / Compound File Binary container.

    Parameters
    ----------
    source : binary file object
        Seekable, opened in binary mode; it stays owned by the caller.
    max_bytes : int, default MAX_FILE_BYTES
        Files larger than this are refused.

    Raises
    ------
    OibError
        Wrong signature, unsupported header values, chains that loop, leave
        the file or overlap, an inconsistent directory tree or stream sizes.

    Examples
    --------
    >>> CompoundFile(io.BytesIO(b"not an OLE2 file" * 64))
    Traceback (most recent call last):
    ...
    extract_oib.OibError: Not an OLE2 compound file (wrong signature)
    """

    def __init__(self, source, max_bytes=MAX_FILE_BYTES):
        self.source = source
        source.seek(0, os.SEEK_END)
        self.file_size = source.tell()
        if self.file_size > max_bytes:
            raise OibError(f"File has {self.file_size} bytes, above the {max_bytes}-byte limit")
        source.seek(0)
        header = source.read(HEADER_BYTES)
        if len(header) < 8 or header[:8] != CFB_SIGNATURE:
            raise OibError("Not an OLE2 compound file (wrong signature)")
        if len(header) < HEADER_BYTES:
            raise OibError("Truncated compound-file header")
        self._parse_header(header)
        self.check = ContainerCheck(sector_owner=[None] * self.sector_count)
        self.fat = self._read_fat()
        self.directory = self._read_directory()
        self.minifat, self.mini_stream = self._read_mini_stream()
        self._assign_stream_sectors()
        self.check.free_sectors = sum(
            1 for sector in range(self.sector_count) if self.fat[sector] == FREESECT)
        self.check.unreferenced_allocated_sectors = sum(
            1 for sector in range(self.sector_count)
            if self.check.sector_owner[sector] is None and self.fat[sector] != FREESECT)

    # -- header ---------------------------------------------------------
    def _parse_header(self, header):
        (minor, major, byte_order, sector_shift, mini_shift) = struct.unpack_from("<5H", header, 24)
        (dir_sectors, fat_sectors, first_dir, _transaction, mini_cutoff,
         first_minifat, minifat_sectors, first_difat, difat_sectors) = struct.unpack_from(
            "<9I", header, 40)
        if byte_order != 0xFFFE:
            raise OibError(f"Unsupported byte-order mark 0x{byte_order:04X}")
        if (major, sector_shift) not in {(3, 9), (4, 12)}:
            raise OibError(
                f"Unsupported compound-file version {major} with sector shift {sector_shift}")
        if mini_shift != 6 or mini_cutoff != 4096:
            raise OibError("Unsupported mini-sector size or mini-stream cutoff")
        if major == 3 and dir_sectors != 0:
            raise OibError("Version 3 header must declare zero directory sectors")
        self.major_version = major
        self.minor_version = minor
        self.sector_size = 1 << sector_shift
        self.mini_sector_size = 1 << mini_shift
        self.mini_cutoff = mini_cutoff
        self.header_dir_sectors = dir_sectors
        self.fat_sector_count = fat_sectors
        self.first_dir_sector = first_dir
        self.first_minifat_sector = first_minifat
        self.minifat_sector_count = minifat_sectors
        self.first_difat_sector = first_difat
        self.difat_sector_count = difat_sectors
        self.header_difat = list(struct.unpack_from(f"<{DIFAT_IN_HEADER}I", header, 76))
        if self.file_size < 2 * self.sector_size:
            raise OibError("File too short for a compound file with this sector size")
        if major == 4:
            # Version 4 reserves a whole 4096-byte sector for the header.
            self.source.seek(HEADER_BYTES)
            padding = read_exact(self.source, self.sector_size - HEADER_BYTES)
            if padding.count(0) != len(padding):
                raise OibError("Version 4 header sector padding is not zero")
        self.sector_count = math.ceil((self.file_size - self.sector_size) / self.sector_size)

    def read_sector(self, sector):
        """Return the bytes of one regular sector (the last one may be short)."""
        if not 0 <= sector < self.sector_count:
            raise OibError(f"Sector {sector} is outside the file ({self.sector_count} sectors)")
        self.source.seek((sector + 1) * self.sector_size)
        return self.source.read(self.sector_size)

    def _claim(self, sector, owner):
        if not 0 <= sector < self.sector_count:
            raise OibError(f"{owner}: sector {sector} is outside the file")
        previous = self.check.sector_owner[sector]
        if previous is not None:
            raise OibError(f"Sector {sector} is used by both {previous!r} and {owner!r}")
        self.check.sector_owner[sector] = owner

    # -- FAT and DIFAT --------------------------------------------------
    def _read_fat(self):
        per_sector = self.sector_size // 4
        fat_sectors = [s for s in self.header_difat[:self.fat_sector_count]]
        if any(s != FREESECT for s in self.header_difat[self.fat_sector_count:]):
            raise OibError("Header DIFAT lists more FAT sectors than declared")
        difat_sector = self.first_difat_sector
        seen_difat = []
        while len(fat_sectors) < self.fat_sector_count:
            if difat_sector > MAXREGSECT:
                raise OibError("DIFAT chain ends before all FAT sectors are listed")
            if difat_sector in seen_difat:
                raise OibError("DIFAT chain loops")
            seen_difat.append(difat_sector)
            self._claim(difat_sector, "DIFAT")
            values = struct.unpack(f"<{per_sector}I", self._full_sector(difat_sector))
            needed = self.fat_sector_count - len(fat_sectors)
            fat_sectors.extend(values[:min(needed, per_sector - 1)])
            difat_sector = values[-1]
        if len(seen_difat) != self.difat_sector_count:
            raise OibError(f"Header declares {self.difat_sector_count} DIFAT sectors, "
                           f"chain has {len(seen_difat)}")
        if self.difat_sector_count == 0 and self.first_difat_sector != ENDOFCHAIN:
            raise OibError("First DIFAT sector set although no DIFAT sector is declared")
        fat = []
        for sector in fat_sectors:
            self._claim(sector, "FAT")
            fat.extend(struct.unpack(f"<{per_sector}I", self._full_sector(sector)))
        if len(fat) < self.sector_count:
            raise OibError("FAT is too small for the file size")
        for sector in fat_sectors:
            if fat[sector] != FATSECT:
                raise OibError(f"FAT sector {sector} is not marked as FAT in the FAT")
        for sector in seen_difat:
            if fat[sector] != DIFSECT:
                raise OibError(f"DIFAT sector {sector} is not marked as DIFAT in the FAT")
        self.fat_sectors = fat_sectors
        self.difat_sectors = seen_difat
        return fat

    def _full_sector(self, sector):
        data = self.read_sector(sector)
        if len(data) != self.sector_size:
            raise OibError(f"Sector {sector} is truncated")
        return data

    def chain(self, start, owner, table=None, limit=None):
        """Follow a sector chain, refusing loops, out-of-range and special values.

        Parameters
        ----------
        start : int
            First sector (ENDOFCHAIN for an empty chain).
        owner : str
            Name used in error messages.
        table : list of int, optional
            Allocation table to follow; the FAT by default.
        limit : int, optional
            Number of valid sector indices; ``sector_count`` by default.
        """
        table = self.fat if table is None else table
        limit = self.sector_count if limit is None else limit
        sectors = []
        seen = set()
        current = start
        while current != ENDOFCHAIN:
            if current > MAXREGSECT:
                raise OibError(f"{owner}: chain hits special value 0x{current:08X}")
            if current >= limit or current >= len(table):
                raise OibError(f"{owner}: sector {current} is outside the file")
            if current in seen:
                raise OibError(f"{owner}: sector chain loops at sector {current}")
            seen.add(current)
            sectors.append(current)
            current = table[current]
        return sectors

    # -- directory ------------------------------------------------------
    def _read_directory(self):
        sectors = self.chain(self.first_dir_sector, "directory")
        if not sectors:
            raise OibError("Empty directory chain")
        if self.major_version == 4 and len(sectors) != self.header_dir_sectors:
            raise OibError(f"Header declares {self.header_dir_sectors} directory sectors, "
                           f"chain has {len(sectors)}")
        for sector in sectors:
            self._claim(sector, "directory")
        raw = b"".join(self._full_sector(s) for s in sectors)
        count = len(raw) // ENTRY_BYTES
        if count > MAX_DIRECTORY_ENTRIES:
            raise OibError("Too many directory entries")
        entries = []
        for index in range(count):
            entries.append(self._parse_entry(index, raw[index * ENTRY_BYTES:(index + 1) * ENTRY_BYTES]))
        if entries[0].kind != "root":
            raise OibError("First directory entry is not the root entry")
        return self._walk_tree(entries)

    def _parse_entry(self, index, raw):
        name_bytes, = struct.unpack_from("<H", raw, 64)
        kind_code, color = raw[66], raw[67]
        left, right, child = struct.unpack_from("<3I", raw, 68)
        start, size_low, size_high = struct.unpack_from("<3I", raw, 116)
        if kind_code not in ENTRY_TYPES:
            raise OibError(f"Directory entry {index} has unsupported type {kind_code}")
        kind = ENTRY_TYPES[kind_code]
        if kind == "unused":
            return DirectoryEntry(index, "", kind, color, left, right, child, start, 0)
        if name_bytes < 2 or name_bytes > 64 or name_bytes % 2:
            raise OibError(f"Directory entry {index} has an invalid name length {name_bytes}")
        if raw[name_bytes - 2:name_bytes] != b"\0\0":
            raise OibError(f"Directory entry {index} name is not null-terminated")
        name = raw[:name_bytes - 2].decode("utf-16-le")
        if not name or "/" in name or "\0" in name:
            raise OibError(f"Directory entry {index} has an unusable name {name!r}")
        if color not in (0, 1):
            raise OibError(f"Directory entry {index} has an invalid colour {color}")
        # Version 3 writers may leave garbage in the high size word; ignore it there.
        size = size_low if self.major_version == 3 else size_low | (size_high << 32)
        if kind == "storage" and (start not in (0, ENDOFCHAIN) or size):
            raise OibError(f"Storage entry {name!r} carries stream data")
        if size > MAX_STREAM_BYTES:
            raise OibError(f"Stream {name!r} is larger than the reader limit")
        return DirectoryEntry(index, name, kind, color, left, right, child, start, size)

    def _walk_tree(self, entries):
        """Visit the red-black sibling trees from the root; each entry exactly once."""
        count = len(entries)
        visited = {0}
        root = entries[0]
        result = [root]
        if root.left != NOSTREAM or root.right != NOSTREAM:
            raise OibError("Root entry must not have siblings")
        todo = [(root.child, "")]
        while todo:
            index, parent_path = todo.pop()
            if index == NOSTREAM:
                continue
            if index >= count:
                raise OibError(f"Directory link to missing entry {index}")
            if index in visited:
                raise OibError(f"Directory tree visits entry {index} twice (loop or shared node)")
            visited.add(index)
            entry = entries[index]
            if entry.kind in ("unused", "root"):
                raise OibError(f"Directory tree links to a {entry.kind} entry {index}")
            path = f"{parent_path}/{entry.name}" if parent_path else entry.name
            entry = DirectoryEntry(**{**entry.__dict__, "path": path})
            result.append(entry)
            todo.append((entry.left, parent_path))
            todo.append((entry.right, parent_path))
            if entry.kind == "storage":
                todo.append((entry.child, path))
            elif entry.child != NOSTREAM:
                raise OibError(f"Stream entry {entry.name!r} has a child")
        unreachable = [e.index for e in entries if e.kind != "unused" and e.index not in visited]
        if unreachable:
            raise OibError(f"Directory entries not reachable from the root: {unreachable}")
        paths = [e.path for e in result[1:]]
        lowered = [p.upper() for p in paths]
        if len(set(lowered)) != len(lowered):
            raise OibError("Duplicate names in one storage")
        return result

    # -- mini stream ----------------------------------------------------
    def _read_mini_stream(self):
        root = self.directory[0]
        minifat_sectors = self.chain(self.first_minifat_sector, "MiniFAT")
        if len(minifat_sectors) != self.minifat_sector_count:
            raise OibError(f"Header declares {self.minifat_sector_count} MiniFAT sectors, "
                           f"chain has {len(minifat_sectors)}")
        minifat = []
        for sector in minifat_sectors:
            self._claim(sector, "MiniFAT")
            minifat.extend(struct.unpack(f"<{self.sector_size // 4}I", self._full_sector(sector)))
        mini_sectors = self.chain(root.start, "mini stream")
        if len(mini_sectors) != math.ceil(root.size / self.sector_size):
            raise OibError("Mini stream chain length does not match the root entry size")
        for sector in mini_sectors:
            self._claim(sector, "mini stream")
        mini_stream = self._join(mini_sectors, root.size, "mini stream")
        self.check.mini_sector_owner = [None] * (root.size // self.mini_sector_size)
        return minifat, mini_stream

    def _join(self, sectors, size, owner):
        data = b"".join(self.read_sector(s) for s in sectors)
        if len(data) < size:
            raise OibError(f"{owner}: data is truncated")
        return data[:size]

    def _assign_stream_sectors(self):
        self._stream_sectors = {}
        for entry in self.directory[1:]:
            if entry.kind != "stream":
                continue
            if entry.size < self.mini_cutoff:
                sectors = self.chain(entry.start, entry.path, self.minifat,
                                     len(self.check.mini_sector_owner))
                if len(sectors) != math.ceil(entry.size / self.mini_sector_size):
                    raise OibError(f"{entry.path}: mini chain length does not match its size")
                for sector in sectors:
                    previous = self.check.mini_sector_owner[sector]
                    if previous is not None:
                        raise OibError(f"Mini sector {sector} used by {previous!r} and {entry.path!r}")
                    self.check.mini_sector_owner[sector] = entry.path
            else:
                sectors = self.chain(entry.start, entry.path)
                if len(sectors) != math.ceil(entry.size / self.sector_size):
                    raise OibError(f"{entry.path}: chain length does not match its size")
                for sector in sectors:
                    self._claim(sector, entry.path)
            self._stream_sectors[entry.path] = sectors

    # -- public access --------------------------------------------------
    def streams(self):
        """Return ``{path: DirectoryEntry}`` for every stream, paths joined with '/'."""
        return {e.path: e for e in self.directory[1:] if e.kind == "stream"}

    def stream_sectors(self, path):
        """Return the list of (mini)sector numbers holding stream ``path``."""
        return list(self._stream_sectors[path])

    def read_stream(self, path):
        """Return the full content of stream ``path`` as bytes."""
        entry = self.streams().get(path)
        if entry is None:
            raise OibError(f"Stream {path!r} is absent")
        sectors = self._stream_sectors[path]
        if entry.size < self.mini_cutoff:
            size = self.mini_sector_size
            data = b"".join(self.mini_stream[s * size:(s + 1) * size] for s in sectors)
        else:
            data = self._join(sectors, entry.size, path)
        if len(data) < entry.size:
            raise OibError(f"{path}: data is truncated")
        return data[:entry.size]

    def summary(self):
        """Return a JSON-ready description of the container structure."""
        return {
            "cfb_major_version": self.major_version,
            "cfb_minor_version": self.minor_version,
            "sector_size": self.sector_size,
            "mini_sector_size": self.mini_sector_size,
            "mini_stream_cutoff": self.mini_cutoff,
            "sectors": self.sector_count,
            "fat_sectors": len(self.fat_sectors),
            "difat_sectors": len(self.difat_sectors),
            "directory_entries_used": len(self.directory),
            "free_sectors": self.check.free_sectors,
            "unreferenced_allocated_sectors": self.check.unreferenced_allocated_sectors,
        }


# ----------------------------------------------------------------------------
# INI text (OibInfo.txt, .oif, .pty, .roi, .lut)
# ----------------------------------------------------------------------------

def decode_ini(raw):
    """Decode a FluoView INI stream (UTF-16LE with BOM).

    Examples
    --------
    >>> decode_ini(b"\\xff\\xfe[\\x00A\\x00]\\x00")
    '[A]'
    """
    if len(raw) > MAX_INI_BYTES:
        raise OibError("INI text is larger than the reader limit")
    if not raw.startswith(b"\xff\xfe") or len(raw) % 2:
        raise OibError("Expected UTF-16LE INI text with a byte-order mark")
    try:
        return raw[2:].decode("utf-16-le")
    except UnicodeDecodeError as error:
        raise OibError(f"INI text is not valid UTF-16LE: {error}") from error


def parse_ini(text):
    """Parse FluoView INI text into ``{section: {key: raw value}}``.

    Values keep their original text (quotes included); keys keep their case
    and inner spaces. Lines before the first section, blank lines and lines
    without ``=`` inside a section body are refused, except for blank lines.

    Parameters
    ----------
    text : str
        Decoded INI text.

    Returns
    -------
    dict of dict of str

    Raises
    ------
    OibError
        On text outside a section, a line without ``=`` or a repeated key.

    Examples
    --------
    >>> parse_ini('[Axis 0 Parameters Common]\\r\\nAxisCode="X"\\r\\nMaxSize=1024\\r\\n')
    {'Axis 0 Parameters Common': {'AxisCode': '"X"', 'MaxSize': '1024'}}
    """
    sections = {}
    current = None
    for number, line in enumerate(text.splitlines(), start=1):
        if not line.strip():
            continue
        if line.startswith("[") and line.rstrip().endswith("]"):
            name = line.strip()[1:-1]
            if name in sections:
                raise OibError(f"INI section [{name}] repeated at line {number}")
            current = sections[name] = {}
            continue
        if current is None or "=" not in line:
            raise OibError(f"Unexpected INI line {number}: {line[:60]!r}")
        key, _, value = line.partition("=")
        if key in current:
            raise OibError(f"INI key {key!r} repeated at line {number}")
        current[key] = value
    return sections


def unquote(value):
    """Strip one pair of surrounding double quotes.

    Examples
    --------
    >>> unquote('"um"'), unquote('1024')
    ('um', '1024')
    """
    if len(value) >= 2 and value[0] == value[-1] == '"':
        return value[1:-1]
    return value


def parse_ini_number(raw):
    """Parse a numeric INI value, recognising the FluoView decimal-comma form.

    Parameters
    ----------
    raw : str
        Value as stored, optionally quoted.

    Returns
    -------
    (float, str)
        The value and how it was written: ``"plain"`` or ``"decimal_comma"``
        (``0,207.0`` means 0.207: locale decimal comma followed by ``.0``).

    Raises
    ------
    OibError
        If the text is neither form.

    Examples
    --------
    >>> parse_ini_number("0,207.0")
    (0.207, 'decimal_comma')
    >>> parse_ini_number('"-1530410.0"')
    (-1530410.0, 'plain')
    """
    text = unquote(raw.strip())
    if PLAIN_NUMBER.fullmatch(text):
        return float(text), "plain"
    match = DECIMAL_COMMA_NUMBER.fullmatch(text)
    if match:
        return float(f"{match.group(1)}.{match.group(2)}"), "decimal_comma"
    raise OibError(f"Not a number: {raw!r}")


def ini_get(ini, section, key, required=True):
    """Return the unquoted value of ``[section] key`` or None when optional."""
    value = ini.get(section, {}).get(key)
    if value is None:
        if required:
            raise OibError(f"INI is missing [{section}] {key}")
        return None
    return unquote(value)


def ini_int(ini, section, key, required=True):
    """Return an integer INI value."""
    value = ini_get(ini, section, key, required)
    if value is None:
        return None
    try:
        return int(value)
    except ValueError as error:
        raise OibError(f"[{section}] {key} is not an integer: {value!r}") from error


def find_decimal_comma_values(ini):
    """List every value written in the decimal-comma form (section, key, raw, value).

    Examples
    --------
    >>> find_decimal_comma_values({"S": {"K": "0,207.0", "J": "1.0"}})
    [{'section': 'S', 'key': 'K', 'raw': '0,207.0', 'value': 0.207}]
    """
    found = []
    for section, values in ini.items():
        for key, raw in values.items():
            if DECIMAL_COMMA_NUMBER.fullmatch(unquote(raw.strip())):
                found.append({"section": section, "key": key, "raw": raw,
                              "value": parse_ini_number(raw)[0]})
    return found


# ----------------------------------------------------------------------------
# Minimal classic TIFF decoder
# ----------------------------------------------------------------------------

TIFF_TYPES = {1: ("B", 1), 2: ("s", 1), 3: ("H", 2), 4: ("I", 4), 5: ("II", 8)}


@dataclass(frozen=True)
class TiffPlane:
    """One decoded TIFF plane: little-endian samples plus header facts."""

    width: int
    height: int
    bits: int
    byte_order: str
    samples_le: bytes
    tags: dict

    @property
    def dtype(self):
        """NumPy-style dtype string of ``samples_le``."""
        return "|u1" if self.bits == 8 else "<u2"


def _tiff_values(data, prefix, entry_offset):
    tag, type_code, count = struct.unpack_from(prefix + "HHI", data, entry_offset)
    if type_code not in TIFF_TYPES:
        return tag, None
    fmt, size = TIFF_TYPES[type_code]
    total = size * count
    if total <= 4:
        value_offset = entry_offset + 8
    else:
        value_offset, = struct.unpack_from(prefix + "I", data, entry_offset + 8)
    if value_offset + total > len(data):
        raise OibError(f"TIFF tag {tag} points outside the stream")
    raw = data[value_offset:value_offset + total]
    if type_code == 2:
        return tag, raw.split(b"\0", 1)[0].decode("latin-1")
    values = struct.unpack(prefix + fmt * count, raw)
    if type_code == 5:
        values = tuple(zip(values[0::2], values[1::2]))
    return tag, values


def decode_tiff(data):
    """Decode a classic, single-image, uncompressed 8/16-bit grayscale TIFF.

    Parameters
    ----------
    data : bytes
        Complete TIFF file content.

    Returns
    -------
    TiffPlane
        Samples in row-major order, converted to little-endian.

    Raises
    ------
    OibError
        BigTIFF, compression, tiles, several samples per pixel, other bit
        depths, signed/float samples, several images or inconsistent strips.

    Examples
    --------
    >>> tiny = (b"II*\\x00\\x08\\x00\\x00\\x00\\x05\\x00"
    ...         + struct.pack("<HHII", 256, 3, 1, 2) + struct.pack("<HHII", 257, 3, 1, 1)
    ...         + struct.pack("<HHII", 258, 3, 1, 8) + struct.pack("<HHII", 273, 4, 1, 74)
    ...         + struct.pack("<HHII", 279, 4, 1, 2) + b"\\x00\\x00\\x00\\x00" + b"\\x07\\x09")
    >>> plane = decode_tiff(tiny)
    >>> (plane.width, plane.height, plane.bits, plane.samples_le)
    (2, 1, 8, b'\\x07\\t')
    """
    if len(data) < 8:
        raise OibError("TIFF stream is too short")
    if data[:4] == b"II*\0":
        prefix, order = "<", "little"
    elif data[:4] == b"MM\0*":
        prefix, order = ">", "big"
    elif data[:4] in (b"II+\0", b"MM\0+"):
        raise OibError("BigTIFF plane streams are unsupported")
    else:
        raise OibError("Plane stream is not a TIFF file")
    ifd, = struct.unpack_from(prefix + "I", data, 4)
    if ifd + 2 > len(data):
        raise OibError("TIFF IFD offset is outside the stream")
    count, = struct.unpack_from(prefix + "H", data, ifd)
    if ifd + 2 + 12 * count + 4 > len(data):
        raise OibError("TIFF IFD is truncated")
    tags = {}
    for index in range(count):
        tag, values = _tiff_values(data, prefix, ifd + 2 + 12 * index)
        if values is not None:
            tags[tag] = values
    next_ifd, = struct.unpack_from(prefix + "I", data, ifd + 2 + 12 * count)
    if next_ifd:
        raise OibError("Multi-image TIFF plane streams are unsupported")

    def one(tag, default=None):
        value = tags.get(tag)
        if value is None:
            if default is None:
                raise OibError(f"TIFF tag {tag} is missing")
            return default
        if len(value) != 1:
            raise OibError(f"TIFF tag {tag} has {len(value)} values, expected one")
        return value[0]

    width, height = one(256), one(257)
    bits = one(258, 1)
    compression = one(259, 1)
    if compression != 1:
        raise OibError(f"Compressed TIFF planes (compression={compression}) are unsupported")
    if 322 in tags or 324 in tags:
        raise OibError("Tiled TIFF planes are unsupported")
    if one(277, 1) != 1:
        raise OibError("Only single-sample (grayscale) TIFF planes are supported")
    if one(262, 1) not in (0, 1):
        raise OibError("Only grayscale photometric interpretations are supported")
    if one(339, 1) != 1:
        raise OibError("Only unsigned integer TIFF samples are supported")
    if bits not in (8, 16):
        raise OibError(f"Unsupported TIFF bit depth {bits}")
    if one(284, 1) != 1:
        raise OibError("Unsupported TIFF planar configuration")
    if one(266, 1) != 1:
        raise OibError("Unsupported TIFF fill order")
    if width <= 0 or height <= 0:
        raise OibError("TIFF plane has zero size")
    offsets, counts = tags.get(273), tags.get(279)
    if not offsets or not counts or len(offsets) != len(counts):
        raise OibError("TIFF strip offsets and byte counts are missing or disagree")
    rows_per_strip = one(278, height)
    if len(offsets) != math.ceil(height / min(rows_per_strip, height)):
        raise OibError("TIFF strip count does not match RowsPerStrip")
    sample_bytes = bits // 8
    expected = width * height * sample_bytes
    if sum(counts) != expected:
        raise OibError(f"TIFF strips hold {sum(counts)} bytes, expected {expected}")
    chunks = []
    for offset, size in zip(offsets, counts):
        if offset + size > len(data):
            raise OibError("TIFF strip points outside the stream")
        chunks.append(data[offset:offset + size])
    samples = b"".join(chunks)
    if sample_bytes == 2 and order == "big":
        swapped = bytearray(len(samples))
        swapped[0::2] = samples[1::2]
        swapped[1::2] = samples[0::2]
        samples = bytes(swapped)
    return TiffPlane(width, height, bits, order, samples, tags)


# ----------------------------------------------------------------------------
# OIB layer
# ----------------------------------------------------------------------------

@dataclass(frozen=True)
class PlaneRef:
    """Where one XY plane lives and which C/Z/T/L indices (0-based) it has."""

    indices: dict
    stream: str
    original_name: str
    pty_stream: str | None


class OibFile:
    """Validated view of an .oib file.

    Parameters
    ----------
    source : binary file object
        Seekable binary stream of the .oib file.
    max_bytes : int, default MAX_FILE_BYTES

    Examples
    --------
    >>> OibFile(io.BytesIO(b"\\x00" * 1024))
    Traceback (most recent call last):
    ...
    extract_oib.OibError: Not an OLE2 compound file (wrong signature)
    """

    def __init__(self, source, max_bytes=MAX_FILE_BYTES):
        self.container = CompoundFile(source, max_bytes)
        streams = self.container.streams()
        if OIB_INFO_STREAM not in streams:
            raise OibError("OLE2 file without an OibInfo.txt stream: not an Olympus .oib")
        self.info_raw = self.container.read_stream(OIB_INFO_STREAM)
        self.info = parse_ini(decode_ini(self.info_raw))
        save = self.info.get("OibSaveInfo")
        if save is None:
            raise OibError("OibInfo.txt has no [OibSaveInfo] section")
        compression = unquote(save.get("Compression", "None"))
        if compression != "None":
            raise OibError(f"OIB stream compression {compression!r} is unsupported")
        self.names = self._name_map(save, streams)
        main = unquote(save.get("MainFileName", ""))
        if main not in streams:
            raise OibError(f"Main OIF stream {main!r} is absent")
        self.main_stream = main
        self.main_raw = self.container.read_stream(main)
        self.ini = parse_ini(decode_ini(self.main_raw))
        if ini_get(self.ini, "File Info", "FileFormat", False) not in (None, "Olympus Image Format"):
            raise OibError("Main INI is not an Olympus Image Format header")
        self.sizes, self.axis_order = self._sizes()
        self.pixel = self._pixel()
        self.planes = self._planes(streams)

    @staticmethod
    def _name_map(save, streams):
        names = {}
        reserved = {"Version", "Name", "MainFileName", "ThumbFolderName", "ThumbFileName",
                    "FileCount", "FolderCount", "Compression", "Value1", "Value2", "Value3",
                    "String1", "String2", "String3"}
        storages = {path.split("/")[0] for path in streams if "/" in path}
        for key, value in save.items():
            if key in reserved:
                continue
            if not re.fullmatch(r"(Stream|Storage)\d+", key):
                raise OibError(f"Unexpected OibInfo.txt key {key!r}")
            target = unquote(value)
            folder, _, base = target.rpartition("/")
            if key.startswith("Storage"):
                if key not in storages:
                    raise OibError(f"OibInfo.txt names a missing storage {key!r}")
                names[key] = target
                continue
            path = f"{folder}/{key}" if folder else key
            if path not in streams:
                raise OibError(f"OibInfo.txt names a missing stream {path!r}")
            names[path] = base
        unmapped = sorted(p for p in streams if p != OIB_INFO_STREAM and p not in names)
        if unmapped:
            raise OibError(f"Streams without an original file name: {unmapped}")
        file_count = save.get("FileCount")
        if file_count is not None and int(unquote(file_count)) != sum(
                1 for p in names if not p.startswith("Storage") or "/" in p):
            raise OibError("OibInfo.txt FileCount does not match the mapped streams")
        return names

    def _axes(self):
        axes = {}
        for section in self.ini:
            match = re.fullmatch(r"Axis (\d+) Parameters Common", section)
            if match:
                code = ini_get(self.ini, section, "AxisCode")
                if code in axes:
                    raise OibError(f"Axis code {code!r} appears twice")
                axes[code] = section
        return axes

    def _sizes(self):
        axes = self._axes()
        for code in ("X", "Y"):
            if code not in axes:
                raise OibError(f"INI has no {code} axis")
        sizes = {}
        for code, section in axes.items():
            size = ini_int(self.ini, section, "MaxSize")
            if size < 0:
                raise OibError(f"Negative MaxSize on axis {code}")
            sizes[code] = max(size, 1)
            if code in UNSUPPORTED_AXES and size > 1:
                raise OibError(f"{UNSUPPORTED_AXES[code]} axis with {size} positions is unsupported")
        order = ini_get(self.ini, "Axis Parameter Common", "AxisOrder", False)
        return sizes, order

    def _pixel(self):
        section = "Reference Image Parameter"
        depth = ini_int(self.ini, section, "ImageDepth")
        if depth not in (1, 2):
            raise OibError(f"Unsupported ImageDepth {depth} bytes")
        width = ini_int(self.ini, section, "ImageWidth")
        height = ini_int(self.ini, section, "ImageHeight")
        if (width, height) != (self.sizes["X"], self.sizes["Y"]):
            raise OibError("Image size and X/Y axis sizes disagree in the INI")
        return {"width": width, "height": height, "bits_allocated": depth * 8,
                "valid_bits": ini_int(self.ini, section, "ValidBitCounts", False),
                "dtype": "|u1" if depth == 1 else "<u2"}

    def _planes(self, streams):
        planes = []
        pty_by_name = {name: path for path, name in self.names.items()
                       if name.lower().endswith(".pty")}
        letters_seen = None
        for path, name in sorted(self.names.items(), key=lambda item: item[1]):
            if not name.lower().endswith(".tif") or path not in streams:
                continue
            match = PLANE_NAME.fullmatch(name)
            if not match:
                raise OibError(f"TIFF stream with an unrecognised name {name!r}")
            indices = {}
            for letter, number in PLANE_TOKEN.findall(match.group(1)):
                letter = letter.upper()
                if letter not in PLANE_AXES or PLANE_AXES[letter] in indices:
                    raise OibError(f"Unsupported or repeated axis {letter!r} in {name!r}")
                index = int(number) - 1
                if not 0 <= index < self.sizes.get(letter, 1):
                    raise OibError(f"{name!r}: {letter} index outside the INI size")
                indices[PLANE_AXES[letter]] = index
            if letters_seen is None:
                letters_seen = set(indices)
            elif set(indices) != letters_seen:
                raise OibError("Plane file names use different axis sets")
            pty = pty_by_name.get(name[:-4] + ".pty")
            planes.append((indices, path, name, pty))
        if not planes:
            raise OibError("No TIFF plane streams found")
        for letter, axis in PLANE_AXES.items():
            if self.sizes.get(letter, 1) > 1 and axis not in letters_seen:
                raise OibError(f"Axis {letter} has several positions but no plane index")
        self.plane_axes = ["c", "z", "t"] + (["l"] if self.sizes.get("L", 1) > 1 else [])
        expected = 1
        for letter, axis in PLANE_AXES.items():
            if axis in self.plane_axes:
                expected *= self.sizes.get(letter, 1)
        result = []
        for indices, path, name, pty in planes:
            full = {axis: indices.get(axis, 0) for axis in self.plane_axes}
            result.append(PlaneRef(full, path, name, pty))
        keys = {tuple(p.indices.values()) for p in result}
        if len(keys) != len(result) or len(result) != expected:
            raise OibError(f"Found {len(result)} distinct TIFF planes, INI dimensions need {expected}")
        result.sort(key=lambda p: tuple(p.indices[a] for a in ("t", "z", "c", "l") if a in p.indices))
        return result

    # -- metadata -------------------------------------------------------
    def read_plane(self, plane):
        """Decode one plane and check it against the INI dimensions and depth."""
        tiff = decode_tiff(self.container.read_stream(plane.stream))
        if (tiff.width, tiff.height) != (self.pixel["width"], self.pixel["height"]):
            raise OibError(f"{plane.original_name}: TIFF size differs from the INI")
        if tiff.bits != self.pixel["bits_allocated"]:
            raise OibError(f"{plane.original_name}: TIFF bit depth differs from the INI")
        return tiff

    def plane_positions(self, plane):
        """Return stage positions stored in the plane's .pty side stream."""
        if plane.pty_stream is None:
            return {}
        pty = parse_ini(decode_ini(self.container.read_stream(plane.pty_stream)))
        positions = {}
        for section in pty:
            match = re.fullmatch(r"Axis (\d+) Parameters", section)
            if not match:
                continue
            common = self.ini.get(f"Axis {match.group(1)} Parameters Common", {})
            code = unquote(common.get("AxisCode", ""))
            if code in ("Z", "T") and "AbsPositionValue" in pty[section]:
                positions[code.lower()] = {
                    "value": parse_ini_number(pty[section]["AbsPositionValue"])[0],
                    "unit": ini_get(pty, section, "AbsPositionUnitName", False)}
        return positions

    def summary(self):
        """Return the acquisition description used by ``inspect`` and ``metadata.json``."""
        return summarize_ini(self.ini) | {
            "oib_save_info_version": unquote(self.info["OibSaveInfo"].get("Version", "")),
            "plane_count": len(self.planes),
            "plane_axes": self.plane_axes,
            "pixel": self.pixel,
        }


def _axis_physical(ini, section):
    start_raw = ini.get(section, {}).get("StartPosition")
    end_raw = ini.get(section, {}).get("EndPosition")
    info = {"unit": ini_get(ini, section, "UnitName", False),
            "max_size": ini_int(ini, section, "MaxSize")}
    if start_raw is not None and end_raw is not None:
        info["start"] = parse_ini_number(start_raw)[0]
        info["end"] = parse_ini_number(end_raw)[0]
        if info["max_size"] > 1:
            info["step_from_span"] = (info["end"] - info["start"]) / (info["max_size"] - 1)
    if "Interval" in ini.get(section, {}):
        info["interval"] = parse_ini_number(ini[section]["Interval"])[0]
    return info


def summarize_ini(ini):
    """Map the main OIF INI to dimensions, units, physical sizes and channels.

    Parameters
    ----------
    ini : dict
        Output of :func:`parse_ini` for the main .oif header.

    Returns
    -------
    dict
        JSON-ready summary. Pixel size comes from ``[Reference Image
        Parameter] WidthConvertValue/HeightConvertValue``; the axis span
        ``(EndPosition - StartPosition) / (MaxSize - 1)`` is given as a cross-check.

    Examples
    --------
    >>> ini = parse_ini("[Axis 0 Parameters Common]\\nAxisCode=\\"X\\"\\nMaxSize=3\\n"
    ...                 "StartPosition=0.0\\nEndPosition=0,4.0\\nUnitName=\\"um\\"\\n")
    >>> summarize_ini(ini)["axes"]["X"]["step_from_span"]
    0.2
    """
    axes = {}
    for section in ini:
        if re.fullmatch(r"Axis \d+ Parameters Common", section):
            axes[ini_get(ini, section, "AxisCode")] = _axis_physical(ini, section)
    sizes = {code: max(info["max_size"], 1) for code, info in axes.items()}
    reference = "Reference Image Parameter"
    physical = {}
    for axis, key, unit_key in (("x", "WidthConvertValue", "WidthUnit"),
                                ("y", "HeightConvertValue", "HeightUnit")):
        raw = ini.get(reference, {}).get(key)
        if raw is not None:
            value, written = parse_ini_number(raw)
            physical[axis] = {"value": value, "unit": ini_get(ini, reference, unit_key, False),
                              "source": f"[{reference}] {key}", "raw": raw, "written_as": written}
    if "Z" in axes and sizes["Z"] > 1:
        z = axes["Z"]
        physical["z"] = {"value": z.get("interval", z.get("step_from_span")), "unit": z["unit"],
                         "source": "[Axis Z Parameters Common] Interval",
                         "step_from_span": z.get("step_from_span")}
    if "T" in axes and sizes["T"] > 1:
        t = axes["T"]
        physical["t"] = {"value": t.get("step_from_span"), "unit": t["unit"],
                         "source": "[Axis T Parameters Common] (End - Start) / (MaxSize - 1)"}
    channels = []
    for index in range(1, sizes.get("C", 1) + 1):
        section = f"Channel {index} Parameters"
        channels.append({
            "index": index - 1,
            "name": ini_get(ini, section, "CH Name", False),
            "dye": ini_get(ini, section, "DyeName", False),
            "excitation_nm": ini_int(ini, section, "ExcitationWavelength", False),
            "emission_nm": ini_int(ini, section, "EmissionWavelength", False),
            "pmt_voltage": ini_int(ini, section, "AnalogPMTVoltage", False),
            "barrier_filter": ini_get(ini, section, "BF Name", False),
        })
    acquisition = "Acquisition Parameters Common"
    return {
        "system": ini_get(ini, "Version Info", "SystemName", False),
        "system_version": ini_get(ini, "Version Info", "SystemVersion", False),
        "file_version": ini_get(ini, "Version Info", "FileVersion", False),
        "device": ini_get(ini, acquisition, "Acquisition Device", False),
        # The key is spelled "ImageCaputreDate" by FluoView; the value is single-quoted.
        "acquisition_date": (ini_get(ini, acquisition, "ImageCaputreDate", False) or "").strip("'")
        or None,
        "scan_mode": ini_get(ini, acquisition, "ScanMode", False),
        "zoom": parse_ini_number(ini[acquisition]["ZoomValue"])[0]
        if "ZoomValue" in ini.get(acquisition, {}) else None,
        "axis_order": ini_get(ini, "Axis Parameter Common", "AxisOrder", False),
        "sizes": sizes,
        "axes": axes,
        "physical_sizes": physical,
        "channels": channels,
        "valid_bits": ini_int(ini, reference, "ValidBitCounts", False),
        "image_depth_bytes": ini_int(ini, reference, "ImageDepth", False),
        "decimal_comma_values": find_decimal_comma_values(ini),
    }


# ----------------------------------------------------------------------------
# Output
# ----------------------------------------------------------------------------

def npy_bytes(plane):
    """Return a complete .npy file (version 1.0) for a decoded plane.

    Examples
    --------
    >>> p = TiffPlane(2, 1, 8, "little", b"\\x07\\x09", {})
    >>> npy_bytes(p)[:10]
    b'\\x93NUMPY\\x01\\x00v\\x00'
    """
    header = (f"{{'descr': {plane.dtype!r}, 'fortran_order': False, "
              f"'shape': ({plane.height}, {plane.width}), }}").encode("ascii")
    prefix = b"\x93NUMPY\x01\x00"
    padding = (-(len(prefix) + 2 + len(header) + 1)) % 64
    header += b" " * padding + b"\n"
    return prefix + struct.pack("<H", len(header)) + header + plane.samples_le


def file_sha256(path):
    """Return the SHA-256 hex digest of a file read in 1 MiB blocks."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def inspect_oib(path, max_bytes=MAX_FILE_BYTES):
    """Return the JSON-ready summary printed by ``inspect``.

    Parameters
    ----------
    path : str or Path
        The .oib file.
    max_bytes : int, default MAX_FILE_BYTES

    Returns
    -------
    dict
    """
    path = Path(path)
    with path.open("rb") as source:
        oib = OibFile(source, max_bytes)
        first = oib.read_plane(oib.planes[0])
        summary = oib.summary()
        result = {
            "source_file": path.name,
            "source_sha256": file_sha256(path),
            "format": "Olympus FluoView OIB",
            "variant": f"{summary['system']} {summary['system_version']} (file version "
                       f"{summary['file_version']}), OLE2 v{oib.container.major_version}",
            "container": oib.container.summary(),
            **summary,
            "tiff": {"byte_order": first.byte_order, "bits": first.bits,
                     "software": first.tags.get(305), "datetime": first.tags.get(306)},
            "side_streams": side_streams(oib),
        }
    return result


def side_streams(oib):
    """List non-plane streams with original names, sizes and SHA-256."""
    plane_streams = {p.stream for p in oib.planes}
    found = []
    for path, name in sorted(oib.names.items(), key=lambda item: item[1]):
        if path in plane_streams or path.startswith("Storage") and "/" not in path:
            continue
        data = oib.container.read_stream(path)
        found.append({"stream": path, "original_name": name,
                      "kind": Path(name).suffix.lower().lstrip("."),
                      "bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()})
    return found


def extract_oib(path, output, force=False, selection=None, max_bytes=MAX_FILE_BYTES):
    """Write planes, planes.csv, metadata.json and the original INI to ``output``.

    Parameters
    ----------
    path : str or Path
        The .oib file.
    output : str or Path
        Folder to create; it must not exist unless ``force`` is true.
    force : bool, default False
        Allow an existing folder; only files this function writes are replaced.
    selection : dict of str to set of int, optional
        0-based indices to keep per axis (``{"c": {0}}``); all planes by default.
    max_bytes : int, default MAX_FILE_BYTES

    Returns
    -------
    dict
        The metadata written to metadata.json.
    """
    path, output = Path(path), Path(output)
    selection = selection or {}
    if output.exists() and not force:
        raise OibError(f"Output folder {output} exists; use --force to replace its files")
    with path.open("rb") as source:
        oib = OibFile(source, max_bytes)
        for axis, wanted in selection.items():
            size = oib.sizes.get(axis.upper(), 1)
            if any(not 0 <= i < size for i in wanted):
                raise OibError(f"Choose {axis} indices from 0 to {size - 1}")
        chosen = [p for p in oib.planes
                  if all(p.indices.get(a, 0) in w for a, w in selection.items())]
        if not chosen:
            raise OibError("The selection matches no plane")
        output.mkdir(parents=True, exist_ok=force)
        rows, outputs = [], []
        for plane in chosen:
            tiff = oib.read_plane(plane)
            name = "plane_" + "_".join(f"{a}{plane.indices[a]}" for a in oib.plane_axes) + ".npy"
            (output / name).write_bytes(npy_bytes(tiff))
            positions = oib.plane_positions(plane)
            rows.append({**plane.indices, "file": name, "height": tiff.height,
                         "width": tiff.width, "dtype": tiff.dtype,
                         "sha256": hashlib.sha256(tiff.samples_le).hexdigest(),
                         "stream": plane.stream, "original_name": plane.original_name,
                         "z_position": positions.get("z", {}).get("value", ""),
                         "z_unit": positions.get("z", {}).get("unit", "")})
            outputs.append(name)
        with (output / "planes.csv").open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        (output / "metadata_original.oif").write_bytes(oib.main_raw)
        (output / "metadata_original_OibInfo.txt").write_bytes(oib.info_raw)
        summary = oib.summary()
        metadata = {
            "source_file": path.name,
            "source_sha256": file_sha256(path),
            "format": "Olympus FluoView OIB",
            "version": {"oib_save_info": summary["oib_save_info_version"],
                        "oif_file_version": summary["file_version"]},
            "variant": f"{summary['system']} {summary['system_version']}, "
                       f"OLE2 v{oib.container.major_version}",
            "container": oib.container.summary(),
            "axes": [{"name": a, "size": oib.sizes.get(a.upper(), 1),
                      "unit": summary["axes"].get(a.upper(), {}).get("unit")}
                     for a in ["x", "y"] + oib.plane_axes],
            "physical_sizes": summary["physical_sizes"],
            "channels": summary["channels"],
            "pixel": summary["pixel"] | {"meaning": "raw detector intensity, unscaled"},
            "acquisition": {k: summary[k] for k in (
                "system", "system_version", "device", "acquisition_date", "scan_mode", "zoom")},
            "ini_axes": summary["axes"],
            "decimal_comma_values": summary["decimal_comma_values"],
            "side_streams": side_streams(oib),
            "plane_sha256": "SHA-256 of the little-endian sample bytes (the .npy payload)",
            "outputs": ["metadata.json", "planes.csv", "metadata_original.oif",
                        "metadata_original_OibInfo.txt"] + outputs,
            "reader": {"name": READER_NAME, "version": READER_VERSION},
        }
        (output / "metadata.json").write_text(
            json.dumps(metadata, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return metadata


def main(argv=None):
    """Command-line entry point; returns the process exit code."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--max-bytes", type=int, default=MAX_FILE_BYTES,
                        help="Refuse larger files (default 4 GiB)")
    commands = parser.add_subparsers(dest="command", required=True)
    inspect = commands.add_parser("inspect", help="Print a JSON summary")
    inspect.add_argument("source", type=Path)
    extract = commands.add_parser("extract", help="Write one .npy per plane plus metadata")
    extract.add_argument("source", type=Path)
    extract.add_argument("--output", type=Path, required=True, help="Fresh output folder")
    extract.add_argument("--force", action="store_true", help="Allow an existing output folder")
    for axis in ("channel", "z", "time"):
        extract.add_argument("--" + axis, type=int, action="append",
                             help="0-based index to keep (repeatable)")
    sys.stdout.reconfigure(encoding="utf-8")  # JSON on stdout is UTF-8, whatever the console
    args = parser.parse_args(argv)
    try:
        if args.command == "inspect":
            print(json.dumps(inspect_oib(args.source, args.max_bytes), ensure_ascii=False, indent=2))
        else:
            selection = {key: set(values) for key, values in
                         (("c", args.channel), ("z", args.z), ("t", args.time)) if values}
            metadata = extract_oib(args.source, args.output, args.force, selection, args.max_bytes)
            print(f"Wrote {len(metadata['outputs'])} files to {args.output}")
    except (OSError, OibError, UnicodeError) as error:
        print(f"OIB: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
