# SPDX-License-Identifier: MIT
"""Inventory the SQLite metadata in a closed Bruker timsTOF TDF dataset."""
import argparse
import json
import sqlite3
import sys
from contextlib import closing
from pathlib import Path

REQUIRED = {"Frames", "GlobalMetadata"}
OPTIONAL = {
    "Precursors", "PasefFrameMsMsInfo", "DiaFrameMsMsInfo", "DiaFrameMsMsWindows",
}


def inventory(folder):
    database = folder / "analysis.tdf"
    payload = folder / "analysis.tdf_bin"
    with database.open("rb") as header:
        if header.read(16) != b"SQLite format 3\x00":
            raise ValueError("analysis.tdf does not have a SQLite header")
    size = payload.stat().st_size
    provisional = [database.with_name(database.name + suffix) for suffix in ("-wal", "-journal")]
    if any(path.exists() for path in provisional):
        raise ValueError("snapshot with a SQLite write-ahead log or journal; obtain a finished export/copy")

    with closing(sqlite3.connect(database.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
        db.row_factory = sqlite3.Row
        db.execute("PRAGMA trusted_schema = OFF")
        tables = {
            row[0] for row in db.execute("SELECT name FROM sqlite_schema WHERE type='table'")
        }
        if not REQUIRED.issubset(tables):
            raise ValueError(f"missing native TDF metadata tables: {sorted(REQUIRED - tables)}")
        settings = dict(db.execute("SELECT Key, Value FROM GlobalMetadata"))
        if settings.get("SchemaType") != "TDF":
            raise ValueError("GlobalMetadata does not identify a Bruker TDF schema")
        if settings.get("ClosedProperly") == "0":
            raise ValueError("dataset reports an acquisition that did not close properly")
        columns = "Id, Time, Polarity, ScanMode, MsMsType, TimsId, SummedIntensities, NumScans, NumPeaks"
        frames = [dict(row) for row in db.execute(f"SELECT {columns} FROM Frames ORDER BY Id")]
        for frame in frames:
            offset = frame["TimsId"]
            if frame["NumPeaks"] and (not isinstance(offset, int) or not 0 <= offset < size):
                raise ValueError(f"frame {frame['Id']} has an invalid binary offset")
        annotations = {
            table: [dict(row) for row in db.execute(f'SELECT * FROM "{table}"')]
            for table in sorted(tables.intersection(OPTIONAL))
        }
    return {
        "kind": "Bruker TDF metadata",
        "metadata": settings,
        "frame_time_unit": "second",
        "payload_name": payload.name,
        "payload_bytes": size,
        "frames": frames,
        "annotations": annotations,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="complete local Bruker .d folder")
    parser.add_argument("target", type=Path, help="new JSON file")
    options = parser.parse_args()
    try:
        result = json.dumps(inventory(options.folder), indent=2, ensure_ascii=False, allow_nan=False)
        with options.target.open("x", encoding="utf-8", newline="\n") as handle:
            handle.write(result + "\n")
    except (OSError, ValueError, sqlite3.Error) as exc:
        print(f"TDF metadata: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
