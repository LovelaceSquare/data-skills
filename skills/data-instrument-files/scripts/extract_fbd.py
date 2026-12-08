# SPDX-License-Identifier: MIT
"""Inspect and decode ISS FLIMbox .fbd word streams (one verified firmware variant).

The layout was reverse-engineered only from four local sample files and one
SimFCS journal (.jrn); no vendor document or third-party reader was used.
See REPORT.md (section FBD) for the evidence and the limits.

Layout established from the samples
-----------------------------------
- 0x0000: NUL-terminated ASCII firmware/settings text (329 bytes in all
  samples), followed by bytes that are identical in every sample.
- 0x0400: binary settings block (int32, float64, float32 little-endian);
  a second copy sits at 0x8008. Only fields cross-checked against the
  journal are named.
- 0x10000 to end of file: little-endian uint16 words.

Word fields (verified variant only)
-----------------------------------
- bits 0-9   ``counter``: 10-bit tick counter. Every word whose counter is
  0 opens a new 1024-tick period (the 0x0000 word is such a period word
  without photon), so ``macrotime_ticks = period * 1024 + counter``.
- bit 10     ``marker``: frame-clock marker.
- bits 11-15 ``code``: 0 no photon; 1-8 one photon with
  ``channel = 1 + (code - 1) % 2`` and ``window = (code - 1) // 2``;
  other non-zero codes are two-photon events whose window pair is not
  decoded.
- ``xcorr_phase_bin = counter % 128``: the photon-window distribution is
  periodic in the macrotime with a period of 128 ticks; odd windows are
  shifted by 64 bins (half a period) relative to even ones.

Author: written for Ada Essential Commons, 2026. Licence: MIT.
"""

import argparse
import csv
import hashlib
import itertools
import json
import re
import struct
import sys
from array import array
from pathlib import Path

DATA_OFFSET = 0x10000
SETTINGS_OFFSET = 0x400
SETTINGS_COPY_OFFSET = 0x8008
TEXT_LIMIT = 0x400
WORD_BYTES = 2
COUNTER_MASK = 0x3FF
COUNTER_PERIOD = 1024
MARKER_BIT = 0x400
CODE_SHIFT = 11
XCORR_PERIOD = 128
SIZE_LIMIT = 256 * 1024**2
DEFAULT_MAX_WORDS = 100_000
CHUNK_WORDS = 1 << 20

VERIFIED_TEXT = (
    "ExtClk/2ch/4w/ClkOut0/SynchOutExtDiv4/Decoder4w/FifoFeedback1/"
    "SecondHarmonic1/OptimalClk80MHz/Version 1.2.2/Version 1.1.0 added channel "
    "select, Ver 1.2.0 added serial feedback of clockrate, Ver 1.2.1 changed line "
    "scan to a pulldown, Ver 1.2.2 changed photon front end to edge mode and added "
    "staged resets for DCM2 and phase count"
)
VERIFIED_CODES = ("EI0S", "CC0Z")
# Event codes that occur in the four samples; others are counted as unexpected.
SEEN_CODES = frozenset((*range(10), 12, 13, *range(15, 25), 26, 27, 30))
SETTINGS_CODE = re.compile(r"\$([A-Za-z0-9]{4})$")

# Fields whose meaning was confirmed against 04NIH3T3_LAURDAN.jrn ($CC0Z).
NAMED_FIELDS = (
    ("x_range_px", 0x40C, "<i", "jrn x_Range"),
    ("line_time_us", 0x430, "<d", "jrn x_Range / Sampling freq"),
    ("frame_time_us", 0x438, "<d", "line_time_us * jrn frame_y_range"),
    ("ff_factor", 0x450, "<d", "jrn COMMENTS 'FF'"),
)
UNNAMED_FIELDS = (("f64_at_0x448", 0x448, "<d", "meaning not established"),)
CALIBRATION_FIELDS = (
    ("P0_1", 0x464), ("P1_1", 0x46C), ("M0_1", 0x4A4), ("M1_1", 0x4AC),
    ("P0_2", 0x4E4), ("P1_2", 0x4EC), ("M0_2", 0x524), ("M1_2", 0x52C),
)

DECODED_COLUMNS = (
    "word_index", "byte_offset", "raw_word", "raw_hex", "counter", "marker",
    "code", "period", "macrotime_ticks", "event", "channel", "window",
    "xcorr_phase_bin",
)
RAW_COLUMNS = ("word_index", "byte_offset", "raw_word", "raw_hex")

LIMITS = [
    ("Variant check: decoding is refused unless the header text equals the one "
    "text seen in the samples and the file name ends in $EI0S or $CC0Z."),
    ("Two-photon codes (9-31) are counted and exported as raw codes; their "
    "channel-1/channel-2 window pair is not decoded."),
    ("macrotime_ticks is in counter ticks; the tick frequency is not verified, "
    "so no time in seconds is given."),
    ("xcorr_phase_bin is not converted to a lifetime or nanoseconds; the zero "
    "phase and the direction of the phase axis are unknown without a "
    "calibration step that this reader does not perform."),
    ("No pixel, line or image reconstruction: only frame-clock markers are "
    "reported. Line periods were checked during reverse engineering only."),
    "A truncation that keeps an even byte count cannot be detected.",
]


def decode_word(word):
    """Split one 16-bit FLIMbox word into its fields.

    Parameters
    ----------
    word : int
        Raw little-endian uint16 value, 0 to 65535.

    Returns
    -------
    dict
        ``counter`` (int, ticks 0-1023), ``marker`` (0 or 1), ``code``
        (int 0-31), ``event`` (str), ``channel`` (1, 2 or None), ``window``
        (0-3 or None) and ``xcorr_phase_bin`` (int 0-127).

    Raises
    ------
    ValueError
        If `word` is not an integer in 0..65535.

    Examples
    --------
    >>> decode_word(0x28E3)["channel"], decode_word(0x28E3)["window"]
    (1, 2)
    >>> decode_word(0x4180)["code"], decode_word(0x4180)["channel"]
    (8, 2)
    >>> decode_word(0x0571)["event"], decode_word(0x0000)["event"]
    ('marker', 'period')
    """
    if not isinstance(word, int) or not 0 <= word <= 0xFFFF:
        raise ValueError(f"word must be an integer in 0..65535, got {word!r}")
    counter = word & COUNTER_MASK
    marker = (word >> 10) & 1
    code = word >> CODE_SHIFT
    channel = window = None
    if code == 0:
        event = "marker" if marker else ("period" if counter == 0 else "empty")
    elif code <= 8:
        event = "photon"
        channel = 1 + (code - 1) % 2
        window = (code - 1) // 2
    else:
        event = "two_photon"
    return {
        "counter": counter, "marker": marker, "code": code, "event": event,
        "channel": channel, "window": window,
        "xcorr_phase_bin": counter % XCORR_PERIOD,
    }


def read_header(handle, file_size, source_name):
    """Return the parsed header dict; raise ValueError on a bad signature."""
    if file_size < DATA_OFFSET:
        raise ValueError(
            f"file has {file_size} bytes, fewer than the {DATA_OFFSET}-byte header: truncated"
        )
    head = handle.read(DATA_OFFSET)
    if len(head) != DATA_OFFSET:
        raise ValueError("truncated header")
    end = head.find(b"\0", 0, TEXT_LIMIT)
    text_bytes = head[:end] if end > 0 else b""
    if not text_bytes or any(byte < 0x20 or byte > 0x7E for byte in text_bytes):
        raise ValueError(
            "no NUL-terminated ASCII settings text at offset 0: not a FLIMbox .fbd"
        )
    text = text_bytes.decode("ascii")
    if "/" not in text:
        raise ValueError("settings text has no '/'-separated fields: not a FLIMbox .fbd")
    match = SETTINGS_CODE.search(Path(source_name).stem)
    code = match.group(1) if match else None
    header = {
        "settings_text": text,
        "settings_text_length_bytes": len(text_bytes),
        "settings_tokens": text.split("/"),
        "settings_code_from_file_name": code,
        "settings_block_offset": SETTINGS_OFFSET,
        "settings_block_copy_offset": SETTINGS_COPY_OFFSET,
        "settings_block_int32_0x400_0x42c": list(struct.unpack_from("<12i", head, SETTINGS_OFFSET)),
        "fields": {},
    }
    named = code == "CC0Z"
    for name, offset, fmt, basis in NAMED_FIELDS + UNNAMED_FIELDS:
        value = struct.unpack_from(fmt, head, offset)[0]
        key = name if named or name.startswith("f64_") else f"raw_{fmt[1]}_at_0x{offset:x}"
        header["fields"][key] = {
            "offset": offset, "type": fmt, "value": value,
            "basis": basis if named else "meaning not verified for this settings code",
        }
    if named:
        header["calibration_factors"] = {
            name: struct.unpack_from("<f", head, offset)[0] for name, offset in CALIBRATION_FIELDS
        }
    return header


def iter_words(handle, word_count):
    """Yield (first_index, array of uint16) chunks from the word stream."""
    handle.seek(DATA_OFFSET)
    index = 0
    while index < word_count:
        count = min(CHUNK_WORDS, word_count - index)
        block = array("H")
        raw = handle.read(count * WORD_BYTES)
        if len(raw) != count * WORD_BYTES:
            raise ValueError("word stream ended early")
        block.frombytes(raw)
        if sys.byteorder == "big":
            block.byteswap()
        yield index, block
        index += count


def scan(handle, word_count, rows, max_words, decoded):
    """Walk all words once: value counts, periods, markers and the export rows."""
    value_counts = [0] * 65536
    markers = []
    period = 0
    for first, block in iter_words(handle, word_count):
        for offset, word in enumerate(block):
            value_counts[word] += 1
            counter = word & COUNTER_MASK
            if counter == 0:
                period += 1
            if word & MARKER_BIT:
                markers.append((first + offset, word, period * COUNTER_PERIOD + counter))
        if first < max_words:
            write_rows(rows, block[:max_words - first], first, period_before(block, period),
                       decoded)
    code_counts = [0] * 32
    hist = [[0] * XCORR_PERIOD for _ in range(9)]
    bit_counts = [0] * 16
    for word, count in enumerate(value_counts):
        if not count:
            continue
        code = word >> CODE_SHIFT
        code_counts[code] += count
        if 0 < code <= 8:
            hist[code][word % XCORR_PERIOD] += count
        if word:
            for bit in range(16):
                if word >> bit & 1:
                    bit_counts[bit] += count
    empty = sum(value_counts[word] for word in range(1, MARKER_BIT))
    return {
        "code_counts": code_counts, "hist": hist, "bit_counts": bit_counts,
        "markers": markers, "periods": period, "zero_words": value_counts[0],
        "empty_words": empty,
    }


def period_before(block, period_after):
    """Return the period index in force just before the first word of `block`."""
    return period_after - sum(1 for word in block if not word & COUNTER_MASK)


def write_rows(rows, block, first, period, decoded):
    """Write one CSV row per word; `period` is the index before block[0]."""
    for offset, word in enumerate(block):
        index = first + offset
        if not decoded:
            rows.writerow((index, DATA_OFFSET + 2 * index, word, f"0x{word:04x}"))
            continue
        fields = decode_word(word)
        if fields["counter"] == 0:
            period += 1
        rows.writerow((
            index, DATA_OFFSET + 2 * index, word, f"0x{word:04x}",
            fields["counter"], fields["marker"], fields["code"], period,
            period * COUNTER_PERIOD + fields["counter"], fields["event"],
            "" if fields["channel"] is None else fields["channel"],
            "" if fields["window"] is None else fields["window"],
            fields["xcorr_phase_bin"],
        ))


def interval_range(markers):
    """Return [min, max] of marker-to-marker intervals in ticks, or None."""
    gaps = [b[2] - a[2] for a, b in itertools.pairwise(markers)]
    return [min(gaps), max(gaps)] if gaps else None


def parse_journal(path):
    """Return the 'key : value' lines of a SimFCS .jrn journal as a dict of strings."""
    with Path(path).open("rb") as stream:
        raw = stream.read(1024 * 1024 + 1)
    if len(raw) > 1024 * 1024:
        raise ValueError("journal exceeds the 1 MiB limit")
    entries = {}
    for line in raw.decode("latin-1").splitlines():
        for separator in (":", ";"):
            key, found, value = line.partition(separator)
            if found and key.strip() and not key.strip().startswith("*"):
                entries.setdefault(key.strip(), value.strip())
                break
    comment = re.search(r"\bFF\s+([0-9.]+)", raw.decode("latin-1"))
    if comment:
        entries["FF (comment)"] = comment.group(1)
    return entries


def journal_checks(journal, header, markers):
    """Compare journal values with the header and the marker stream."""
    checks = []

    def add(name, expected, found, ok):
        checks.append({"check": name, "journal": expected, "fbd": found, "pass": bool(ok)})

    frames = journal.get("Frames integrated")
    if frames is not None:
        intervals = len(markers) - 1
        add("frame markers - 1 == Frames integrated", frames, intervals,
            frames.isdigit() and int(frames) == intervals)
    fields = header["fields"]
    if "x_range_px" in fields and "x_Range" in journal:
        add("x_range_px == x_Range", journal["x_Range"], fields["x_range_px"]["value"],
            journal["x_Range"].isdigit() and int(journal["x_Range"]) == fields["x_range_px"]["value"])
    if "ff_factor" in fields and "FF (comment)" in journal:
        value = fields["ff_factor"]["value"]
        add("ff_factor == FF comment", journal["FF (comment)"], value,
            abs(float(journal["FF (comment)"]) - value) < 1e-6)
    for name, value in header.get("calibration_factors", {}).items():
        key = f"{name} calibration factor for FLIMbox"
        if key in journal:
            add(f"{name} == journal", journal[key], value, abs(float(journal[key]) - value) < 1e-4)
    return checks


def extract(source, output, *, max_words=DEFAULT_MAX_WORDS, raw_only=False,
            journal=None, force=False, size_limit=SIZE_LIMIT):
    """Write words.csv, markers.csv, phase_histogram.csv and metadata.json."""
    source = Path(source)
    file_size = source.stat().st_size
    if file_size > size_limit:
        raise ValueError(f"file has {file_size} bytes, above the {size_limit}-byte limit")
    if max_words < 0:
        raise ValueError("--max-words must be >= 0")
    with source.open("rb") as handle:
        header = read_header(handle, file_size, source.name)
        stream_bytes = file_size - DATA_OFFSET
        if stream_bytes % WORD_BYTES:
            raise ValueError(f"word stream has {stream_bytes} bytes, not a whole number of "
                             "16-bit words: truncated or not this format")
        word_count = stream_bytes // WORD_BYTES
        variant_ok = (header["settings_text"] == VERIFIED_TEXT
                      and header["settings_code_from_file_name"] in VERIFIED_CODES)
        if not variant_ok and not raw_only:
            raise ValueError(
                "unverified FLIMbox variant (settings text "
                f"{header['settings_tokens'][:4]}..., code "
                f"{header['settings_code_from_file_name']!r}); decoding refused, use --raw-only"
            )
        decoded = not raw_only
        output = Path(output)
        if output.exists() and not force:
            raise ValueError(f"{output} exists; pass --force to overwrite its files")
        output.mkdir(parents=True, exist_ok=force)
        mode = "w" if force else "x"
        digest = hashlib.sha256()
        handle.seek(0)
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
        with (output / "words.csv").open(mode, encoding="utf-8", newline="") as stream:
            rows = csv.writer(stream)
            rows.writerow(DECODED_COLUMNS if decoded else RAW_COLUMNS)
            stats = scan(handle, word_count, rows, max_words, decoded)

        metadata = {
            "source_file": source.name,
            "source_sha256": digest.hexdigest(),
            "file_size_bytes": file_size,
            "reader": "extract_fbd.py (clean-room, MIT)",
            "status": "decoded (internally verified)" if decoded else "raw words only, NOT decoded",
            "variant_verified": variant_ok,
            "header": header,
            "word_stream": {
                "offset": DATA_OFFSET, "word_bytes": WORD_BYTES, "byte_order": "little",
                "word_count": word_count,
                "words_exported": min(max_words, word_count),
                "export_limit_words": max_words,
                "zero_words": stats["zero_words"],
                "bit_set_counts_nonzero_words": stats["bit_counts"],
            },
            "limits": LIMITS if decoded else [
                "Word fields are NOT decoded for this file; words.csv holds raw values only."
            ],
        }
        if decoded:
            counts = stats["code_counts"]
            singles = sum(counts[1:9])
            doubles = sum(counts[9:])
            metadata["decoding"] = {
                "counter_bits": "0-9", "marker_bit": 10, "code_bits": "11-15",
                "period_rule": "period += 1 at every word whose counter == 0",
                "macrotime": "period * 1024 + counter (ticks, frequency not verified)",
                "xcorr_period_ticks": XCORR_PERIOD,
                "channel_window_rule": "codes 1-8: channel = 1 + (code-1) % 2, window = (code-1) // 2",
                "periods": stats["periods"],
                "macrotime_last_ticks": stats["periods"] * COUNTER_PERIOD,
                "code_counts": {str(code): n for code, n in enumerate(counts) if n},
                "single_photon_words": singles,
                "two_photon_words": doubles,
                "photons_total": singles + 2 * doubles,
                "marker_words": len(stats["markers"]),
                "marker_interval_ticks_min_max": interval_range(stats["markers"]),
                "unexpected_code_words": sum(
                    n for code, n in enumerate(counts) if code not in SEEN_CODES),
                "code0_words_without_marker_and_counter_not_0": stats["empty_words"],
            }
            with (output / "markers.csv").open(mode, encoding="utf-8", newline="") as stream:
                rows = csv.writer(stream)
                rows.writerow(("marker_index", "word_index", "byte_offset", "raw_word",
                               "code", "macrotime_ticks", "interval_ticks"))
                previous = None
                for number, (index, word, macrotime) in enumerate(stats["markers"]):
                    rows.writerow((number, index, DATA_OFFSET + 2 * index, word, word >> CODE_SHIFT,
                                   macrotime, "" if previous is None else macrotime - previous))
                    previous = macrotime
            with (output / "phase_histogram.csv").open(mode, encoding="utf-8", newline="") as stream:
                rows = csv.writer(stream)
                rows.writerow(("code", "channel", "window", "xcorr_phase_bin", "count"))
                for code in range(1, 9):
                    for phase, count in enumerate(stats["hist"][code]):
                        rows.writerow((code, 1 + (code - 1) % 2, (code - 1) // 2, phase, count))
            if journal is not None:
                entries = parse_journal(journal)
                metadata["journal"] = {
                    "file": Path(journal).name, "entries": entries,
                    "checks": journal_checks(entries, header, stats["markers"]),
                }
        with (output / "metadata.json").open(mode, encoding="utf-8") as stream:
            json.dump(metadata, stream, indent=2, ensure_ascii=False, allow_nan=False)
            stream.write("\n")
    return metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("source", type=Path, help="FLIMbox .fbd file")
    parser.add_argument("--output", type=Path, required=True, help="new output directory")
    parser.add_argument("--max-words", type=int, default=DEFAULT_MAX_WORDS,
                        help=f"rows in words.csv (default {DEFAULT_MAX_WORDS}); "
                             "statistics always use every word")
    parser.add_argument("--journal", type=Path, help="SimFCS .jrn to cross-check")
    parser.add_argument("--raw-only", action="store_true",
                        help="export raw words without decoding (any .fbd-like variant)")
    parser.add_argument("--max-bytes", type=int, default=SIZE_LIMIT, help="size limit")
    parser.add_argument("--force", action="store_true", help="overwrite files in --output")
    args = parser.parse_args()
    try:
        metadata = extract(args.source, args.output, max_words=args.max_words,
                           raw_only=args.raw_only, journal=args.journal,
                           force=args.force, size_limit=args.max_bytes)
    except (OSError, ValueError) as error:
        print(f"{parser.prog}: {error}", file=sys.stderr)
        return 2
    summary = {"status": metadata["status"], "words": metadata["word_stream"]["word_count"]}
    if "decoding" in metadata:
        summary["markers"] = metadata["decoding"]["marker_words"]
        summary["photons_total"] = metadata["decoding"]["photons_total"]
    if "journal" in metadata:
        summary["journal_checks_pass"] = all(c["pass"] for c in metadata["journal"]["checks"])
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
