# SPDX-License-Identifier: MIT
"""Inspect Axon Binary Format (ABF1 and ABF2) recordings and extract their signals.

Reads episodic (operation mode 5, fixed-length waveform episodes) and gap-free
(mode 3) recordings stored as interleaved little-endian int16 (ABF1, ABF2) or
float32 (ABF2) samples, with the channel names, units, per-channel sample
interval, sweeps, synch array, DAC holding levels and epoch tables.

Independent implementation using only the Python standard library, written from
reverse engineering of local sample files (see REPORT-abf.md); no vendor
document or third-party reader code was used.

Scaling of int16 samples to physical units (documented in ``units_per_count``)::

    physical = raw * ADCRange / (ADCResolution * InstrumentScaleFactor
                                 * SignalGain * ProgrammableGain
                                 * TelegraphAdditGain[if telegraph enabled])
               + (InstrumentOffset - SignalOffset)

The sign of the offset term was checked on an int16 recording with
InstrumentOffset = -0.6 pA (Zenodo 10.5281/zenodo.14047871, "Fig 2A.abf"):
with "+" every sample matches the Clampfit CSV export within 5.1e-05 pA,
with "-" the values are 1.2 pA off. SignalOffset enters with the opposite
sign by the same convention; no sample with a non-zero SignalOffset has
been checked yet.

float32 samples are already in physical units and are written unchanged.

Author: Ada data-readers (biology), 2026. Licence: MIT.
"""

import argparse
import array
import csv
import hashlib
import json
import math
import struct
import sys
from pathlib import Path

READER_NAME = "extract_abf.py"
READER_VERSION = "1.0.0"
MAX_FILE_BYTES = 4 * 1024**3
BLOCK_BYTES = 512
ABF1_HEADER_BYTES = 6144
ABF2_FILEINFO_BYTES = 512
MAX_CHANNELS = 16
MAX_SECTION_ENTRY_COUNT = 1_000_000
CHUNK_FRAMES = 65536
SUPPORTED_ABF1_VERSIONS = (1.8, 2.0)          # [low, high) - verified on 1.83 and 1.84
SUPPORTED_ABF2_MINOR = range(10)           # 2.0 .. 2.9 - verified on 2.0, 2.6, 2.9
OPERATION_MODES = {
    1: "event-driven variable-length",
    2: "event-driven fixed-length (oscilloscope)",
    3: "gap-free",
    4: "high-speed oscilloscope",
    5: "episodic stimulation (fixed-length waveform)",
}
SUPPORTED_MODES = (3, 5)
DATA_FORMATS = {0: ("int16", 2, "h"), 1: ("float32", 4, "f")}
ABF2_SECTIONS = (
    "Protocol", "ADC", "DAC", "Epoch", "ADCPerDAC", "EpochPerDAC", "UserList",
    "StatsRegion", "Math", "Strings", "Data", "Tag", "Scope", "Delta", "VoiceTag",
    "SynchArray", "Annotation", "Stats",
)
ABF2_ENTRY_BYTES = {"Protocol": 512, "ADC": 128, "DAC": 256, "EpochPerDAC": 48,
                    "SynchArray": 8}
SCALING_FORMULA = (
    "physical = raw * ADCRange / (ADCResolution * InstrumentScaleFactor * SignalGain"
    " * ProgrammableGain * TelegraphAdditGain[only if telegraph enabled]);"
    " float32 data are stored in physical units and written unchanged"
)


class AbfError(ValueError):
    """Invalid, truncated or unsupported ABF file."""


def read_exact(stream, size):
    """Read exactly ``size`` bytes or raise AbfError."""
    data = stream.read(size)
    if len(data) != size:
        raise AbfError("Unexpected end of file (truncated?)")
    return data


def _unpack(fmt, buffer, offset):
    return struct.unpack_from("<" + fmt, buffer, offset)


def _one(fmt, buffer, offset):
    return _unpack(fmt, buffer, offset)[0]


def _text(raw):
    return raw.split(b"\0", 1)[0].decode("latin-1").strip()


def _f32(value):
    """Shortest decimal text of a float32 header value, as a float."""
    return float(f"{value:.7g}")


def units_per_count(adc_range, adc_resolution, instrument_scale, signal_gain=1.0,
                    programmable_gain=1.0, telegraph_gain=1.0):
    """Physical units represented by one int16 count.

    Parameters
    ----------
    adc_range : float
        ADC input range in volts (``fADCRange``, 10.0 in every sample).
    adc_resolution : int
        Counts for the positive full range (``lADCResolution``, 32768).
    instrument_scale : float
        Volts at the ADC per physical unit (``fInstrumentScaleFactor``).
    signal_gain, programmable_gain : float, default 1.0
        Extra amplifications in the acquisition chain (``fSignalGain``,
        ``fADCProgrammableGain``).
    telegraph_gain : float, default 1.0
        ``fTelegraphAdditGain`` when the telegraph is enabled, else 1.0.

    Returns
    -------
    float
        Physical units per count; physical value = raw * this.

    Raises
    ------
    AbfError
        If any factor is zero, negative or not finite.

    Examples
    --------
    >>> units_per_count(10.0, 32768, 0.01)  # 10 mV/mV headstage -> mV per count
    0.030517578125
    >>> round(units_per_count(10.0, 32768, 1.0, telegraph_gain=2.0) * 1000, 6)  # pA
    0.152588
    """
    factors = (adc_range, adc_resolution, instrument_scale, signal_gain,
               programmable_gain, telegraph_gain)
    if not all(math.isfinite(f) and f > 0 for f in factors):
        raise AbfError(f"Scaling factors must be positive and finite, got {factors}")
    return adc_range / (adc_resolution * instrument_scale * signal_gain
                        * programmable_gain * telegraph_gain)


def _channel_scaling(name, unit, adc_number, data_format, adc_range, adc_resolution,
                     isf, inst_offset, sig_gain, sig_offset, prog_gain, tel_enable,
                     tel_gain):
    tel_used = tel_gain if tel_enable else 1.0
    scaling = {
        "instrument_scale_factor": _f32(isf),
        "instrument_offset": _f32(inst_offset),
        "signal_gain": _f32(sig_gain),
        "signal_offset": _f32(sig_offset),
        "programmable_gain": _f32(prog_gain),
        "telegraph_enabled": bool(tel_enable),
        "telegraph_additional_gain": _f32(tel_gain),
    }
    channel = {"adc_number": adc_number, "name": name, "unit": unit, "scaling": scaling}
    if data_format == "int16":
        for value in (inst_offset, sig_offset):
            if not math.isfinite(value):
                raise AbfError(f"Channel {name!r}: offset is not finite ({value})")
        channel["units_per_count"] = units_per_count(
            adc_range, adc_resolution, isf, sig_gain, prog_gain, tel_used)
        channel["offset_units"] = float(inst_offset) - float(sig_offset)
    else:
        channel["units_per_count"] = None
        channel["offset_units"] = 0.0
    return channel


def _check_channels(count):
    if not 1 <= count <= MAX_CHANNELS:
        raise AbfError(f"Channel count must be 1..{MAX_CHANNELS}, got {count}")


def _epoch_rows(entries, samples_per_sweep, channel_count, sweep_count):
    """Add per-sweep level and first sample to epoch entries (sorted per DAC)."""
    # Clampex holds the first 1/64 of the episode (all channels) before epoch A;
    # confirmed on Day35_C6_19n04045 (step at 10968) and PYR5_rebound (~813).
    holding = (samples_per_sweep * channel_count // 64) // channel_count
    by_dac = {}
    for entry in entries:
        by_dac.setdefault(entry["dac"], []).append(entry)
    out = []
    for dac in sorted(by_dac):
        for sweep in range(max(sweep_count, 1)):
            start = holding
            for entry in sorted(by_dac[dac], key=lambda e: e["epoch"]):
                duration = entry["init_duration_samples"] + sweep * entry["duration_inc_samples"]
                if entry["type"] != 0:
                    out.append({
                        "dac": dac, "epoch": entry["epoch"], "sweep": sweep,
                        "type": entry["type"],
                        "level": _f32(entry["init_level"] + sweep * entry["level_inc"]),
                        "first_sample": start, "duration_samples": duration,
                    })
                start += duration
    return out


# --------------------------------------------------------------------------- ABF1

def _parse_abf1(stream, head, file_size):
    version = round(_one("f", head, 4), 3)
    if not SUPPORTED_ABF1_VERSIONS[0] <= version < SUPPORTED_ABF1_VERSIONS[1]:
        raise AbfError(f"ABF1 version {version} is not supported (verified: 1.83, 1.84)")
    head += read_exact(stream, ABF1_HEADER_BYTES - len(head))
    mode = _one("h", head, 8)
    total = _one("i", head, 10)
    if _one("h", head, 14) != 0:
        raise AbfError("nNumPointsIgnored is non-zero: unsupported")
    data_format_code = _one("h", head, 100)
    if data_format_code != 0:
        raise AbfError(f"ABF1 data format {data_format_code} unsupported "
                       "(only int16 is verified on ABF1 samples)")
    nch = _one("h", head, 120)
    _check_channels(nch)
    conversion_us, second_us = _unpack("ff", head, 122)
    if second_us != 0:
        raise AbfError("Split-clock acquisition (fADCSecondSampleInterval) is unsupported")
    ptol = _unpack("16h", head, 378)
    if list(ptol) != list(range(16)):
        raise AbfError("Non-identity ADC physical-to-logical map is unsupported")
    sequence = _unpack("16h", head, 410)[:nch]
    if any(not 0 <= adc < 16 for adc in sequence):
        raise AbfError(f"Invalid ADC sampling sequence {sequence}")
    adc_range = _one("f", head, 244)
    adc_resolution = _one("i", head, 252)
    channels = []
    for adc in sequence:
        name = _text(head[442 + 10 * adc:452 + 10 * adc])
        unit = _text(head[602 + 8 * adc:610 + 8 * adc])
        channels.append(_channel_scaling(
            name, unit, adc, "int16", adc_range, adc_resolution,
            _one("f", head, 922 + 4 * adc), _one("f", head, 986 + 4 * adc),
            _one("f", head, 1050 + 4 * adc), _one("f", head, 1114 + 4 * adc),
            _one("f", head, 730 + 4 * adc), _one("h", head, 4512 + 2 * adc),
            _one("f", head, 4576 + 4 * adc)))
        channels[-1]["lowpass_filter_hz"] = _f32(_one("f", head, 1178 + 4 * adc))
    episodes = _one("i", head, 16)
    samples_per_episode = _one("i", head, 138)
    synch_block, synch_count = _unpack("ii", head, 92)
    dacs = []
    for dac in range(4):
        entry = {
            "dac": dac,
            "name": _text(head[1306 + 10 * dac:1316 + 10 * dac]),
            "unit": _text(head[1346 + 8 * dac:1354 + 8 * dac]),
            "holding_level": _f32(_one("f", head, 1394 + 4 * dac)),
        }
        if dac < 2:
            entry["waveform_enabled"] = bool(_one("h", head, 2296 + 2 * dac))
            entry["waveform_source"] = _one("h", head, 2300 + 2 * dac)
        dacs.append(entry)
    epochs = []
    for dac in range(2):
        for epoch in range(10):
            kind = _one("h", head, 2308 + 2 * (10 * dac + epoch))
            if kind == 0:
                continue
            epochs.append({
                "dac": dac, "epoch": epoch, "type": kind,
                "init_level": _one("f", head, 2348 + 4 * (10 * dac + epoch)),
                "level_inc": _one("f", head, 2428 + 4 * (10 * dac + epoch)),
                "init_duration_samples": _one("i", head, 2508 + 4 * (10 * dac + epoch)),
                "duration_inc_samples": _one("i", head, 2588 + 4 * (10 * dac + epoch)),
            })
    tag_block, tag_count = _unpack("ii", head, 44)
    info = {
        "variant": "ABF1",
        "version": f"{version:.2f}",
        "operation_mode": mode,
        "data_format": "int16",
        "data_offset_bytes": _one("i", head, 40) * BLOCK_BYTES,
        "total_samples": total,
        "channels": channels,
        "sample_interval_us": _f32(conversion_us * nch),
        "adc_conversion_interval_us": _f32(conversion_us),
        "adc_range_v": _f32(adc_range),
        "adc_resolution": adc_resolution,
        "header_actual_episodes": episodes,
        "samples_per_episode_all_channels": samples_per_episode,
        "synch_time_unit_us": _f32(_one("f", head, 130)),
        "episode_start_to_start_s": _f32(_one("f", head, 178)),
        "acquisition": {
            "file_start_date_yyyymmdd": _one("i", head, 20),
            "file_start_time_s": _one("i", head, 24),
            "creator": _text(head[294:310]),
            "modifier": _text(head[5318:5334]),
            "protocol_path": _text(head[4898:5282]),
            "experiment_type": _one("h", head, 260),
        },
        "dacs": dacs,
        "_epochs": epochs,
        "_synch": (synch_block * BLOCK_BYTES, synch_count) if synch_count else None,
        "_tags": (tag_block * BLOCK_BYTES, tag_count * 64) if tag_count else None,
        "_header_bytes": ABF1_HEADER_BYTES,
    }
    if info["data_offset_bytes"] < ABF1_HEADER_BYTES:
        raise AbfError("Data section starts inside the ABF1 header")
    return info


# --------------------------------------------------------------------------- ABF2

def _abf2_sections(fileinfo, file_size):
    sections = {}
    for index, name in enumerate(ABF2_SECTIONS):
        block, entry_bytes, count = _unpack("IIq", fileinfo, 76 + 16 * index)
        if not (block or entry_bytes or count):
            continue
        # Data counts samples: its size is checked against the file below, so a
        # truncated file is reported as such rather than as a bad count.
        if count < 0 or count > (MAX_SECTION_ENTRY_COUNT if name != "Data" else 1 << 48):
            raise AbfError(f"Section {name}: invalid entry count {count}")
        size = entry_bytes if name == "Strings" else entry_bytes * count
        offset = block * BLOCK_BYTES
        if block == 0 or offset + size > file_size:
            raise AbfError(f"Section {name} (block {block}, {size} bytes) lies outside "
                           f"the {file_size}-byte file (truncated?)")
        expected = ABF2_ENTRY_BYTES.get(name)
        if expected is not None and entry_bytes != expected:
            raise AbfError(f"Section {name}: entry size {entry_bytes}, expected {expected}")
        sections[name] = {"offset": offset, "entry_bytes": entry_bytes, "count": count,
                          "bytes": size}
    for name in ("Protocol", "ADC", "Strings", "Data"):
        if name not in sections:
            raise AbfError(f"Required ABF2 section {name} is missing")
    return sections


def _abf2_strings(stream, section):
    stream.seek(section["offset"])
    raw = read_exact(stream, section["bytes"])
    if raw[:4] != b"SSCH":
        raise AbfError("Strings section does not start with 'SSCH'")
    count, _longest, total = _unpack("III", raw, 8)
    if count != section["count"] or 44 + total != section["bytes"]:
        raise AbfError("Strings section counts and size disagree")
    parts = raw[44:44 + total].split(b"\0")
    if len(parts) < count:
        raise AbfError("Strings section holds fewer strings than declared")
    return [part.decode("latin-1") for part in parts[:count]]


def _parse_abf2(stream, head, file_size):
    version = tuple(head[7:3:-1])  # major, minor, bugfix, build
    if version[0] != 2 or version[1] not in SUPPORTED_ABF2_MINOR:
        raise AbfError(f"ABF2 version {'.'.join(map(str, version))} is not supported")
    fileinfo = head + read_exact(stream, ABF2_FILEINFO_BYTES - len(head))
    if _one("I", fileinfo, 8) != ABF2_FILEINFO_BYTES:
        raise AbfError("Unexpected ABF2 file-info size")
    data_format_code = _one("h", fileinfo, 30)
    if data_format_code not in DATA_FORMATS:
        raise AbfError(f"Unknown ABF2 data format {data_format_code}")
    data_format, sample_bytes, _code = DATA_FORMATS[data_format_code]
    sections = _abf2_sections(fileinfo, file_size)
    strings = _abf2_strings(stream, sections["Strings"])

    def string(index):
        if index == 0:
            return ""
        if not 1 <= index <= len(strings):
            raise AbfError(f"String index {index} outside the Strings section")
        return strings[index - 1]

    stream.seek(sections["Protocol"]["offset"])
    protocol = read_exact(stream, 512)
    if protocol[6] and _one("I", protocol, 10) > 1:
        raise AbfError("Compressed ABF2 data is unsupported")
    adc_range = _one("f", protocol, 110)
    adc_resolution = _one("i", protocol, 118)
    nch = sections["ADC"]["count"]
    _check_channels(nch)
    stream.seek(sections["ADC"]["offset"])
    adc_raw = read_exact(stream, 128 * nch)
    channels = []
    for i in range(nch):
        a = 128 * i
        channel = _channel_scaling(
            string(_one("i", adc_raw, a + 74)), string(_one("i", adc_raw, a + 78)),
            _one("h", adc_raw, a), data_format, adc_range, adc_resolution,
            _one("f", adc_raw, a + 40), _one("f", adc_raw, a + 44),
            _one("f", adc_raw, a + 48), _one("f", adc_raw, a + 52),
            _one("f", adc_raw, a + 28), _one("h", adc_raw, a + 2),
            _one("f", adc_raw, a + 6))
        channel["lowpass_filter_hz"] = _f32(_one("f", adc_raw, a + 56))
        channels.append(channel)
    dacs = []
    if "DAC" in sections:
        stream.seek(sections["DAC"]["offset"])
        dac_raw = read_exact(stream, 256 * sections["DAC"]["count"])
        for i in range(sections["DAC"]["count"]):
            a = 256 * i
            dacs.append({
                "dac": _one("h", dac_raw, a),
                "name": string(_one("i", dac_raw, a + 24)),
                "unit": string(_one("i", dac_raw, a + 28)),
                "holding_level": _f32(_one("f", dac_raw, a + 12)),
                "waveform_enabled": bool(_one("h", dac_raw, a + 40)),
                "waveform_source": _one("h", dac_raw, a + 42),
                "dac_file_path": string(_one("i", dac_raw, a + 118)),
            })
    epochs = []
    if "EpochPerDAC" in sections:
        stream.seek(sections["EpochPerDAC"]["offset"])
        raw = read_exact(stream, 48 * sections["EpochPerDAC"]["count"])
        for i in range(sections["EpochPerDAC"]["count"]):
            epoch, dac, kind, init, inc, dur, dinc, period, width = _unpack(
                "hhhffiiii", raw, 48 * i)
            epochs.append({"dac": dac, "epoch": epoch, "type": kind, "init_level": init,
                           "level_inc": inc, "init_duration_samples": dur,
                           "duration_inc_samples": dinc, "pulse_period_samples": period,
                           "pulse_width_samples": width})
    data = sections["Data"]
    if data["entry_bytes"] != sample_bytes:
        raise AbfError(f"Data entries of {data['entry_bytes']} bytes do not match "
                       f"the {data_format} data format")
    synch = sections.get("SynchArray")
    tags = sections.get("Tag")
    used_end = 76 + 16 * len(ABF2_SECTIONS)
    info = {
        "variant": "ABF2",
        "version": ".".join(map(str, version)),
        "operation_mode": _one("h", protocol, 0),
        "data_format": data_format,
        "data_offset_bytes": data["offset"],
        "total_samples": data["count"],
        "channels": channels,
        "sample_interval_us": _f32(_one("f", protocol, 2)),
        "adc_range_v": _f32(adc_range),
        "adc_resolution": adc_resolution,
        "header_actual_episodes": _one("I", fileinfo, 12),
        "samples_per_episode_all_channels": _one("i", protocol, 22),
        "synch_time_unit_us": _f32(_one("f", protocol, 14)),
        "episode_start_to_start_s": _f32(_one("f", protocol, 62)),
        "acquisition": {
            "file_start_date_yyyymmdd": _one("I", fileinfo, 16),
            "file_start_time_ms": _one("I", fileinfo, 20),
            "creator": string(_one("I", fileinfo, 60)),
            "creator_version_raw": _one("I", fileinfo, 56),
            "modifier": string(_one("I", fileinfo, 68)),
            "protocol_path": string(_one("I", fileinfo, 72)),
            "experiment_type": _one("h", protocol, 126),
            "file_guid_hex": fileinfo[40:56].hex(),
        },
        "dacs": dacs,
        "abf2_sections": sections,
        "unparsed_fileinfo_nonzero_offsets": [
            i for i in range(used_end, ABF2_FILEINFO_BYTES) if fileinfo[i]],
        "_epochs": epochs,
        "_synch": (synch["offset"], synch["count"]) if synch else None,
        "_tags": (tags["offset"], tags["bytes"]) if tags else None,
        "_header_bytes": ABF2_FILEINFO_BYTES,
    }
    return info


# --------------------------------------------------------------------------- common

def _sweeps(stream, info, file_size):
    nch = len(info["channels"])
    total = info["total_samples"]
    sample_bytes = 2 if info["data_format"] == "int16" else 4
    end = info["data_offset_bytes"] + total * sample_bytes
    if total <= 0:
        raise AbfError("The data section holds no samples")
    if end > file_size:
        raise AbfError(f"Data section needs {end} bytes but the file has {file_size} "
                       "(truncated?)")
    if total % nch:
        raise AbfError(f"{total} samples are not a whole number of {nch}-channel frames")
    synch = []
    if info["_synch"]:
        offset, count = info["_synch"]
        if offset + 8 * count > file_size or count > MAX_SECTION_ENTRY_COUNT:
            raise AbfError("Synch array lies outside the file (truncated?)")
        stream.seek(offset)
        raw = read_exact(stream, 8 * count)
        synch = [_unpack("ii", raw, 8 * i) for i in range(count)]
    mode = info["operation_mode"]
    if mode not in SUPPORTED_MODES:
        raise AbfError(f"Operation mode {mode} ({OPERATION_MODES.get(mode, 'unknown')}) "
                       "is not supported (verified: 3 gap-free, 5 episodic)")
    if mode == 3:
        return [{"sweep": 0, "first_frame": 0, "frames": total // nch,
                 "start_time_s": 0.0}], synch
    spe = info["samples_per_episode_all_channels"]
    episodes = info["header_actual_episodes"]
    if spe <= 0 or spe % nch or episodes <= 0 or episodes * spe != total:
        raise AbfError(f"Episodic layout inconsistent: {episodes} episodes x {spe} "
                       f"samples != {total} samples in the data section")
    if synch:
        if len(synch) != episodes or any(length != spe for _start, length in synch):
            raise AbfError("Synch array disagrees with the fixed episode length")
        starts = [start for start, _length in synch]
        if starts != sorted(starts):
            raise AbfError("Synch array start times are not monotonic")
    unit_us = info["synch_time_unit_us"]
    sweeps = []
    for sweep in range(episodes):
        start = None
        if synch and unit_us > 0:
            start = synch[sweep][0] * unit_us / 1e6
        elif not synch and info["episode_start_to_start_s"] > 0:
            start = sweep * info["episode_start_to_start_s"]
        sweeps.append({"sweep": sweep, "first_frame": sweep * spe // nch,
                       "frames": spe // nch, "start_time_s": start})
    return sweeps, synch


def read_header(path, max_bytes=MAX_FILE_BYTES):
    """Parse the header of an ABF1/ABF2 file into a JSON-ready summary.

    Parameters
    ----------
    path : str or pathlib.Path
        The .abf file.
    max_bytes : int, default 4 GiB
        Refuse larger files.

    Returns
    -------
    dict
        Variant, version, mode, data format, channels with names, units and
        scaling, per-channel sample interval, sweeps, DACs, epochs, sha256.
        Keys starting with ``_`` are internal and not part of the summary.

    Raises
    ------
    AbfError
        Wrong signature, unsupported version/mode/format, inconsistent or
        truncated sections.

    Examples
    --------
    >>> info = read_header("PYR5_rebound.abf")  # doctest: +SKIP
    >>> info["variant"], info["sweep_count"], info["sample_rate_hz"]  # doctest: +SKIP
    ('ABF1', 10, 10000.0)
    """
    path = Path(path)
    file_size = path.stat().st_size
    if file_size > max_bytes:
        raise AbfError(f"File of {file_size} bytes exceeds the {max_bytes}-byte limit")
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
        stream.seek(0)
        head = stream.read(8)
        if len(head) < 8:
            raise AbfError("File too short for an ABF signature")
        if head[:4] == b"ABF ":
            info = _parse_abf1(stream, head, file_size)
        elif head[:4] == b"ABF2":
            info = _parse_abf2(stream, head, file_size)
        else:
            raise AbfError(f"Not an ABF file: signature {head[:4]!r} "
                           "(expected b'ABF ' or b'ABF2')")
        sweeps, synch = _sweeps(stream, info, file_size)
    nch = len(info["channels"])
    for index, channel in enumerate(info["channels"]):
        channel["index"] = index
        channel["column"] = f"{channel['name']} ({channel['unit']})"
        channel["raw_column"] = f"{channel['name']} raw ({info['data_format']})"
    if info["sample_interval_us"] <= 0:
        raise AbfError("Non-positive sample interval")
    frames = [s["frames"] for s in sweeps]
    info.update({
        "format": "Axon Binary Format",
        "source_file": path.name,
        "source_size_bytes": file_size,
        "source_sha256": digest.hexdigest(),
        "operation_mode_name": OPERATION_MODES[info["operation_mode"]],
        "gap_free": info["operation_mode"] == 3,
        "channel_count": nch,
        "sample_rate_hz": 1e6 / info["sample_interval_us"],
        "sweep_count": len(sweeps),
        "samples_per_sweep": frames[0] if len(set(frames)) == 1 else frames,
        "sweeps": sweeps,
        "synch_array": [{"start": a, "length": b} for a, b in synch] or None,
        "epochs": _epoch_rows(info["_epochs"], frames[0], nch,
                              len(sweeps) if info["operation_mode"] != 3 else 1),
        "tags": None if not info["_tags"] else {
            "offset": info["_tags"][0], "bytes": info["_tags"][1],
            "note": "tag section saved verbatim; entries not decoded (no sample has tags)"},
        "scaling_formula": SCALING_FORMULA,
        "axes": {"sweep": "index", "sample_index": "index within sweep",
                 "time_s": "s from sweep start (sample_index * sample_interval)"},
    })
    return info


def summary(info):
    """Return the public (JSON) part of a header dictionary."""
    return {key: value for key, value in info.items() if not key.startswith("_")}


def iter_frames(stream, info, sweep, start=0, stop=None):
    """Yield (sample_index, raw_values_tuple) for one sweep, in file order.

    Parameters
    ----------
    stream : binary file object
        The open .abf file.
    info : dict
        Result of ``read_header`` for the same file.
    sweep : int
        Zero-based sweep index.
    start, stop : int, optional
        Half-open range of sample indices within the sweep.

    Yields
    ------
    tuple of (int, tuple)
        Sample index and one raw value per channel (int for int16, float for
        float32), in channel order.

    Examples
    --------
    >>> with open("PYR5_rebound.abf", "rb") as s:  # doctest: +SKIP
    ...     next(iter_frames(s, read_header("PYR5_rebound.abf"), 0))
    (0, (326, -1334))
    """
    sweeps = info["sweeps"]
    if not 0 <= sweep < len(sweeps):
        raise AbfError(f"Choose a sweep from 0 to {len(sweeps) - 1}")
    frames = sweeps[sweep]["frames"]
    stop = frames if stop is None else min(stop, frames)
    if not 0 <= start <= stop:
        raise AbfError(f"Invalid sample range {start}..{stop} (sweep has {frames})")
    nch = info["channel_count"]
    code = "h" if info["data_format"] == "int16" else "f"
    item = 2 if code == "h" else 4
    index = start
    stream.seek(info["data_offset_bytes"] + (sweeps[sweep]["first_frame"] + start) * nch * item)
    while index < stop:
        count = min(CHUNK_FRAMES, stop - index)
        values = array.array(code)
        values.frombytes(read_exact(stream, count * nch * item))
        if sys.byteorder == "big":
            values.byteswap()
        for k in range(count):
            yield index + k, tuple(values[k * nch:(k + 1) * nch])
        index += count


def physical(raw, channel):
    """Physical value of one stored sample of ``channel`` (see module docstring).

    Examples
    --------
    >>> physical(-1314, {"units_per_count": 0.030517578125})
    -40.10009765625
    >>> physical(-56.5, {"units_per_count": None})
    -56.5
    >>> physical(100, {"units_per_count": 0.5, "offset_units": -0.6})
    49.4
    """
    factor = channel["units_per_count"]
    if factor is None:
        return float(raw)
    return raw * factor + channel.get("offset_units", 0.0)


# --------------------------------------------------------------------------- CLI

def _prepare_output(folder, names, force):
    if folder.exists():
        if not force:
            raise AbfError(f"Output folder {folder} exists; use --force to replace "
                           "the reader's files in it")
        if not folder.is_dir():
            raise AbfError(f"{folder} is not a folder")
        for name in names:
            (folder / name).unlink(missing_ok=True)
    else:
        folder.mkdir(parents=True)


def extract(source, output, sweeps=None, start=0, stop=None, force=False,
            max_bytes=MAX_FILE_BYTES):
    """Write signals.csv, sweeps.csv, metadata.json and the original header.

    Returns the metadata dictionary written to metadata.json.
    """
    source = Path(source)
    output = Path(output)
    info = read_header(source, max_bytes)
    selected = list(range(info["sweep_count"])) if not sweeps else sorted(set(sweeps))
    for sweep in selected:
        if not 0 <= sweep < info["sweep_count"]:
            raise AbfError(f"Choose sweeps from 0 to {info['sweep_count'] - 1}")
    outputs = ["metadata.json", "signals.csv", "sweeps.csv", "metadata_original_header.bin"]
    if info["tags"]:
        outputs.append("tags_original.bin")
    _prepare_output(output, outputs, force)
    channels = info["channels"]
    dt_us = info["sample_interval_us"]
    rows = 0
    with source.open("rb") as stream:
        stream.seek(0)
        header_bytes = stream.read(min(info["data_offset_bytes"], 16 * 1024 * 1024))
        (output / "metadata_original_header.bin").write_bytes(header_bytes)
        if info["tags"]:
            stream.seek(info["tags"]["offset"])
            (output / "tags_original.bin").write_bytes(read_exact(stream, info["tags"]["bytes"]))
        with (output / "signals.csv").open("x", encoding="utf-8", newline="") as target:
            writer = csv.writer(target)
            writer.writerow(["sweep", "sample_index", "time_s"]
                            + [c["column"] for c in channels]
                            + [c["raw_column"] for c in channels])
            for sweep in selected:
                for index, raw in iter_frames(stream, info, sweep, start, stop):
                    writer.writerow([sweep, index, repr(index * dt_us / 1e6)]
                                    + [repr(physical(v, c)) for v, c in zip(raw, channels)]
                                    + [repr(v) for v in raw])
                    rows += 1
    with (output / "sweeps.csv").open("x", encoding="utf-8", newline="") as target:
        writer = csv.writer(target)
        writer.writerow(["sweep", "first_frame_in_data", "samples", "start_time_s"])
        for s in info["sweeps"]:
            writer.writerow([s["sweep"], s["first_frame"], s["frames"],
                             "" if s["start_time_s"] is None else repr(s["start_time_s"])])
    metadata = summary(info)
    metadata.update({
        "reader": {"name": READER_NAME, "version": READER_VERSION},
        "selection": {"sweeps": selected, "start_sample": start, "stop_sample": stop},
        "signals_rows": rows,
        "outputs": outputs,
    })
    with (output / "metadata.json").open("x", encoding="utf-8") as target:
        json.dump(metadata, target, ensure_ascii=False, indent=2)
        target.write("\n")
    return metadata


def main(argv=None):
    parser = argparse.ArgumentParser(prog="extract_abf", description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    inspect = sub.add_parser("inspect", help="Print a JSON summary of the recording")
    inspect.add_argument("source", type=Path)
    inspect.add_argument("--max-bytes", type=int, default=MAX_FILE_BYTES)
    ext = sub.add_parser("extract", help="Write tidy CSV + metadata.json to a fresh folder")
    ext.add_argument("source", type=Path)
    ext.add_argument("--output", type=Path, required=True)
    ext.add_argument("--force", action="store_true",
                     help="Reuse an existing folder, replacing only this reader's files")
    ext.add_argument("--sweep", type=int, action="append",
                     help="Zero-based sweep to extract (repeatable; default all)")
    ext.add_argument("--start", type=int, default=0, help="First sample index per sweep")
    ext.add_argument("--stop", type=int, help="Stop before this sample index per sweep")
    ext.add_argument("--max-bytes", type=int, default=MAX_FILE_BYTES)
    args = parser.parse_args(argv)
    try:
        if args.command == "inspect":
            print(json.dumps(summary(read_header(args.source, args.max_bytes)),
                             ensure_ascii=False, indent=2))
        else:
            metadata = extract(args.source, args.output, args.sweep, args.start, args.stop,
                               args.force, args.max_bytes)
            print(json.dumps({"output": str(args.output), "rows": metadata["signals_rows"],
                              "outputs": metadata["outputs"]}, indent=2))
    except (AbfError, OSError, struct.error) as error:
        print(f"ABF: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
