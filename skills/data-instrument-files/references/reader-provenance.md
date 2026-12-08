# Instrument reader provenance and tests

Contents: common contract · biology and microscopy · spectroscopy ·
chromatography and mass spectrometry · physics and photonics · materials and
thermal analysis · running the tests.

The bundled instrument readers are original Python implementations
distributed under the [MIT licence](../../../LICENSE). They are clean-room
work: the readers added in 2026-11 were reverse engineered from the bytes
of sample files and their paired exports, with no vendor documentation
(only netCDF follows its public specification); the earlier readers follow
the public descriptions named below. No code from other readers was opened
or copied. They require Python 3.10 or newer and the
standard library only. The licence applies to the delivered code. It does
not grant rights to vendor software, external documentation or sample
instrument data.

Status follows the [format catalogue](scientific-format-catalogue.md):
✅ verified against a paired export of the same measurement, 🟡 internal
checks only (header counts, hand-read bytes, physical sense), ❌ recognised
and refused.

## Common contract

The readers added in 2026-11 share one command-line contract: inspection
without `--output`, a new output folder with `metadata.json` recording
`source_sha256`, `--force` to replace an existing output, `--max-bytes` for
the input size limit, and exit status 2 with a one-line message for any
refused or damaged input. JSON printed on standard output is always UTF-8.

The five earlier readers keep their original interfaces; the gaps are
listed below. All of them also stop with exit status 2.

| Script | Gaps against the common contract |
|---|---|
| `extract_lif.py` | Subcommands `inspect` / `plane --out FILE`; no `source_sha256`, no `--force`. |
| `extract_wdf.py` | No `source_sha256`, `--force` or `--max-bytes`. |
| `extract_mzml.py` | Writes one JSON Lines target file; no `source_sha256`, `--force` or `--max-bytes`. |
| `inspect_bruker_tdf.py` | Writes one JSON target file; metadata and frame offsets only. |
| `extract_xrdml.py` | No `--force`. |

## Biology and microscopy

| Script | Basis and verification |
|---|---|
| `extract_lif.py` | Leica LIF v2 layout description and observed files. ✅ All 85 selected planes and the original XML compared with an independent reader in three files. |
| `extract_czi.py` | Sample bytes: segments, subblock directory, attachments. 🟡 Uncompressed subblocks only; dimension entries, pixel counts and metadata checked internally. No paired export. |
| `extract_nd2.py` | Sample bytes: ND2 chunk map layout. ✅ Metadata against a paired MATLAB `.mat`; 🟡 pixels. ❌ Old JPEG 2000 ND2. |
| `extract_oib.py` | Sample bytes: OLE2 container and FluoView INI streams. ✅ Metadata against the paired `.oif` to float round-off; 🟡 pixels. Synthetic OLE2 files test the container rules. |
| `extract_oir.py` | Sample bytes: FluoView OIR layout. ✅ One file pixel by pixel against an OME-TIFF export; 🟡 three others. ❌ Map acquisitions (e.g. `Map_A01`). |
| `extract_abf.py` | Sample bytes, ABF1 and ABF2. ✅ float32 and int16 sweeps match Clampfit CSV exports (Zenodo 10.5281/zenodo.14047871, CC-BY-4.0) within 1e-4; the instrument offset is added. |
| `read_ome_tiff_min.py` | TIFF 6.0 and OME-XML. Minimal reader (uncompressed and its own LZW decoder) used as the comparison side for OIR. |

## Spectroscopy

| Script | Basis and verification |
|---|---|
| `extract_opus.py` | Sample bytes: OPUS block directory and parameter blocks. ✅ Three files point by point: 12SA18_4 against DPT, JCAMP-DX and SPC exports, the Cu2 ATR pair and PEP. 🟡 The rest. One pair (Cu(trop3)OTf) is not the same spectrum as its DPT and is excluded from the comparison. |
| `extract_cary.py` | Sample bytes: Cary WinUV storage. ✅ Three DSW files against WinUV CSV exports; 🟡 BSW and BSK. |
| `extract_omnic.py` | Sample bytes: OMNIC SPA/SPG layout. ✅ Two SPA files against CSV exports; 🟡 SPG groups. |
| `extract_jws.py` | OLE2 container and observed JASCO data stream. ✅ One file against its Spectra Manager TXT; 🟡 three others. |
| `extract_witec.py` | Sample bytes: WITec Project tag tree. ✅ Stored values exact; grating-calibration (type 1) axes match a WITec table export within 1e-10 cm⁻¹. 🟡 Polynomial calibration (type 2) not compared. |
| `extract_wdf.py` | Renishaw WDF1 layout description and observed files. ✅ Intensities and axes of ten files against Renishaw's API; three text exports agree within their rounding. |

## Chromatography and mass spectrometry

| Script | Basis and verification |
|---|---|
| `extract_agilent_ch.py` | Sample bytes: ChemStation `.ch` v179 and v130 and OpenLab `.dx` packages. 🟡 Hand-read bytes, header scaling and peak reports; no AIA export of the same runs. |
| `extract_agilent_uv.py` | Sample bytes: DAD `.UV` v131. 🟡 Rebuilds the five `.ch` signals of the same run from the spectra. |
| `extract_agilent_ms.py` | Sample bytes: MSD `DATA.MS`. 🟡 Scan index, TIC and `RESULTS.CSV`. |
| `extract_masshunter_d.py` | Sample bytes: MassHunter `AcqData` files. 🟡 Internal counts and times. Contents.xml versions 1, 3 and 4 recognised; layouts without a decodable signal (v1 `MSScan.bin`, IMS) are explained or warned, not guessed. |
| `extract_thermo_raw.py` | Sample bytes: Finnigan `.raw`. ✅ v66 centroid, every point against ANDI `.cdf` exports of the same runs; 🟡 v57. Orbitrap: scan index only, ❌ spectra. |
| `extract_waters_raw.py` | Sample bytes: MassLynx `.raw` folders. ✅ MRM functions, every point against a MassLynx text export. |
| `extract_sciex_wiff.py` | OLE2 container and observed `.wiff.scan` blocks. ✅ MRM chromatograms and device traces match ProteoWizard on its test files (Enolase, old mass-range layout; PressureTrace1, device traces). ❌ non-MRM signal. |
| `extract_netcdf3.py` | Unidata netCDF-3 classic and 64-bit offset format and the ANDI conventions. ✅ Against the matching Thermo runs and synthetic files. |
| `extract_mzml.py` | PSI mzML 1.1. ✅ 64 spectra and seven chromatograms from four files against an independent reader. |
| `inspect_bruker_tdf.py` | Bruker TDF SQLite schema. ✅ Frame counts and times against a paired export. The binary signal is not decoded. |

## Physics and photonics

| Script | Basis and verification |
|---|---|
| `extract_spc.py` | Sample bytes and their exports. ✅ SPC-150 against its ASCII export (`test_noise.asc`) and SPC-630 against Photon-HDF5, every record. ❌ SPC-QC-004. |
| `extract_sdt.py` | Sample bytes. ✅ FLIM block matches the photon-image ASCII export pixel by pixel (skalalab/cell-analysis-tools test file, used locally only); numbered `data_block_NNNNN` members accepted. |
| `extract_ptu.py` | Bit analysis of the samples: tagged header and record types for PicoHarp, HydraHarp v1/v2, MultiHarp and TimeHarp 260 P. 🟡 Real files internally (overflows, markers, monotonic time tags). `--image` intensity matches the paired reference image except for that image's one-line shift (same photon total). Synthetic files test overflow, truncation, unknown types and order. |
| `extract_phu.py` | Sample bytes: tagged header and histogram tags. 🟡 Bin sums against the header integral; the probe identifies PHU, PTU and unknown signatures. |
| `extract_fbd.py` | Sample bytes, one firmware header (no vendor document). 🟡 Internal and against the `.jrn` journal. |
| `extract_wfm.py` | Sample bytes, `WFM#003` (no vendor document used). 🟡 Hand values and the settings stated in the sample's README; single and FastFrame. |

## Materials and thermal analysis

| Script | Basis and verification |
|---|---|
| `extract_xrdml.py` | Malvern PANalytical XRDML 1.6 and 2.1 schemas. ✅ 7,226 points from three real samples against an independent reader. Omega scans synthetic only. |
| `extract_bruker_brml.py` | BRML ZIP and XML. ✅ Against TXT, CSV and two RAW4 of the same scans. |
| `extract_bruker_raw.py` | Sample bytes: RAW1.01 and RAW4.00. ✅ Against UXD, BRML, CPI and XLS exports. |
| `extract_bruker_uxd.py` | UXD v2 text. ✅ One variant against its RAW; 🟡 two others. |
| `extract_rigaku_ras.py` | RAS text blocks. ✅ Against RASX, TXT, XY and ASC exports. Synthetic files test Shift-JIS headers and refusals. |
| `extract_rigaku_rasx.py` | RASX ZIP, profile and XML conditions. ✅ Against TXT and XY. |
| `extract_rigaku_raw.py` | Sample bytes: SmartLab Studio binary `.raw`. ✅ Two against their RASX; 🟡 three. |
| `extract_ta_tri.py` | Sample bytes: TRIOS `.tri`. ✅ DSC against CSV and rheometer against TXT; 🟡 TGA. |

## Running the tests

The tests live in `evals/readers/<field>/` and need `pytest` (NumPy for a
few array checks). Sample instrument files are not distributed with the
plugin: their redistribution rights were not checked.

```text
python -m pytest evals/readers
```

Without samples, only the synthetic tests run (packed byte by byte in the
test files) and every test that needs a real file is skipped with the
reason "needs real samples". To run the full suite, point
`DATA_FORMAT_SAMPLES` at a folder with one subfolder per field
(`biology`, `chromatography`, `materials`, `physics`, `spectroscopy`),
each holding the samples and the `manifest.csv` the tests name:

```text
DATA_FORMAT_SAMPLES=/path/to/data-format-samples python -m pytest evals/readers
```

For a new instrument or variant, record the specification edition, the
exporting application and version, the values and units matched, and any
layout left unsupported, and add a test for it.
