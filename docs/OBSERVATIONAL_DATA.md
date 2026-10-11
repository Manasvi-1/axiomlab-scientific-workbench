# Observational data in AxiomLab 0.5.0

`gw_strain_check` inspects a small, unfiltered detector-data window. It checks a recorded source identity, exact sample-grid timing, dimensionless units, payload integrity, and the quality flags covering the window. Its VERIFIED label is an import/quality contract. It does not establish detection significance, reconstruct a waveform, or estimate source parameters.

## Try the frozen public example

```sh
cd apps/axiomlab
python -m axiomlab run examples/gw_strain_check.json --out receipt.json
python -m axiomlab replay receipt.json
python -m axiomlab serve
```

Choose **GW: public H1 strain window** in the dashboard. The plot shows all 512 raw samples, relative times, source link and provenance status. Receipts contain the complete extracted window, so replay does not need network access or HDF5 software. A JSON file created by the importer can also be loaded with the dashboard's file control.

## Reproduce the original extraction

The fixture uses [GW150914-v3 in GWTC-1](https://gwosc.org/eventapi/html/event/GW150914/v3), dataset DOI [10.7935/82H3-HH23](https://doi.org/10.7935/82H3-HH23). Download the [versioned H1 HDF5 file](https://gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3/H-H1_GWOSC_4KHZ_R1-1126259447-32.hdf5) yourself and save it as `H1.hdf5`. The importer does not fetch URLs.

| Property | Pinned value |
|---|---|
| Source duration and rate | 32 seconds; 4096 Hz |
| Source GPS start | 1126259447 |
| Source size | 1,040,781 bytes |
| Source SHA-256 | `c5ea87beced5094b56b4d694f3a36e6d59f74d3a46e546b980a6a199d1f252a9` |
| Selected indices | `[62720, 63232)` |
| Selected GPS interval | `[1126259462.3125, 1126259462.4375)` |
| Payload SHA-256 | `f919d45d40eaacb7b6696ee2790ef3dad0d43a0785d3983242618bbc1732aab4` |

From the repository root, install the optional importer and create a new output file:

```sh
python -m pip install './apps/axiomlab[gwosc]'
python -m axiomlab import-gwosc H1.hdf5 --source-url https://gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3/H-H1_GWOSC_4KHZ_R1-1126259447-32.hdf5 --sha256 c5ea87beced5094b56b4d694f3a36e6d59f74d3a46e546b980a6a199d1f252a9 --offset-samples 62720 --samples 512 --out imported-window.json
python -m axiomlab run imported-window.json --out imported-receipt.json
python scripts/validate_observations.py --source H1.hdf5 --output reports/reproduced-observation.json
```

The output file must not already exist. The frozen example, all ten built-in tools and replay work with the standard library alone. Only parsing an HDF5 file needs `h5py`. The optional CI environment pins h5py 3.16.0 and NumPy 2.2.6 wheels with hashes for CPython 3.12 on Linux x86_64; these wheels are not bundled.

## Accepted profile and refusal rules

This first adapter accepts local 32-second sources at 4096 or 16384 Hz, with H1/L1/V1 metadata and the seven DQ/five injection-bit definitions used by the documented event-release format. Each request selects 16–512 consecutive samples. Source input is limited to 8 MiB; the existing 64 KiB calculation limit remains unchanged. Other durations, bit definitions and formats are unsupported.

Integer sample indices preserve subsecond GPS timing without rounding large floating-point timestamps. The selected window is half-open. Each one-second quality bin intersecting it must be present, including both bins when a window crosses a boundary. NaNs, infinities, missing samples, malformed metadata, incorrect units and digest mismatches are refused. The adapter neither resamples nor interpolates gaps.

The conservative policy requires all seven published quality flags and all five no-hardware-injection flags for every intersected second. A zero injection bit means the corresponding no-injection condition fails. This can reject data that a specialist analysis would use under a different policy; the policy is explicit and included in receipts. JSON checks return REJECTED when flags fail; CLI import refuses to create a usable output in that case.

The source-file hash is checked before HDF5 parsing. Internal soft/external links, virtual datasets, external raw storage and custom compression filters are not accepted in accessed datasets. Parsing happens only in the local CLI, with no HDF5 upload or server filesystem-reading endpoint. Use files from a trusted source and an expected digest; native HDF5 parsing is not a sandbox against arbitrary malicious files.

## Evidence and boundaries

[The recorded report](../reports/observational-validation.json) includes replay, import reproduction and a separate direct slice of the original HDF5. All samples matched exactly. Both extraction routes share h5py/HDF5 decoding, so this is not independent validation of detector calibration.

Core regression tests use the frozen JSON without downloads. Optional adapter tests create temporary HDF5 files to exercise failures, including gaps, bad timing, flags, links, size limits and overwrite protection. CI runs those tests in a separate dependency-equipped job.

A receipt's digest detects inconsistent edits. Someone can replace values and recompute a digest; this alone proves neither authorship nor authenticity. Only the complete exact bundled window is recognized against the code's pinned payload digest. Other inputs display **declared source**. Reproduce them from the original file when source authenticity matters.

Raw strain includes instrumental noise and has not been whitened or band-passed here. Quality flags do not eliminate every transient or calibration uncertainty. The current synthetic matched-filter and posterior examples remain separate from this observational import; passing this tool does not promote raw data to an astrophysical result.

## Data sources and attribution

- [GWOSC event metadata](https://gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3/), with a versioned file URL.
- [GWOSC technical details](https://gwosc.org/techdetails/), including quality/injection meanings and corrected historical releases.
- [GWOSC acknowledgement and license](https://gwosc.org/acknowledgement/): CC BY 4.0.
- R. Abbott et al., *Open data from the first and second observing runs of Advanced LIGO and Advanced Virgo*, SoftwareX 13 (2021), 100658, [DOI](https://doi.org/10.1016/j.softx.2021.100658).

The fixture contains a cropped selection of public LIGO Hanford data, serialized as JSON with source metadata and quality masks. No strain filtering or resampling was applied. Credit belongs to the original data providers. AxiomLab has no affiliation with or endorsement from LIGO, Virgo, KAGRA, or GWOSC. See the [packaged data notice](../apps/axiomlab/axiomlab/data/GWOSC_NOTICE.md).
