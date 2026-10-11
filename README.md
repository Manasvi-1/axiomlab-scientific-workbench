# AxiomLab

**Exact arithmetic, reproducible scientific workflows, and traceable results.**

AxiomLab is a scientific computing workbench that brings calculation, verification, and execution records into one local workflow. Its browser dashboard, HTTP API, and command-line interface support four exact-arithmetic tools, six gravitational-wave numerical experiments, and an observational strain checker. The GW tools cover inspiral timing, synthetic waveforms, matched filtering, conditional amplitude inference, and noise sensitivity. Calculation records preserve inputs, verification outcomes, and source fingerprints, so results can be reviewed, exported, and replayed.

For broader scientific work, the distribution includes all **50 BootLoops 1.0.1 packages** and **six pinned upstream repositories**. AxiomLab adds locked dependency setup, environment diagnostics, source integrity verification, isolated test execution, and structured validation reports. Upstream implementations, authorship, and licenses remain intact.

The project is designed for researchers, students, and developers who need to reproduce a calculation, examine the evidence behind a result, or run scientific tools in a documented environment.

[Quick start](#quick-start) · [Scientific toolkit](#scientific-toolkit) · [Validation](#validation-and-test-coverage) · [API reference](apps/axiomlab/docs/API.md) · [Contributing](CONTRIBUTING.md)

![AxiomLab dashboard](apps/axiomlab/docs/dashboard-desktop.png)

*Screenshot from the preceding exact-tool release; GW dashboard visual validation is tracked separately.*

## Core capabilities

| Capability | What it provides |
|---|---|
| Exact computation | Rational arithmetic and complex values where supported, with explicit checks for each of the four calculation tools |
| Inspectable verification | Exact residuals, comparison checks, held-out fit checks, and checks of declared data ancestry |
| Replayable results | Persistent SQLite history, exportable JSON receipts, input and source fingerprints, and calculation replay |
| Controlled execution | Worker deadlines, a bounded request queue, and explicit records of failed or interrupted runs |
| Reproducible setup | Pinned source revisions, dependency versions and hashes, environment checks, and a SHA-256 source inventory |
| Transparent validation | Reports that distinguish successful checks, skip notices, missing prerequisites, and timeouts |

The application runs locally with Python's standard library. It requires no model account, API key, or external service. The broader scientific toolkit has its own documented dependencies.

## Quick start

From the repository directory, run:

```sh
python3 workbench.py app
```

Open [localhost:8765](http://127.0.0.1:8765). The application needs **Python 3.11 or newer** and has no third-party Python dependencies. On Windows, use `python` if `python3` is unavailable.

| Tool | Purpose |
|---|---|
| Polynomial integration | Compute and verify an exact polynomial integral |
| Linear systems | Solve with exact arithmetic and check the residual |
| Polynomial fitting | Fit training points and check held-out points, including real and imaginary components |
| Root intervals | Check a real polynomial's root bracket and return an interval |

Run history is stored locally in SQLite. Reports include the inputs, verification outcome, and information needed to replay the calculation. See the [application guide](apps/axiomlab/README.md) and [API reference](apps/axiomlab/docs/API.md).

The dashboard covers all fourteen tools, with downloadable receipts and independent numerical comparisons for the GW experiments. The full toolkit uses the Python, Julia, and native interfaces documented by each scientific package.

## Gravitational-wave experiments

Version 0.4.0 adds noise sensitivity and bounded replay admission to the standard-library reference pipeline with explicit Fourier conventions, known-signal recovery, seeded noise calibration, and a checked Gaussian amplitude posterior. Numerical agreement, input uncertainty and model limitations are reported separately. These are bounded synthetic experiments, not an observational detection pipeline.

```sh
cd apps/axiomlab
python -m axiomlab run examples/gw_matched_filter.json --out receipt.json
python -m axiomlab replay receipt.json
```

A 512-trial prior-predictive campaign recovered 90.04% coverage for nominal 90% amplitude intervals under its declared Gaussian model. Deliberately wrong timing, SNR and evidence are rejected. See [methods and validation](docs/GRAVITATIONAL_WAVES.md), [recent research](docs/RESEARCH.md), and the [development roadmap](docs/ROADMAP.md).

## Validated experiment platform

Version 0.6.0 adds a four-chain amplitude sampler, bounded experiment graphs with atomic checkpoints and semantic recovery, optional pinned LALSimulation comparison, six-scenario uncertainty validation, credential-filtered workers and a CycloneDX source/lock inventory. See [contracts, commands and evidence](docs/EXPERIMENT_PLATFORM.md). The new application suite discovers 174 tests; optional HDF5 tests run separately in CI.

## Public observational data

Version 0.5.0 adds a local GWOSC HDF5 importer, a frozen public GW150914 H1 window, exact sample-grid GPS timing, source and payload hashes, and checks of every intersected data-quality mask. The dashboard previews raw strain and loads request JSON files. Read the [import guide and evidence](docs/OBSERVATIONAL_DATA.md). Import checks establish the stated data contract; they do not claim a detection. HDF5 import has an optional dependency; the bundled example and replay remain dependency-free.

## Independently retained audit checkpoints

AxiomLab can pin the local SQLite event chain to an externally retained SHA-256 checkpoint. This detects a historical rewrite when the previously saved checkpoint remains protected. Creation and verification reserve SQLite's writer slot to prevent cooperating database writers from changing the audited history mid-check.

```sh
cd apps/axiomlab
python -m axiomlab anchor --db axiomlab-data.sqlite3 --out checkpoint.json
python -m axiomlab verify-anchor --db axiomlab-data.sqlite3 --anchor checkpoint.json
```

Keep the checkpoint outside the database's write domain. It is **not a signature, a trusted timestamp, or proof of scientific validity**. See [the operational threat model](docs/AUDIT_ANCHORS.md).

## Robustness and local security

The noise-sensitivity tool compares conditional amplitude intervals across PSD assumptions and shows the changes in the dashboard. A 1,536-inference stress campaign demonstrates that underestimating noise lowers nominal 90% interval coverage to 60.35%, while correcting the known noise variance restores 90.82% coverage. Every arithmetic check passes in both cases: the experiment makes model risk visible. See [the reproducible robustness report](docs/ROBUSTNESS.md).

The local API now bounds connection threads, shares one worker between queued calculations and replay, accepts larger exported receipts, rejects ambiguous HTTP framing and non-finite JSON, and serves the dashboard under a strict Content Security Policy. See [Security](SECURITY.md) for the threat model and tested controls.

## Scientific toolkit

The tested environment is **Linux x86_64 with Python 3.12**. Use WSL2 on Windows.

```sh
python3 workbench.py verify-source
python3 workbench.py setup
.venv/bin/python workbench.py doctor
.venv/bin/python workbench.py list
.venv/bin/python workbench.py test coalescer gatekeeper cutbasis
```

Setup creates `.venv` and installs the versions and artifact hashes recorded in the lock file. The optional `--simulation` flag adds msprime, tskit, and numba. `--pari` adds the pinned cypari2 bridge wheels for CPython 3.12 on Linux x86_64.

Native engines and reference datasets are installed separately. Start with [engine setup](docs/ENGINES.md) and [data requirements](docs/DATA_REQUIREMENTS.md), then read the relevant package's `GUIDE.md`.

To run a package command through the workbench:

```sh
.venv/bin/python workbench.py run coalescer coalescer.py --test
```

This configures the package's Python paths and forwards the remaining arguments. It runs trusted local code; it is not an interface for executing untrusted jobs.

## Validation and test coverage

The latest completed main-branch [CI run](https://github.com/Manasvi-1/axiomlab-scientific-workbench/actions/runs/38164073297) passed all 12 jobs on v0.11.0, including the complete application suite, separate HDF5 importer checks, dashboard browser smoke tests, selected toolkit batteries, container checks, and release packaging. The current v0.12 checkout discovers 189 application tests and 29 distribution tests; the 12 optional HDF5 tests require the pinned importer environment. CI also verifies all 4,038 pinned upstream files. The run's scope and remaining gates are summarized in [CI validation](docs/CI_VALIDATION.md).

The scientific results combine a full Python run with separate Julia and PARI runs:

| Outcome | Packages |
|---|---:|
| Battery passed without detected skip notices | 18 |
| Battery passed with skip notices | 27 |
| Blocked by required research data | 3 |
| Blocked by the test host's process isolation | 2 |

That historical record has **45 successful battery exits out of 50**. The [updated evidence-closure record](reports/evidence-closure/combined-results.json) adds compatible-host process runs and now has **47/50 successful exits**: 18 PASS, 29 PASS_WITH_NOTICES and 3 BLOCKED_DATA. Scientific coverage remains incomplete. Some external-engine checks were skipped, and the separate JaCKandJill suite has no completed overall verdict. A successful battery establishes what its recorded checks exercised; it does not validate every computation the package can perform.

The [validation report](docs/VALIDATION.md) contains every package result, the exact environments, raw logs, and remaining limitations. Its [combined JSON record](reports/delivery/combined-results.json) can be inspected programmatically.

Run all registered batteries:

```sh
.venv/bin/python workbench.py test --jobs 4 --timeout 600
```

Require complete declared coverage:

```sh
.venv/bin/python workbench.py test --prepare-julia --require-complete --timeout 900
```

The strict command returns nonzero if a package is blocked or reports skip notices. Missing prerequisites remain visible in the report.

## Repository layout

| Path | Contents |
|---|---|
| `apps/axiomlab/` | Dashboard, API, CLI, exact-arithmetic engine, and application tests |
| `workbench.py` | Setup, environment checks, source verification, package commands, and battery runner |
| `vendor/bootloops/` | BootLoops 1.0.1: 50 toolkit packages, house engines, operations tools, and fixtures |
| `vendor/jackandjill/` | Published JaCKandJill / phyloexact source and fixtures |
| `vendor/kira/`, `vendor/blade/`, `vendor/amflow-cpp/` | Published engine forks and their build instructions |
| `vendor/skills/` | Published agent instructions, included as files; no skills are activated automatically |
| `docs/` | Setup, validation, data requirements, and publishing notes |
| `reports/` | Recorded test output and environment details |
| `scripts/` and `tests/` | Release tooling and its tests |
| `UPSTREAM.lock.json` | Six source commits and a per-file SHA-256 inventory |

The upstream directories stay side by side because some tools resolve dependencies through that layout. Their source files and notices are unchanged from the pinned commits.

## Development

```sh
python3 -m unittest discover -s tests -v
python3 scripts/release_check.py
cd apps/axiomlab
python3 -m unittest discover -s tests -v
```

GitHub Actions definitions cover the application, distribution, and selected scientific batteries. A separate manual workflow requests complete toolkit coverage. Its result depends on available engines and data; the application checks are a separate measure.

The Dockerfile provides a tested, non-root Python CLI environment. CI builds it, verifies pinned sources and runs the core application tests inside it. Native engines, optional HDF5 dependencies and reference datasets have separate requirements. Successful main-branch CI also produces a checked source ZIP and checksum.

Contributions should include a small reproducible case and explain what was checked. Read [CONTRIBUTING.md](CONTRIBUTING.md) before updating a source snapshot, and [SECURITY.md](SECURITY.md) before using unfamiliar inputs. Publishing and release commands are in [docs/PUBLISH.md](docs/PUBLISH.md).

## Credits and licenses

AxiomLab is an independent application and distribution layer built around the published BootLoops toolkit. Scientific algorithms, engine implementations, and upstream package documentation remain the work of their credited authors. Original source snapshots and license notices are preserved.

The bundled public strain excerpt retains [GWOSC's CC BY 4.0 terms](apps/axiomlab/axiomlab/data/GWOSC_NOTICE.md). AxiomLab's application and distribution tooling use the [MIT license](LICENSE). Files under `vendor/` retain their own licenses, including MIT, CC BY 4.0, GPL, BSD, and the documented component-specific terms. The root license does not replace them.

Read [NOTICE](NOTICE) and [THIRD_PARTY.md](THIRD_PARTY.md) for the attribution and license map. This project is not affiliated with or endorsed by BootLoops or its authors.

Version 0.7.0 adds two-parameter amplitude/noise Gibbs inference, rank-normalized folded diagnostics with bulk/tail ESS, and covariance-aware taper/linear-correlation checks. Independent pinned ArviZ/SciPy validation and prior-predictive calibration are described in [INFERENCE.md](docs/INFERENCE.md). These bounded models do not complete general astrophysical parameter inference.

Version 0.8.0 adds declared AR(1) joint inference and exact simultaneous coverage bounds. The fixed synthetic campaign supports coverage above 98% under a 99% confidence procedure, while wrong-noise and insufficient-evidence controls fail. See [scope, evidence and complete test gates](docs/CORRELATED_CONFIDENCE.md). No universal confidence percentage is claimed.

Version 0.9.0 adds conditional one-step AR(1) prediction and numerically evaluated Student-t amplitude/predictive intervals, retaining finite-draw intervals. The fixed forecast campaign has 99% simultaneous coverage lower bounds above 98%; its omitted-conditioning control fails. See [contracts and evidence](docs/PREDICTION.md).

Version 0.11.0 adds bounded stationary covariance-lag support for tapered projections, positive-definiteness checks, independent full-matrix references and synthetic coverage calibration. See [contracts and calibration evidence](docs/CORRELATED_CONDITIONING.md).

Version 0.12.0 expands the optional specialist reference lab with aligned-spin TaylorF2 discrepancy cases and a tested PSD-weighted overlap implementation. The production AxiomLab waveform remains Newtonian and nonspinning; the new comparisons do not claim a validated spin waveform or detector-noise search. See [phase-13 contracts and evidence](docs/EXPERIMENT_PLATFORM.md#012-specialist-comparison-expansion).
