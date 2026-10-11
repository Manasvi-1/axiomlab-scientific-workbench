# AxiomLab

> Distribution update (2026-10-09): the comparison below is historical and targets BootLoops 1.0. BootLoops 1.0.1 fixes its error/refusal classification. The full distribution includes 1.0.1; do not describe that historical issue as an unfixed advantage over the current upstream release.

**A local application for exact calculations, gravitational-wave numerical experiments, and reproducible evidence.**

Built from scratch for Manasvi Gowda P. Version 0.13.0. Python 3.11+; no third-party runtime dependencies, paid service, model account, or API key required.

This release includes a Python calculation engine, browser dashboard, HTTP API, CLI, persistent SQLite run history, deadline-controlled workers, hash-linked audit records and automated tests. It does **not** reproduce BootLoops' 50 scientific packages, advanced physics engines or research results. Its demonstrated improvements concern two specific verification behaviors; overall scientific superiority has not been established.

## Start in two minutes

1. Extract this project folder.
2. Open a terminal in the extracted folder.
3. Check `python --version` (3.11 or newer).
4. Run:

```sh
python -m axiomlab serve
```

Open **http://127.0.0.1:8765** on the same computer. On Windows, you can instead double-click `start.bat` if Python is installed with the `py` launcher. On macOS/Linux, run `sh start.sh`. Press Ctrl+C in the terminal to stop.

The source-tree launch needs no installation. Optional install for a reusable `axiomlab` command: `python -m pip install .` (this uses setuptools as the build backend). Windows and macOS launcher files are included; runtime/browser tests for this delivery were performed on Linux only.

## First demo

Choose **Complex polynomial integral** and click **Run verification**. The input describes `1 + 2i + 3x`, integrated from 0 to 1. The exact result is `5/2 + 2i`.

Then choose **Control: incorrect imaginary part**. Its proposed result is `5/2 + 3i`. The real part agrees, but the imaginary part does not: the application returns **REJECTED**.

Choose **Control: contaminated evidence** to see a fit blocked because a training sample and a check sample share declared source ancestry.

You can inspect every check, download the receipt, replay the computation, view earlier runs and check the local event chain from the dashboard. Screenshots of the tested interface are in `docs/`.

## Supported mathematics

| Tool | Inputs and limits | What VERIFIED means |
|---|---|---|
| `integrate_polynomial` | Up to 13 exact rational-complex coefficients; rational real bounds | Antiderivative agrees exactly with interpolatory quadrature, and any supplied candidate agrees in both components |
| `solve_linear` | Square rational-complex system; 1–6 unknowns | Elimination agrees with Cramer's rule, and candidate residual is exactly zero in both components |
| `fit_polynomial` | Degree 0–8; exactly degree+1 training points; 2–20 held-out points | Fitted polynomial agrees exactly at all supplied held-out points, with disjoint declared data ancestry |
| `root_bracket` | Real rational polynomial; sign-changing interval; 1–128 bisections | Output interval contains a real root by continuity and exact endpoint signs, with the requested width bound |

Use ascending coefficient order: `["2", "3", "4"]` means `2 + 3x + 4x²`. Inputs use integers or quoted decimal/fraction strings such as `"0.1"`, `"1/3"`. A complex value is `{"re":"1/3","im":"2"}`. For these four exact tools, floating-point JSON values are refused, preventing accidental binary rounding at the API boundary. Decimal strings are exact rational numbers, not claims about physical measurement accuracy.

Singular systems, unsupported fields and missing data are explicitly refused. Root intervals do not imply uniqueness. Finite held-out agreement is not proof of a universal identity. The polynomial tools do not handle arbitrary transcendental integrands or measurement noise.

## What is stronger, and what is not claimed

The reproducible comparison in `docs/bootloops-comparison.json` uses the actual BootLoops source at commit `66b680ce742e654cfe86da4f072a69061fe182b1`.

| Targeted behavior | BootLoops path tested | AxiomLab behavior |
|---|---|---|
| Linear real values with inconsistent imaginary values | Gatekeeper's default CV intentionally fits the real projection and reports certified | Polynomial fit checks both components and returns REJECTED |
| Unexpected error in a data-gated task | Test runner labels an unrelated RuntimeError as REFUSED (by design) | Exception classifier retains ERROR, distinct from MISSING_INPUT and MISSING_DEPENDENCY |

The first comparison uses different fitting partitions (leave-one-out versus an explicit train/check split). It demonstrates component coverage, not an equal-method accuracy or speed benchmark. The second exercises the upstream runner and AxiomLab's classifier. AxiomLab's worker and API are tested separately. Both limitations are recorded in the comparison evidence.

Additional implemented controls include duplicate coordinate rejection after rational normalization, declared data-lineage checks, pre-run policy recording, input/source hashes, replay checks and persistent run/event consistency checks. These are useful design choices, not proof that every BootLoops workflow lacks equivalent safeguards.

## Command line

```sh
python -m axiomlab run examples/integral.json --out integral-receipt.json
python -m axiomlab replay integral-receipt.json
python -m axiomlab run examples/rejected_imaginary.json
python -m axiomlab audit --db axiomlab-data.sqlite3
python -m axiomlab serve --port 9000 --db another-project.sqlite3
```

`run` returns exit 0 for VERIFIED, 1 for a non-verified outcome, and 2 for input/file/CLI errors before execution. `replay` returns exit 0 when the semantic report is reproduced. It compares inputs, implementation fingerprint, policy and computed results; elapsed runtime is deliberately not required to match.

## HTTP API

The API is served by the same process as the dashboard. Read `docs/API.md` for request examples and the local session token. It is intentionally bound to loopback for single-user local use. An external coding agent can call the API or CLI; no LLM agent is embedded or silently connected.

| Endpoint | Purpose |
|---|---|
| `GET /api/health` | Version and supported tools |
| `GET /api/runs` | Latest 100 runs |
| `POST /api/runs` | Queue a computation; returns a run ID |
| `GET /api/runs/{id}` | State, request and report |
| `GET /api/runs/{id}/report` | Exportable run receipt |
| `POST /api/replay` | Recompute an exported receipt |
| `GET /api/audit` | Check run/event consistency and the event hash chain |

## Evidence and outcomes

State transitions: QUEUED → RUNNING → one terminal outcome. Terminal outcomes are VERIFIED, REJECTED, INPUT_ERROR, MISSING_INPUT, PROVENANCE_ERROR, MISSING_DEPENDENCY, TIMEOUT, or ERROR. Skips are never converted into verified results. MISSING_DEPENDENCY exists in the classifier, although all fourteen built-in calculations use only Python's standard library.

Each queued event records the input, its hash and the verification policy before calculation. The terminal event records the report and its hash. Source fingerprints cover application Python modules. They are not digital signatures. A server restart marks unfinished jobs as interrupted errors; it does not pretend those calculations finished. Only one server may own a database at once.

The API queue admits at most 32 pending/running jobs and processes submitted calculations serially. Each worker has an 8-second wall deadline; the CLI allows a custom deadline up to 60 seconds. These are bounded jobs, not a hardened sandbox or an OS memory quota. There is no support for executing arbitrary plugins or uploaded code.

## Run the tests

```sh
python -m unittest discover -s tests -v
```

No pytest installation is required. Tests include known and planted mathematical answers, wrong real/imaginary candidates, shared ancestry, cyclic provenance, numeric coordinate aliases, invalid input, actual worker timeout, receipt tampering, concurrent SQLite writes, restart recovery and the full HTTP run/export/replay flow.

Optional browser test (development only): install Playwright and its Chromium browser, start the app, then run `node tests/browser_smoke.cjs`. It exercises all six dashboard examples, replay, receipt download, audit and a 390-pixel mobile viewport. See `docs/test-results.txt` and `docs/browser-results.json` for the actual delivery results.

Optional BootLoops comparison:

```sh
# In an environment where the upstream Gatekeeper dependency mpmath is installed:
python scripts/compare_bootloops.py /absolute/path/to/bootloops
```

The application itself does not import or need BootLoops. The optional comparison imports upstream code only to measure those two behaviors.

## Project map

- `axiomlab/core.py`: exact arithmetic, four tools, checks and input contracts.
- `axiomlab/runtime.py`, `worker.py`: deadline-controlled execution, reproducibility and replay.
- `axiomlab/store.py`, `lease.py`: persistent runs, audit chain and exclusive server database ownership.
- `axiomlab/server.py`: local HTTP API and bounded submission queue.
- `axiomlab/static/index.html`: responsive dashboard with no external assets.
- `examples/`: runnable JSON inputs, including an intentionally incorrect candidate.
- `tests/`: automated arithmetic, system and browser tests.
- `scripts/compare_bootloops.py`: narrow upstream behavior comparison.
- `docs/`: architecture, API reference and measured verification evidence.

## Limits and next expansion

The application is suitable for local experimentation and demonstrations within its stated contracts. It has not been independently audited for scientific or security-critical use. Lineage is supplied by the caller: graph checks can reject declared contamination but cannot detect a dishonest or incomplete external history. Distinct checking routes still share exact-arithmetic code and, in some cases, mathematical identities; those shared foundations are stated in every contract. Local hashes detect inconsistent edits but cannot stop an attacker who rewrites the entire database and recomputes all hashes.

There is no embedded foundation model, arbitrary-function symbolic engine, distributed cluster scheduler, authentication for multiple users, Internet deployment, or reimplementation of all BootLoops packages. The next scientific expansion should add a complete tool contract and an independently justified verifier, not merely a new algorithm with a success flag. The current fourteen-tool system is usable within its declared contracts; the broader scientific replacement remains future work.

## License and attribution

The original implementation here is MIT-licensed; see LICENSE. It uses standard exact arithmetic, Gaussian elimination, Cramer's rule, polynomial interpolation, quadrature and bisection. BootLoops motivated the verification requirements and is credited in the comparison documentation; no BootLoops source is included in this application. There is no affiliation with or endorsement by its authors.


## Gravitational-wave tools

Version 0.3.0 added inspiral timing, synthetic waveforms, circular matched filtering and conditional Gaussian amplitude inference. Choose a GW preset in the dashboard or run `python -m axiomlab run examples/gw_matched_filter.json`. See [methods, conventions and limits](../../docs/GRAVITATIONAL_WAVES.md). These tools use floating-point arithmetic, independent numerical comparisons and explicit noise assumptions; they do not claim observational detection confidence.

Version 0.4.0 adds `gw_sensitivity` and a plotted comparison of conditional intervals. [Robustness](../../docs/ROBUSTNESS.md) documents the noise-misspecification campaign; [Security](../../SECURITY.md) documents bounded admission and strict browser protections.

Version 0.5.0 adds `gw_strain_check`, a local optional HDF5 importer, a public GW150914 H1 fixture and raw-data visualization. [Observational data](../../docs/OBSERVATIONAL_DATA.md) includes the exact source, hashes, reproduction steps, CC BY attribution and supported profile. The core remains standard-library-only; parsing HDF5 requires the `gwosc` extra.

## Experiment platform (0.6.0)

The dashboard includes a fixed-template four-chain amplitude sampler. The CLI supports bounded experiment graphs, durable checkpoints, cached-stage semantic replay and a versioned capability registry. [Methods, examples and limits](../../docs/EXPERIMENT_PLATFORM.md) also document optional specialist comparison, expanded uncertainty validation and worker containment.

## Correlated noise and coverage evidence (0.8.0)

The joint inference model accepts a separately declared known AR(1) correlation. `calibration_bound` computes exact simultaneous lower bounds on declared fixed-trial coverage counts and rejects insufficient evidence. Three new presets include a wrong-noise negative control. See [contracts and reproducible validation](../../docs/CORRELATED_CONFIDENCE.md); a requested credible level is not a universal confidence score.

## One-step prediction (0.9.0)

Choose the AR(1) one-step forecast preset or set `prediction_mode` to `ar1_next_sample` in `gw_joint_inference`. `probe_template` is the next template sample; the correlation must be declared. `analytic_credible_interval` evaluates the analytic Student-t distribution numerically, while `credible_interval` retains the finite-draw estimate. The dashboard shows both. See [prediction contracts and measured evidence](../../docs/PREDICTION.md).

## Stationary covariance taper variance (0.11.0)

Choose the general stationary covariance preset. `gw_conditioning` accepts up to 128 samples with one declared normalized covariance value per lag, checks the implied Toeplitz matrix for strict positive definiteness, and requires independent correlation-source ancestry. The dashboard compares covariance-aware variance against two ignored-covariance assumptions. AR(1), white-noise behavior and linear correlations remain available. See [contracts and fixed calibration evidence](../../docs/CORRELATED_CONDITIONING.md).

## Specialist waveform and filter comparisons (0.13.0)

The optional pinned LALSimulation campaign includes 40 aligned-spin TaylorF2 discrepancy cases across five mass pairs and eight representative component-spin pairs. Its fixed 3.5PN phase and leading-order amplitude expose aligned, anti-aligned, mixed-sign and single-spin cases. Results describe differences from the current Newtonian nonspinning application waveform; they do not imply spin support in the application.

The optional `scripts/validate_reference.py` campaign retains 30 pinned, zero-spin Newtonian comparisons and adds 40 stratified aligned-spin TaylorF2 cases through 3.5PN phase order. The application reference module also computes a bounded PSD-weighted, phase-maximized overlap on declared aligned frequency bins. Spin cases are reported as model discrepancies because the AxiomLab waveform remains Newtonian and nonspinning; they do not validate an AxiomLab spin waveform. The filter comparison uses an explicitly flat PSD and does not maximize over time or represent detector noise.

Install the pinned specialist wheel in its documented CPython 3.12 Linux x86_64 environment before running `python scripts/validate_reference.py`. The comparison is optional and is not loaded by dashboard requests or the core runtime.
