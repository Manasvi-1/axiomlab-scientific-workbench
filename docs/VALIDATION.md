# Delivery validation — AxiomLab Scientific Workbench 0.2.0

Validation date: 2026-10-09 UTC (2026-10-10 in India).

## Result

**All 4,038 pinned files from six upstream repositories are included unchanged.**
The catalog includes all 50 packages published in BootLoops 1.0.1. This is
complete published source coverage for those snapshots, not a from-scratch
rewrite or proof that every scientific feature works.

**45 of 50 declared toolkit batteries exited successfully across the recorded
environments.** Of these, 18 produced no detected skip notices and 27 produced
skip notices. Three packages are blocked by real research inputs and two by
this host's process-ID isolation. There are no FAILED, TIMEOUT or INTERNAL_ERROR
rows in the combined final record. Full coverage has **not** passed.

The [combined machine-readable record](../reports/delivery/combined-results.json)
links every row to its original report. It combines a full Python run with
explicit separate Julia and PARI runs. It is not a single run with every engine
installed. The full earlier delivery run and its failures remain under
`reports/delivery/results.json` as historical evidence; use the combined record
for this release's outcome.

## Classification correction — 11 October 2026

The combined record now classifies `wayfinder` as PASS_WITH_NOTICES because its
retained pytest progress contains `s` markers. Raw reports and logs remain unchanged;
this is a correction to recorded evidence, not a new scientific battery run.
The classifier now recognizes compact pytest skip progress. Six new regression
controls and the twelve existing status-classification tests passed locally.
A retained log tail cannot establish complete coverage merely by omitting notices.

## Application and distribution checks

| Check | Result / evidence |
|---|---|
| AxiomLab app automated suite | 58 tests passed in this release; [log](../reports/delivery/application-tests.log) |
| Distribution automated suite | 23 tests passed, including corrupted source/license detection, hidden exceptions, incomplete checks and actual timeout handling; [log](../reports/delivery/distribution-tests.log) |
| Python installer | Core, simulation and PARI wheel hash-locked installations succeeded; `pip check` passed; [log](../reports/delivery/setup.log) |
| Source inventory | Six exact commits and every published file hash verified; [record](../reports/delivery/source-integrity.json) and [lock](../UPSTREAM.lock.json) |
| Strict coverage exit | A real galois missing-data run returned exit 2 under `--require-complete`; [record](../reports/delivery/strict-gate-exit.json) |
| Browser checks | The unmodified app's earlier browser evidence covers six examples, downloads, replay, audit checks and mobile layout; [record](../apps/axiomlab/docs/browser-results.json) |
| Release hygiene | Pinned-source bytes, tracked inventory, required notices, file sizes and common credential patterns are checked by `python3 scripts/release_check.py` |

PASS indicates that the declared battery exited zero. It does not prove every
branch, every mathematical claim, or every external engine. PASS_WITH_NOTICES
is a conservative output-text flag: some notices refer to intentional negative
controls, while others are actual unavailable integration checks. It is not an
exact count of skipped assertions. Always inspect the linked log.

## All 50 package results

| Package | Outcome | Scope / evidence |
|---|---|---|
| `abacus` | PASS | S0 7/7; S3 22/22 with Julia, cypari2 and PARI/GP installed. [Evidence](../reports/final-abacus/abacus.log) |
| `amflow-kit` | BLOCKED_PLATFORM | Process discovery needs matching Python and /proc process IDs. [Evidence](../reports/final-base/results.json) |
| `annihilator` | PASS | Declared battery exited zero. [Evidence](../reports/final-base/annihilator.log) |
| `ansatzer` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/ansatzer.log) |
| `baller` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/baller.log) |
| `blade` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/blade.log) |
| `clinch` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/clinch.log) |
| `coalescer` | PASS | Declared battery exited zero. [Evidence](../reports/final-base/coalescer.log) |
| `cosmoflow` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/cosmoflow.log) |
| `counterweight` | PASS | Separate Julia 1.11.7 / Nemo battery passed. [Evidence](../reports/counterweight-rerun/counterweight.log) |
| `cutbasis` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/cutbasis.log) |
| `dipstick` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/dipstick.log) |
| `dogtag` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/dogtag.log) |
| `eichler` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/eichler.log) |
| `ellipticus` | PASS | Declared battery exited zero. [Evidence](../reports/final-base/ellipticus.log) |
| `emitall` | PASS | Declared battery exited zero. [Evidence](../reports/final-base/emitall.log) |
| `eras` | PASS | Declared battery exited zero. [Evidence](../reports/final-base/eras.log) |
| `famhar` | PASS | Declared battery exited zero. [Evidence](../reports/final-base/famhar.log) |
| `ffcapital` | BLOCKED_DATA | Requires a real FireFly ff_save reconstruction state. [Evidence](../reports/final-base/ffcapital.log) |
| `formglue` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/formglue.log) |
| `frobenius-boundary` | BLOCKED_DATA | PARI arithmetic controls and S0/S1 passed; needs a real Kira reduction table. [Evidence](../reports/final-pari/frobenius-boundary.log) |
| `galois` | BLOCKED_DATA | Requires the unavailable svalign reference bank. [Evidence](../reports/final-base/galois.log) |
| `gatekeeper` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/gatekeeper.log) |
| `geotriage` | PASS | Declared battery exited zero. [Evidence](../reports/final-base/geotriage.log) |
| `gpl-eval` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/gpl-eval.log) |
| `holonomic` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/holonomic.log) |
| `kira-stack` | PASS | Declared battery exited zero. [Evidence](../reports/final-base/kira-stack.log) |
| `landau-alphabet` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/landau-alphabet.log) |
| `lockpick` | PASS | Declared battery exited zero. [Evidence](../reports/final-base/lockpick.log) |
| `longhand` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/longhand.log) |
| `maxcut` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/maxcut.log) |
| `membound` | PASS | Declared battery exited zero. [Evidence](../reports/final-base/membound.log) |
| `mixalot` | PASS | Declared battery exited zero. [Evidence](../reports/final-base/mixalot.log) |
| `nestor` | PASS | Declared battery exited zero. [Evidence](../reports/final-base/nestor.log) |
| `numkin` | PASS | Declared battery exited zero. [Evidence](../reports/final-base/numkin.log) |
| `pmflow` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/pmflow.log) |
| `popcorn` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/popcorn.log) |
| `posq` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/posq.log) |
| `qinvert` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/qinvert.log) |
| `rankscreen` | PASS | Declared battery exited zero. [Evidence](../reports/final-base/rankscreen.log) |
| `ratfit` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/ratfit.log) |
| `seedling` | BLOCKED_PLATFORM | Process management needs matching Python and /proc process IDs. [Evidence](../reports/final-base/results.json) |
| `subtropica` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/subtropica.log) |
| `surd` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/surd.log) |
| `terrier` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/terrier.log) |
| `tropical-sampler` | PASS | Declared battery exited zero. [Evidence](../reports/final-base/tropical-sampler.log) |
| `trust` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/trust.log) |
| `vopclose` | PASS | Declared battery exited zero. [Evidence](../reports/final-base/vopclose.log) |
| `wayfinder` | PASS_WITH_NOTICES | Retained pytest progress contains compact skip markers. [Evidence](../reports/final-base/wayfinder.log) |
| `winnow` | PASS_WITH_NOTICES | Declared battery passed; output includes skip notices. [Evidence](../reports/final-base/winnow.log) |

## Native runtime evidence

PARI/GP 2.19.0 was built from the official archive with its published SHA-256
verified. The cypari2 2.2.4 wheel uses its own PARI 2.17.2 library; both paths were
exercised. Julia 1.11.7 completed the counterweight battery and abacus's Eichler
bridges. [Runtime versions](../reports/delivery/native-versions.json) and
[optional Python artifact hashes](../reports/delivery/pari-python-install.json)
are recorded separately. The source archive does not bundle these installed
runtimes, virtual environments, or their binaries.

The final abacus run passed its S0 7/7 and S3 22/22 checks. Frobenius-boundary's
PARI controls and S0/S1 transport checks passed, then it explicitly refused the
absent per-point Kira reduction table. Those controls do not replace its
remaining real-data acceptance test.

## Remaining coverage

- `ffcapital`, `galois`, and `frobenius-boundary` require real inputs described in
  [DATA_REQUIREMENTS.md](DATA_REQUIREMENTS.md). No invented inputs were used to
  make acceptance rows pass.
- `amflow-kit` and `seedling` need a Linux host whose `/proc` IDs match its Python
  process IDs. This environment does not satisfy that condition.
- Native Kira, Blade, and AMFlow.cpp integration builds and all three house-engine
  suites have not been completely validated. Their published source and build
  instructions are included; engine absence is visible in package logs.
- The separate JaCKandJill fast-suite log records V1–V19 passing but has no
  completed overall verdict. Treat that run as **incomplete**. The preserved
  [log](../reports/jackandjill/validation.log) is not counted among the 50 toolkit
  results. GPU and full-tier research validation are not established.
- Docker was unavailable. The Dockerfile has not been built here. GitHub Actions
  definitions have not run on GitHub, and no repository has been pushed.
- The four-tool dashboard does not provide a graphical interface to the full
  toolkit. An external AI agent and any model account are separate from this
  source distribution.

## Reproduction

```sh
python3 workbench.py setup --simulation --pari
python3 -m unittest discover -s tests -v
(cd apps/axiomlab && python3 -m unittest discover -s tests -v)
python3 scripts/release_check.py
.venv/bin/python workbench.py test --prepare-julia --timeout 900 --require-complete
```

Install native engines first using [ENGINES.md](ENGINES.md), and supply your real
reference inputs. The last command deliberately returns nonzero while any
selected battery is blocked or reports skip notices. Success of the app or
source-distribution CI is not a substitute for that scientific coverage gate.

The combined delivery table can be regenerated without changing raw evidence:

```sh
python3 scripts/summarize_delivery.py reports/final-base/results.json reports/counterweight-rerun/results.json reports/final-pari/results.json reports/final-abacus/results.json
```

Licenses and attribution are preserved and indexed in [THIRD_PARTY.md](../THIRD_PARTY.md).
Automated checks verify notice presence and byte integrity. They do not provide
blanket legal clearance, patent/trademark permission, or a security audit.

## 0.3.0 application extension

The GW extension adds 26 numerical regression tests and three API tests: 87 application tests pass locally, alongside 23 distribution tests. Source integrity still verifies 4,038 upstream files. The upstream battery results above are historical and were not rerun or promoted by this extension. See `reports/gw-validation.json` for the separate 512-trial amplitude calibration record.

Browser automation for 0.3.0 is included but local execution was blocked: this host has no Chromium installation and the browser download returned invalid archive bytes. `apps/axiomlab/docs/browser-results.json` and dashboard screenshots are records from the previous application version, not fresh 0.3.0 visual verification. API execution, JSON examples and JavaScript syntax were checked locally.

## 0.4.0 validation

107 application tests and 23 distribution tests pass locally. The robustness campaign completes 1,536 conditional inferences, including a deliberate noise-misspecification control. The preceding 0.3.0 GitHub run completed all four jobs successfully, resolving its previously pending browser check. Current-commit CI provides the browser verdict for the 0.4.0 strict-CSP and sensitivity changes. See ROBUSTNESS.md and reports/gw-robustness.json.

## 0.5.0 observational import

Local validation passed 133 application tests including 12 optional HDF5 tests, 23 distribution tests, and exact reproduction of the frozen 512-sample GW150914 H1 window from the source file. The dependency-free suite skips the 12 importer tests explicitly; a separate CI job installs their hash-pinned dependencies. See [observational validation](OBSERVATIONAL_DATA.md) and [machine-readable evidence](../reports/observational-validation.json). This adds import and quality checks, not an astrophysical detection pipeline.
