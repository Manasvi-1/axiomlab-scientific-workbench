# Validated experiment platform — 0.6.0 baseline

This release implements another bounded milestone of the complete-build roadmap. The core remains standard-library-only and now has eleven dashboard/API tools. Optional LALSimulation runs are a separate validation adapter, not dynamically loaded worker code.

## Specialist comparison

Install `requirements.lock`, then install `requirements-reference.lock` with `--only-binary=:all: --no-deps --require-hashes` in a separate CPython 3.12 Linux x86_64 environment. Run `python scripts/validate_reference.py`. The optional lock pins the exact LALSuite 7.26.16 wheel. Its dependencies and license remain those of the external distribution; this repository does not bundle or relicense LALSuite.

Thirty mass/grid/distance combinations compare the original Newtonian frequency-domain waveform with LALSimulation TaylorF2 at common phase/amplitude order zero. Gravitational masses are preserved using nominal solar GM divided by LAL's G constant. Negative complex conjugation maps the explicitly different Fourier conventions. No phase, time or amplitude alignment is fitted. Per-bin complex error must be at most 1e-8; amplitude and opposite-phase perturbations must fail. The observed worst error is approximately 1.19e-11. Separate 3.5PN discrepancy metrics expose model differences; common-order agreement does not prove the Newtonian model is physically accurate.

Primary implementation: [LALSimulation TaylorF2 source](https://lscsoft.docs.ligo.org/lalsuite/7.26/lalsimulation/_l_a_l_sim_inspiral_taylor_f2_8c_source.html). Spin, merger/ringdown, PyCBC and multidimensional inference remain outside this adapter.

## Uncertainty and sampling

`python scripts/validate_uncertainty.py` runs 512 seeded prior-predictive trials in each of six scenarios: calibrated Gaussian noise, frequency-dependent PSD drift with a wrong/correct PSD, unit-variance heavy-tailed noise, transient template-aligned glitches, and waveform amplitude mismatch. Reports include Wilson intervals, bias, RMSE and posterior widths. Checks expose undercoverage in the declared PSD/glitch/template mismatch controls. Heavy tails do not necessarily reduce coverage in this finite campaign. These results are synthetic, not observational detection statistics.

`gw_sampler` evaluates a fixed-template, single signed-amplitude Gaussian likelihood and proper Normal prior with four random-walk Metropolis chains. It compares moments against the analytic posterior and independent direct Normal draws. Seeds, draw counts, acceptance fractions, ordinary split R-hat, batch-mean MCSE and a draw digest are recorded. Twelve seed/prior cases pass; a deliberately stuck proposal fails. This sampler does not explore mass, spin, time, distance, waveform or PSD parameters.

Its ordinary split R-hat gate of 1.05 and batch-mean MCSE are explicit finite-draw laboratory diagnostics. They are **not** rank-normalized folded R-hat, bulk/tail ESS, or a general convergence guarantee. For broader sampling, [Stan's current diagnostics](https://mc-stan.org/docs/reference-manual/analysis.html) provide stronger methods; Bilby/Stan integration requires a separate scientifically reviewed contract.

## Experiment graphs and recovery

From `apps/axiomlab`:

```sh
python -m axiomlab capabilities
python -m axiomlab experiment examples/experiments/waveform-recovery.json --out checkpoint.json
python -m axiomlab experiment examples/experiments/waveform-recovery.json --out checkpoint.json --resume
python -m axiomlab replay-experiment checkpoint.json
```

A manifest declares stage IDs, built-in requests, dependencies, optional bindings from prior result paths, and expected `VERIFIED` or deliberate `REJECTED` controls. The example feeds a generated waveform into a matched filter. Unknown operations, duplicate IDs, cycles, undeclared binding dependencies and code-selecting bindings are rejected. Failed dependencies block downstream stages. Each stage has a deadline, with at most 16 stages, an 8 MiB/262,144-node/48-level receipt limit, and a 120-second total budget including cached-stage replay.

The runner seals inputs, source/policy fingerprints and a chain of stage receipts. It saves JSON checkpoints by atomic replacement after every completed stage. Resume requires the same manifest, code and policy; every accepted cached stage is semantically replayed before its result can authorize further work. A hash-recomputed fabricated result fails reproduction. Restart during a stage reruns that stage. Built-ins have no external execution side effects; arbitrary plugins and shell steps are unsupported. Checkpoints are CLI files, separate from dashboard SQLite history. Hashes establish local consistency, not signatures, authentic authorship or trusted timestamps. Source/policy changes deliberately invalidate old cached results.

## Worker containment and release inventory

Worker processes inherit only a system-setting allowlist, excluding parent service credentials. POSIX workers apply CPU, address-space, file-size and core-dump limits; every platform has a subprocess deadline. Resource limits are reported, including unavailable controls. This containment is for reviewed built-ins. It does not isolate malicious code from filesystem or network access; Windows does not claim POSIX limits.

`python scripts/build_sbom.py` generates a deterministic CycloneDX 1.5 inventory of six pinned source snapshots and the Python lock declarations. It is a review aid, not a complete native-engine dependency graph, vulnerability verdict or license clearance. External scientific, security and license review remains a release gate for stronger deployment claims.

## Evidence and remaining gates

The application suite discovers 174 tests; 162 run without optional HDF5 dependencies and the 12 importer tests are exercised separately in CI. Distribution tests remain 29. Advanced CI runs the specialist, uncertainty, sampler, graph and inventory scripts. Reports retain their exact application source fingerprint. Prior reports remain historical records.

This milestone delivers bounded implementations for roadmap phases 13–17 and a phase-18 inventory. It does not close the three unavailable toolkit data banks, establish native AMFlow/Kira/Blade solver validation, supply independent external review, validate a general multidimensional sampler, or establish the unrestricted stable scientific release. Those prerequisites remain explicit in `docs/CI_VALIDATION.md` and the roadmap.

## 0.7 diagnostics update

The 0.6 ordinary-R-hat gate described above is historical. Version 0.7 uses rank-normalized folded split R-hat below 1.01 and bulk/tail ESS of at least 400, retaining the ordinary statistic for comparison. See [inference contracts](INFERENCE.md).

## 0.13 specialist comparison expansion

The optional pinned LALSimulation campaign runs 40 aligned-spin TaylorF2 cases across five mass pairs and eight representative component-spin pairs, including aligned, anti-aligned, mixed-sign and single-spin configurations. The phase is fixed at 3.5PN and amplitude at leading order. Each spectrum is compared with AxiomLab's Newtonian nonspinning waveform and recorded as a **model discrepancy**, never as a passed spin implementation. Each case also records the spin-on versus zero-spin reference difference.

The application reference module implements a PSD-weighted phase-maximized overlap for identical, preselected frequency bins. Its unit tests check phase invariance, PSD weighting, numerical bounds and invalid inputs. The campaign uses a declared flat PSD for this algorithmic comparison; it performs no time maximization and makes no detector-noise or detection claim. The report records both the application source fingerprint and SHA-256 of the campaign script. Independent matched-filter normalization against PyCBC, higher-mode comparisons, detector-informed PSD weighting and external scientific review remain open. The campaign runs in the hash-pinned `advanced-validation` CI job, whose artifact is the authoritative report; a local run without the optional wheel exits with a concise dependency diagnostic.
