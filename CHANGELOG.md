# Changelog

## Unreleased — worker report validation

- Validate JSON returned by calculation workers before recording it; reject malformed payloads, duplicate keys, non-object envelopes, missing status fields and oversized stdout.
- Add regression tests for malformed reports, duplicate keys, byte bounds, output overflow, timeouts and environment isolation.

## Unreleased — discrete PSD match reference

- Add a bounded direct time-and-phase-maximized PSD overlap reference over an explicit integer circular-shift grid.
- Report the no-time-shift overlap alongside the maximized result and reject oversized or misaligned grids.
- Add planted-shift and invalid-grid regressions; the external PyCBC adapter and parity campaign remain separate follow-up work.

## 0.13.0 — 2026-10-11

- Expand aligned-spin TaylorF2 discrepancy coverage from 8 to 40 cases across five mass pairs and eight representative component-spin pairs.
- Keep the comparison bounded to the pinned LALSimulation model and report discrepancies without claiming production spin support.
- Version the specialist validation report schema, bind the campaign script with SHA-256, and expose spin-case count in the CLI summary.

## 0.12.0 — 2026-10-11

- Expand the optional specialist LALSimulation comparison with eight aligned-spin TaylorF2 discrepancy cases through 3.5PN.
- Add reusable PSD-weighted, phase-maximized overlap calculations and contract tests.
- Report spin effects as model discrepancies; keep the production waveform explicitly nonspinning.
- Turn missing optional reference dependencies into an actionable diagnostic instead of a traceback.
- Bump application metadata and release archive naming to 0.12.0.

## 0.6.0 — 2026-10-11

- Add optional hash-pinned LALSimulation waveform comparison across 30 declared cases and explicit perturbation controls.
- Add six-scenario prior-predictive uncertainty evidence and a four-chain amplitude sampler with analytic/direct-draw validation.
- Add bounded experiment graphs, result bindings, atomic checkpoints, recovery with cached-stage semantic replay, and a capability registry.
- Preserve overload HTTP responses on Windows with a bounded half-close/drain path.
- Filter worker environments and apply POSIX resource limits in child workers only.
- Add CycloneDX source/lock inventory and advanced-validation CI; release packaging waits for all validation jobs.
- Discover 174 application tests (12 optional HDF5) and preserve all 29 distribution tests.

## Unreleased — audit consistency checks

- Validate embedded request, policy and report digests in each hash-linked event.
- Reject invalid run state transitions, duplicate creation events and gaps in event sequence numbers.
- Add adversarial tests where event hashes are reconstructed to match manipulated payloads.

## Unreleased — integrated observational and audit hardening

- Add externally retained event-chain checkpoints with guarded SQLite snapshot creation and verification.
- Reject missing audit databases, overwritten checkpoints, rewritten histories, truncations, and malformed anchor JSON.
- Merge the audit CLI with the v0.5 observational-data import CLI without dropping either capability.

## 0.5.0 — 2026-10-11

- Add bounded local GWOSC HDF5 import, hash checks, precise GPS timing and conservative quality/injection policy.
- Include a CC BY-attributed public GW150914 H1 window, replay and original-file reproduction evidence.
- Add raw strain visualization, request-file loading and collapsible nested checks.
- Add 26 regression tests, bringing the application suite to 133 (12 require the optional importer dependency), plus a dedicated CI job.
- Preserve the source-authenticity boundary and keep observational inspection separate from detection claims.

## 0.4.0 — 2026-10-10

- Add PSD sensitivity scenarios, interval visualization and a 1,536-inference robustness campaign.
- Bound HTTP connection threads and share calculation admission with synchronous replay.
- Support 1 MiB receipt envelopes; retain 64 KiB calculation inputs.
- Reject ambiguous HTTP framing, cross-site requests, invalid tool identifiers, JSON exponent overflow and excessive nesting.
- Extract dashboard assets and enforce a strict Content Security Policy without inline scripts or styles.
- Add 20 regression tests, package asset validation, and expanded browser/robustness CI.


## 0.3.0 — 2026-10-10

- Add four bounded gravitational-wave numerical experiments and independent comparison routes.
- Add dashboard examples, research metadata endpoints, replayable fixtures and method contracts.
- Add 26 scientific regression tests and a 512-trial prior-predictive calibration campaign.
- Fix timing quadrature cancellation for nearby cutoffs and direct GW module import.
- Preserve upstream source inventories, licenses and recorded scientific coverage limits.


## Unreleased

- Rewrite the project overview, contribution guide, security notes, and publishing instructions for the GitHub repository.
- Add a dashboard preview and a concise validation table to the README. Scientific source and recorded test results are unchanged.

## 0.2.0 — 2026-10-09

- Include all six BootLoops repositories at pinned published commits, including all 50 toolkit packages from BootLoops 1.0.1.
- Preserve every published source file and original license notice; record per-file SHA-256 integrity hashes.
- Add exact-version, artifact-hash-checked Python setup and optional simulation dependencies.
- Add a unified tool launcher and disposable-copy battery runner with complete logs and explicit blocked, failed, timeout, and skip-notice states.
- Include the original AxiomLab 0.1.0 application separately; it remains a four-tool dashboard.
- Add release checks, contribution/security documents, publishing instructions, and GitHub Actions definitions.
- Record actual delivery validation and its limitations; no claim of full engine parity or universal scientific correctness.

The preserved upstream changelog is `vendor/bootloops/CHANGELOG.md`.
