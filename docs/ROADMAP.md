# AxiomLab development roadmap

Each milestone must leave runnable examples and evidence. Completion means passing its acceptance checks, with limitations documented. This roadmap does not configure continuous autonomous work.

| Milestone | Deliverable | Acceptance gate |
|---|---|---|
| 0.3 reference baseline | Four GW tools, dashboard examples, seeded calibration and receipts | Regression tests, injected shift recovery, amplitude coverage, rejection controls and replay |
| 0.4 robustness and local security | PSD scenario analysis, misspecified-noise controls, bounded replay and strict CSP | 107 application tests; finite simulation coverage checks; injection-blocking browser test |
| 0.5 observational data adapter | Bounded GWOSC strain import with source URL/hash, exact GPS times, quality flags and unit checks | Frozen GW150914 H1 fixture; original-file reproduction; malformed/gapped data refusal; offline core tests |
| Protected audit checkpoints | Separately retained hash-chain heads with stable SQLite snapshots | Append-only extension passes; rewritten and truncated histories fail independent verification |
| Specialist reference comparison | Optional LALSimulation/PyCBC waveform and filtering adapter | Pinned versions; overlap and normalization comparisons across a declared mass/spin grid; discrepancy reports |
| Robust uncertainty | PSD variation, taper/padding tests, glitches and waveform mismatch experiments | Coverage and bias curves under misspecified noise; explicit failures rather than promoted confidence |
| Scalable inference | Optional Bilby/SBI integration and posterior reuse | Cross-sampler checks, prior-predictive calibration and measured end-to-end latency including setup costs |
| Sustainable releases | Contribution fixtures, release evidence, archived configurations and reviewed claims | Reproducible CI artifacts; no unmeasured speedup, novelty or universal error-free claims |

The bundled BootLoops toolkit retains its recorded partial scientific coverage. Application additions do not remove missing research datasets or upstream engine requirements. Ownership and licenses remain with their credited authors.
