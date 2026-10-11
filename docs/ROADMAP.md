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

## Complete-build roadmap status at 0.13.0

| Phase | Delivered | Remaining gate |
|---|---|---|
| 12 validation closure | Process batteries validated; explicit skip/data records | Three unavailable data banks and native scientific engine builds |
| 13 specialist comparison | 30 pinned LALSimulation Newtonian waveform comparisons; 40 aligned-spin TaylorF2 discrepancy cases across five mass pairs and eight component-spin pairs through 3.5PN; tested PSD-weighted phase-maximized overlap | Independent PyCBC/LAL filtering normalization, higher-mode comparisons and independent review |
| 14 uncertainty | Six noise, PSD, glitch and waveform mismatch scenarios | Tukey/padding and covariance-aware projection delivered for white, declared AR(1), and bounded stationary Toeplitz covariance; exact synthetic coverage bounds delivered; observational and nonstationary covariance validation remain |
| 15 inference | One-amplitude Metropolis and amplitude/noise Gibbs models; rank R-hat, bulk/tail ESS; ArviZ/SciPy references; analytic Student-t intervals and one-step AR(1) predictive calibration | Astrophysical waveform-parameter/Bilby integration and broader calibration |
| 16 orchestration | Bounded DAGs, result bindings, atomic checkpoint recovery and replay | Distributed orchestration and external side-effect contracts |
| 17 extensions/isolation | Versioned built-in registry; credential filtering and POSIX resource bounds | Reviewed third-party plugins and true untrusted-code sandboxing |
| 18 review | CycloneDX source/lock inventory; reproducible CI evidence | Independent scientific/security/legal reviewers and complete native dependency inventory |
| 19 stable release | Checked milestone archives | Stable scientific claims require the above gates |
| 20 sustained expansion | Documented contribution and contract process | Ongoing research, not a finite completion claim |

See [0.6 contracts and evidence](EXPERIMENT_PLATFORM.md). Phases describe delivered scope and remaining gates separately; a milestone release does not mark the entire scientific roadmap complete.

See [0.7 inference evidence](INFERENCE.md) for the new bounded models and reference campaign.

See [0.8 conditional coverage evidence](CORRELATED_CONFIDENCE.md). Fixed synthetic lower bounds above 98% do not establish universal scientific correctness or resolve external review/data gates.

See [0.9 prediction evidence](PREDICTION.md). Conditional one-step prediction and numerical analytic intervals pass fixed synthetic gates; broader observational and multi-parameter inference remain open.

See [0.10 correlated conditioning evidence](CORRELATED_CONDITIONING.md). Taper effects and correlation misspecification are checked against full covariance matrices and fixed Gaussian simulations.
