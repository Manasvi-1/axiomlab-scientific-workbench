# Gravitational-wave experiments

AxiomLab 0.3.0 adds four bounded numerical tools alongside the four exact tools. The implementations are original standard-library Python code. They are small reference experiments for studying conventions and validation, not production gravitational-wave searches.

## Run an experiment

```sh
cd apps/axiomlab
python -m axiomlab run examples/gw_inspiral.json --out timing-receipt.json
python -m axiomlab run examples/gw_waveform.json
python -m axiomlab run examples/gw_matched_filter.json --out filter-receipt.json
python -m axiomlab replay filter-receipt.json
python -m axiomlab run examples/gw_amplitude.json
```

Alternatively, run `python workbench.py app` from the repository root and choose a GW example. The dashboard displays the inputs, contract, numerical comparisons, limitations, and downloadable receipt. It also links to the selected research papers.

| Tool | Calculation | Check routes | Scope |
|---|---|---|---|
| `gw_inspiral` | Chirp mass and time between frequency cutoffs | Analytic expression, log-frequency Simpson integration, 60-digit Decimal mass calculation | Newtonian circular nonspinning model; mass-range corners are floating-point estimates |
| `gw_waveform` | Restricted stationary-phase frequency-domain inspiral synthesized into strain | Radix-2 FFT, compensated direct DFT, amplitude scaling | Synthetic periodic segment, hard cutoffs, optimal response; no merger or ringdown |
| `gw_matched_filter` | PSD-weighted phase-maximized score over circular sample lags | FFT and direct full-lag sums; planted shift and normalization | One template, known PSD; optional Gaussian simulation calibration |
| `gw_amplitude` | Signed amplitude posterior and Bayes factor relative to zero amplitude | Completion of square, direct DFT likelihood, numerical evidence integration | Fixed waveform, phase, time and proper normal prior; one inferred parameter |

## Equations and conventions

Masses use nominal solar gravitational mass units: `GM_sun = 1.3271244e20 m^3 s^-2` and exact `c = 299792458 m s^-1`. They do not represent a measured solar-mass uncertainty. Frequencies are Hz, distances Mpc and durations seconds.

The chirp mass is `Mc = (m1*m2)^(3/5)/(m1+m2)^(1/5)`. With `Mc_time = GMc/c^3`, the leading-order time is

`t(flo)-t(fhi) = 5/(256*pi^(8/3)*Mc_time^(5/3)) * (flo^(-8/3)-fhi^(-8/3))`.

The timing reference independently integrates inverse frequency evolution. `log1p` and `expm1` avoid cancellation for nearby cutoffs. The nonspinning ISCO frequency provides an input cutoff, not a guarantee of Newtonian accuracy near merger.

For a real time series of length N and sample interval dt, `h_tilde = dt*DFT(h)`, `df = 1/(N*dt)`. DC and Nyquist are excluded. All active interior bins are checked, rather than a fitted subset.

`(a|b) = 4*df*Re(sum(a_tilde*conj(b_tilde)/PSD))`.

The complex matched filter is `z(lag) = 4*df/sqrt((h|h))*sum(d_tilde*conj(h_tilde)/PSD * exp(2*pi*i*k*lag/N))`. Its magnitude maximizes over phase. Lags are circular; it does not implement padding, tapering, data-quality vetoes, a template bank or a multi-detector search.

For amplitude A, `log L(A)/L(0) = A*(d|h)-A^2*(h|h)/2`, with prior `Normal(mu,sigma_prior)`. Completing the square gives the posterior and a proper-prior evidence ratio. Numerical integration checks that ratio over nine posterior standard deviations. The truncation and comparison are not certified enclosure bounds.

## Numerical policy and uncertainty

Binary64 numerical comparisons use relative tolerance `1e-9`; timing refinement uses `1e-10`. The same comparisons reject a 1% perturbation. Independent calculation routes share arithmetic and physical definitions, so agreement cannot prove the physical model is correct. Exact tools retain zero-tolerance rational checks.

Mass intervals are declared ranges, not credible intervals. Amplitude credible intervals assume the supplied Gaussian noise model, PSD, template and prior. PSD, waveform, calibration, spin, eccentricity and cosmological uncertainties are not marginalized. A declared PSD source may not descend from the analysis data in the supplied lineage graph; this graph check does not authenticate external history.

The matched-filter background compares the observed maximum with seeded Gaussian null maxima across the same lags. It returns `(exceedances+1)/(trials+1)` and a Wilson interval for the uncorrected simulated tail fraction. With 128 trials, the smallest reported p-value is 1/129. This is not a real-detector false-alarm rate or astrophysical probability. No detection claim is emitted.

Inputs are limited to 32–512 power-of-two samples and positive finite PSD values. The existing 64 KiB request cap and worker deadline also apply. Larger or observational analyses belong in established specialist software until independently validated adapters are available.

## Evidence and reproduction

```sh
python scripts/validate_gw.py
cd apps/axiomlab
python -m unittest discover -s tests -v
```

The seeded prior-predictive campaign checks 512 amplitude injections against the supplied Gaussian model, computes posterior ranks and interval coverage, and records source hashes. Its stored result is [gw-validation.json](../reports/gw-validation.json): 461/512 truths contained in nominal 90% intervals (90.04%; Wilson 95% interval 87.14%–92.34%). The rank KS statistic is 0.0691, below the preregistered asymptotic 99% threshold 0.0720. These are finite simulation diagnostics of this one-parameter model, not universal calibration guarantees.

The regression suite checks transform identities, mass symmetry, distance and PSD scaling, shift recovery, noise normalization, candidate rejection, invalid inputs, PSD lineage and receipt replay. Deliberately wrong timing, SNR and evidence must produce `REJECTED`.

## Research and next steps

See [RESEARCH.md](RESEARCH.md) for dated papers, reading depth, relevance and implementation boundaries. The next milestones are in [ROADMAP.md](ROADMAP.md); each has an acceptance test before broader claims or new integrations.

Foundational definitions: [LIGO–Virgo noise and signal extraction guide, arXiv:1908.11170](https://arxiv.org/abs/1908.11170); [Allen et al., FINDCHIRP, gr-qc/0509116](https://arxiv.org/abs/gr-qc/0509116); [IAU 2015 nominal conversion constants, arXiv:1510.07674](https://arxiv.org/abs/1510.07674). These are method references, not endorsements of AxiomLab.

## 0.4.0 extension

A fifth tool, `gw_sensitivity`, compares amplitude inference under user-declared uniform PSD scales. See [ROBUSTNESS.md](ROBUSTNESS.md) for its exact scope and an independent time-domain noise campaign that exposes miscalibration. Requests stay limited to 64 KiB; exported receipt replay accepts envelopes up to 1 MiB.
