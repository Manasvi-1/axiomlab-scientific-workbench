# Correlated noise and measured coverage — 0.8.0

This milestone adds an explicitly declared AR(1) covariance to joint amplitude/variance inference and a separate exact coverage-evidence gate. It does not attach a universal confidence percentage to scientific results. The standard-library application has 14 tools; optional independent references remain separate.

## Known correlation, unknown marginal variance

`gw_joint_inference` additionally accepts `noise_model: stationary_gaussian_ar1_unknown_variance`, a required `noise_correlation` between -0.95 and 0.95, and a required `correlation_source`. Correlation-source and prior-source ancestry must be disjoint from data ancestry. The implementation checks these declarations; it does not authenticate external data or infer rho.

The covariance is `Cov(e_i,e_j) = v rho^|i-j|`, where v is the stationary marginal variance. The first residual is retained. Subsequent residuals are transformed as `(e_i-rho e_(i-1))/sqrt(1-rho²)`. Applying the same invertible transform to data and template yields independent variance-v errors under the declared Gaussian model. The determinant is constant with respect to amplitude and v; the existing proper Normal-Inverse-Gamma posterior uses all n samples. Dropping the initial sample or using innovation variance as v would produce a different contract.

The new example uses 99% empirical posterior intervals. The default white-model example remains at its declared 90% level. Changing an interval's requested probability does not improve model validity. The predictive probe is an independent new noise realization with marginal variance v, not a time-series continuation conditioned on the last observed residual.

Independent NumPy covariance solves check posterior precision, center and scale across 15 size/correlation combinations, including negative correlations and boundaries. Six Gibbs cases compare finite empirical 99% intervals with exact SciPy distribution quantiles. Correlation zero preserves the white posterior. Tapered, nonstationary, arbitrary covariance and astrophysical waveform-parameter inference remain unsupported.

Model reference: [Berkeley Stat 153, stationary AR(1)](https://stat153.berkeley.edu/spring-2026/ar-models-notes/). The whitening and regression posterior are independently derived from this declared covariance.

## Exact coverage evidence

`calibration_bound` accepts 1–8 groups with exact fields `id`, `successes`, `trials`; source/scope declarations; and `trial_assumption: independent_fixed_trials_per_group`. Each group has at most 8192 trials and the sum at most 32768. Fixed trials are essential: opportunistically stopping after a pass, omitting failures or repeatedly searching seeds invalidates the interpretation.

For family confidence C and g groups, each one-sided lower Clopper-Pearson bound uses alpha `(1-C)/g`. For k successes in n trials, it solves `Pr(Binomial(n,p) >= k) = alpha`; k=0 gives zero and k=n gives `alpha^(1/n)`. Log-domain summation and a bounded bisection return the lower numerical bracket. Bonferroni controls all declared lower bounds simultaneously without requiring independence between groups. Independent, identically distributed trials **within** each group are still assumed.

Every lower bound must be strictly above the declared coverage threshold, default 0.98. Inadequate evidence is REJECTED even when its observed success fraction is 100%. The application never substitutes the requested 98%/99% for the calculated bound. A universal scientific-confidence field is explicitly null.

These are confidence bounds on repeated-experiment coverage, not posterior probabilities of parameter values or the probability that all software/scientific claims are correct. Counts, fixed-design provenance and population authenticity remain externally reviewable declarations.

References: [NIST exact binomial limits](https://www.itl.nist.gov/div898/handbook/prc/section2/prc241.htm), [SciPy binomial tests and exact intervals](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.binomtest.html). The original core implementation is checked against SciPy beta quantiles on 21 edge/multiplicity cases and all six campaign groups.

## Fixed campaign and negative controls

The campaign fixes seed 71829, 4096 trials per correlation (-0.8, 0, 0.8), 64 constant-template samples, the proper declared prior and exact 99% reference posterior intervals. Each trial draws truth from that prior and a fresh stationary noise realization. Six amplitude/variance coverage groups use a 99% simultaneous lower-bound procedure; all lower bounds exceed 98%, with the smallest 98.3039%. This conclusion is conditional on that synthetic prior-predictive population.

When rho=0.8 data are incorrectly analysed as white noise, amplitude coverage is 59.5703% despite requesting a 99% posterior interval. The evidence gate rejects it. Ten successes in ten trials also fail the default 98% coverage gate. These controls demonstrate why a requested confidence level cannot establish confidence in a wrong model.

Exact reference-interval coverage is distinct from empirical Gibbs-interval coverage: the latter has six endpoint comparisons, not 12288 full Gibbs coverage trials. No observational noise-model validation follows from either campaign.

Run the dependency-free core examples from `apps/axiomlab`:

```sh
python -m axiomlab run examples/gw_correlated_inference.json
python -m axiomlab run examples/calibration_bound.json
python -m axiomlab run examples/calibration_reject.json
```

For independent validation, use the pinned Python 3.12 Linux reference environment:

```sh
python -m pip install --only-binary=:all: --require-hashes -r requirements-inference-ci.lock
python scripts/validate_correlated.py
```

The dashboard exposes positive and negative evidence presets with observed coverage, conditional lower bounds and the simultaneous confidence procedure separately labelled. Reports preserve fixed design, negative results, versions and source fingerprints. Current campaigns are regenerated for policy version 5 and this implementation.

## Complete test gate and remaining work

The required full application test runner treats a skipped test as a failed gate. Its optional HDF5 test environment is wheel-hash pinned for Linux Python 3.11/3.12 and Windows Python 3.12. A dependency-free application smoke gate separately verifies built-in examples. Optional scientific datasets and native engines are not fabricated or promoted to passes; their existing unresolved records remain visible.

Remaining work includes real-detector covariance estimation/authentication, broader waveform parameters and references, unavailable data banks/native engines, distributed execution and independent scientific/security/legal review. The fixed synthetic coverage result cannot remove these gates.
