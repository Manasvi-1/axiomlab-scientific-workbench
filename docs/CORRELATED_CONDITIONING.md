# Stationary covariance taper variance — 0.11.0

`gw_conditioning` accepts `stationary_gaussian_ar1_known_variance`, a declared
`noise_correlation` in [-0.95, 0.95], and an independent `correlation_source`.
`parents` can declare ancestry. Reusing the data source or a shared ancestor
is refused. White-noise requests preserve the existing default behavior and
reject correlation fields. No correlation is estimated from the input data.

For the original stationary samples, covariance is
`C[i,j] = noise_variance * rho**abs(i-j)`. A Tukey window `w` multiplies both
inputs, giving zero-lag amplitude projection
`sum(w[i]**2 * h[i] * d[i]) / sum(w[i]**2 * h[i]**2)`.
Let `b[i] = w[i]**2 * h[i]` and `D = sum(w[i]**2 * h[i]**2)`.
The correct projection variance is `b' C b / D**2`.

The implementation evaluates the covariance quadratic using the stationary
innovation representation. Starting at the last sample, set
`t[i] = b[i] + rho*t[i+1]`, with the terminal tail zero. Then
`b' R b = t[0]**2 + (1-rho**2)*sum(t[i]**2 for i>=1)`.
This positive sum avoids subtracting large alternating covariance terms.
An independent compensated pairwise covariance sum checks every request.
The original Gaussian AR(1) covariance formula is documented in
[Berkeley's AR model notes](https://stat153.berkeley.edu/spring-2026/ar-models-notes/).

The output adds `projection_variance_if_correlations_ignored` alongside the
existing covariance-aware variance and the former naive `noise_variance/D`
comparison. The dashboard displays all three and their ratios. These ratios
compare assumptions; they are not probabilities or detection statistics.
Linear correlation still uses a Tukey window and zero-padding, checks all
lags against direct sums, and makes no circular observational search claim.

## Validation

Run `python scripts/validate_conditioning.py` in the pinned inference reference
environment. [The checked report](../reports/conditioning-validation.json)
contains 60 AR(1) and nine general stationary covariance NumPy full-matrix
cases. The general covariance cases use lengths 32, 63 and 128; the AR(1)
cases use lengths 32, 63, 128 and 512;
correlations -0.95, -0.8, 0, 0.8, 0.95; and Tukey alpha 0, 0.25, 1.

The fixed synthetic campaign uses seed 318271, 4096 trials in each of six
groups, a constant 64-sample template, amplitude 1.5, original marginal variance
0.49, correlation -0.8, 0, 0.8 and taper alpha 0 or 1. Analytic Gaussian
projection intervals have nominal level 99%. The 99% simultaneous one-sided
Clopper-Pearson/Bonferroni procedure gives a minimum coverage lower bound of
98.304%, above the declared 98% gate. The report separately checks empirical
variance within 10% and mean bias within four analytic standard errors.
Ignoring correlation at rho=0.8 covers 2589/4096 and 2603/4096, approximately
63%; both negative controls fail the coverage gate.

The v0.11 application suite discovers 208 tests; the pinned CI environment runs
the optional HDF5 adapter tests without skips. Nineteen `python -S` requests
exercise all fourteen tools. Twenty-one browser presets include the
covariance comparison table. Execution policy is version 7 and capability
contract is version 5. CI requires this campaign before release packaging.
These reports preserve the v0.11 Python-source fingerprint; the current CI run
regenerates validation artifacts against the tested commit. Browser validation
evidence is retained as a CI artifact.

## General stationary covariance

Version 0.11.0 adds `stationary_gaussian_known_covariance` for requests with at
most 128 samples. `noise_covariance_lags[k]` is the declared covariance at lag
`k` divided by the original marginal variance; lag zero must equal one and the
array length must equal the sample count. The implied Toeplitz covariance must
be strictly positive definite under a bounded Cholesky factorization. The
projection variance then uses the declared lag values directly. The model
requires a separate `correlation_source` with ancestry checked against the data
source. The AR(1) and white-noise contracts reject fields from the other models.

The checked report adds nine NumPy full-matrix comparisons for three
non-AR(1) covariance mixtures at lengths 32, 63 and 128. Maximum relative
variance error is below 6e-16. Three additional fixed synthetic calibration
groups use a NumPy Cholesky factor and 4096 independent draws per group; all
99% simultaneous one-sided lower bounds exceed 98.4%. Ignoring covariance gives
coverage between 79% and 93% for these groups and fails the same bound. These
are fixed-design checks under declared stationary Gaussian populations, not
observational performance claims.

This is not generalized least squares, nonstationary covariance support, PSD
whitening, real detector calibration, estimated covariance, lag-search
false-alarm calibration or universal scientific correctness. The observational,
native-engine, multi-parameter and independent-review gates remain in
[ROADMAP.md](ROADMAP.md).
