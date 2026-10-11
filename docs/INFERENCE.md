# Inference and conditioning — 0.7.0

The standard-library core has 13 tools. This milestone strengthens finite-chain diagnostics and adds two explicit scientific contracts. It does not establish real-detector noise laws, a detection, mass/spin inference, novelty, or universal correctness.

Run either new example through the dashboard, `python -m axiomlab run examples/gw_joint_inference.json`, or the existing bounded experiment-graph API. All execution remains built-in, credential-filtered, deadline-limited and receipt-backed. The example API exposes both requests. Source fingerprints and policy version 4 deliberately prevent silent replay across changed implementations.

## Diagnostics

Four chains are split into first/last halves (an odd middle draw is dropped). Pooled average ranks handle ties. Normal scores use the Blom convention `(rank - 3/8)/(S + 1/4)`. The reported rank R-hat is the larger of rank-split and median-folded rank-split R-hat. Ordinary split R-hat remains a clearly named comparison field. All-constant or zero-within-chain inputs fail rather than acquire a success label.

Bulk ESS uses rank-normalized split chains. Tail ESS is the smaller ESS of pooled 5% and 95% quantile indicators. Autocovariances use a zero-padded FFT; Geyer's initial positive/monotone paired sequence and positive terminal even lag estimate integrated autocorrelation time. The estimator permits antithetic ESS above nominal draws. Rank R-hat must be below 1.01 and both ESS values at least 400; moment, acceptance and batch-MCSE controls also remain. These thresholds are diagnostics, not proofs of convergence.

This original implementation is checked against pinned ArviZ 0.22.0 on normal, correlated, antithetic, tied, unequal-scale, drifting and Cauchy chains, with even/odd lengths. ArviZ is a separate reference environment, not an application dependency. Version 0.22.0 is selected for reproducible APIs; no latest-version claim is made.

References: [Vehtari et al., rank-normalization](https://arxiv.org/abs/1903.08008), [ArviZ R-hat](https://python.arviz.org/en/v0.22.0/api/generated/arviz.rhat.html), [ArviZ ESS](https://python.arviz.org/en/v0.22.0/api/generated/arviz.ess.html). The explicit Blom denominator above follows the pinned reference convention.

## Joint amplitude and unknown noise variance

`gw_joint_inference` assumes original untapered time-domain samples `d_i = a h_i + epsilon_i`, independent Gaussian errors with common unknown variance `v`. The prior is `v ~ InvGamma(alpha, beta)` and `a | v ~ Normal(mu, v/kappa)`. All prior fields are required; alpha must exceed two and kappa/beta be positive. Prior-source ancestry must be disjoint from declared data ancestry. This validates declarations, not external authenticity.

For `K = kappa + sum(h_i²)`, the posterior center is `M = (kappa mu + sum(h_i d_i))/K`; shape is `A = alpha + n/2`; scale is evaluated stably as `B = beta + (sum((d_i-M h_i)²) + kappa(M-mu)²)/2`. The marginal amplitude is Student-t with `2A` degrees of freedom and scale `sqrt(B/(A K))`; the marginal variance is inverse-gamma `(A,B)`.

Four Gibbs chains alternate the amplitude conditional and the variance conditional with shape `alpha+(n+1)/2`. Independently seeded direct joint posterior draws provide an additional mean control. Analytic means/variances, empirical interval endpoints and predictive moments are reported; Gibbs quantiles have finite Monte Carlo error. A predictive interval refers only to the declared `probe_template` value. The sampler does not consume hidden truth or adapt its checks to injected answers.

The campaign compares analytic moments and interval endpoints with SciPy, uses NumPy for a separate posterior-scale calculation, and runs 256 prior-predictive trials against exact reference intervals. Exact reference-interval coverage and finite Gibbs-interval comparisons are separate checks. A passing finite campaign does not imply every possible seed passes or that this noise model fits observations.

Distribution conventions: [Murphy, Gaussian conjugate analysis](https://www.cs.ubc.ca/~murphyk/Papers/bayesGauss.pdf). The regression posterior follows independently from completing the square in the declared likelihood/prior.

## Conditioning

`gw_conditioning` takes 32–512 original samples, a symmetric Tukey taper and a declared known original white-noise variance. The FFT is padded to at least `2n-1` and every signed linear lag is checked against an independently accumulated direct sum. Correlation is unnormalized and has no detection interpretation.

At zero lag, the projection estimate is `sum(w_i² h_i d_i)/sum(w_i² h_i²)`. Its variance is `v sum(w_i⁴ h_i²)/(sum(w_i² h_i²))²`. The result also reports what ignoring the changed covariance would produce, retained template norm and window bandwidth. Tapered output has heteroscedastic noise and must not be treated as iid input to the joint model. No automatic binding between those incompatible noise contracts is supplied.

Reference checks cover rectangular through Hann endpoints, small alpha, odd/even sizes and all correlation lags. A separate edge impulse test detects circular wrap; seeded projection-noise simulations check the covariance formula.

References: [SciPy Tukey window](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.windows.tukey.html), [SciPy correlation convention](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.correlate.html).

## Reproduce independent validation

Use a fresh Python 3.12 Linux environment for the wheel-hash-pinned reference lock, then run:

```sh
python -m pip install --only-binary=:all: --require-hashes -r requirements-inference-ci.lock
python scripts/validate_inference.py
```

The reference lock contains platform-specific Linux wheels; the application remains dependency-free on Python 3.11+ including Windows. CI tests the core on Linux and Windows, runs the independent campaign separately and gates the checked release on both. `reports/inference-validation.json` records versions, tolerances, cases, coverage and the application source fingerprint. Existing campaigns are regenerated for the same implementation.

The 0.7 snapshot left spin/higher-order references, realistic correlated/observational inference, distributed orchestration and independent scientific/security/legal review open. Later bounded work is tracked in the [current roadmap](ROADMAP.md); native scientific engines and unavailable data banks remain open. Worker resource bounds do not constitute a sandbox for arbitrary hostile code.

## 0.8 extension

The white-noise limitation above describes the 0.7 baseline. Version 0.8 additionally supports a separately declared known stationary AR(1) covariance and an exact coverage-evidence gate. See [current contract and explicit limits](CORRELATED_CONFIDENCE.md). Tapered and arbitrary covariance remain unsupported.
