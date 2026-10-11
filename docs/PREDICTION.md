# One-step prediction and analytic intervals — 0.9.0

`gw_joint_inference` now accepts `prediction_mode`. Its default,
`independent_probe`, retains the previous independent new-noise prediction.
`ar1_next_sample` requires `stationary_gaussian_ar1_unknown_variance` and
forecasts one next sample in that same declared stationary process.
`probe_template` specifies the template at the next sample. Correlation remains
known and declared; the implementation does not estimate it from the data.

For data `d = a h + e`, stationary marginal noise variance `v` and correlation
`rho`, the next sample conditional on amplitude and variance is Gaussian with
mean `rho*d_last + a*(probe_template - rho*h_last)` and variance
`v*(1-rho*rho)`. Integrating the proper Normal-Inverse-Gamma posterior produces
a Student-t distribution. With posterior parameters `m, k, alpha, beta`, its
location is `rho*d_last + m*x`, degrees of freedom `2*alpha`, and squared scale
`beta/alpha * (1-rho*rho + x*x/k)`, where `x = probe_template-rho*h_last`.
The independent probe instead uses offset zero, `x=probe_template` and noise
factor one.

`analytic_credible_interval` adds numerically evaluated equal-tail Student-t
intervals to amplitude and prediction summaries. `credible_interval` preserves
the previous empirical finite-draw interval for compatibility. Noise-variance
intervals remain empirical. The dashboard displays both interval types and the
prediction scope. No measurement truth is accepted in the request.

The standard-library evaluator integrates the symmetric Student-t density with
adaptive Simpson quadrature (tolerance 1e-12, depth 18, evaluation budget 4096),
then uses 44 bounded bisection steps. Its domain covers the model's allowed
36..2000512 degrees of freedom and probabilities 0.005..0.995. A gamma-ratio
asymptotic expansion above 128 degrees of freedom avoids cancellation in large
log-gamma differences. These are binary64 numerical estimates, not rigorous
interval-arithmetic enclosures. Density and gamma expansion references:
[official SciPy Student-t documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.t.html)
and [NIST DLMF 5.11](https://dlmf.nist.gov/5.11).

## Evidence

Run `python scripts/validate_prediction.py` in the separately pinned inference
reference environment. The checked report is
[reports/prediction-validation.json](../reports/prediction-validation.json).
Its fixed design was declared before inspecting the campaign results.

- 77 SciPy quantile/CDF comparisons span domain endpoints and the expansion
  transition; 28 additional CDF cases cover x=-8..8.
- Five full-covariance NumPy references independently solve for conditioning
  weights and conditional innovation variance.
- Ten seeded Gibbs predictive interval comparisons cover correlations
  -0.95, -0.8, 0, 0.8, 0.95. Analytic intervals agree with SciPy within 1e-9
  standardized units; empirical tails are checked separately within 0.25 sigma.
- Three independent prior-predictive groups each contain 4096 fixed trials,
  with seed 93721, a proper declared NIG prior, constant 64-sample observed
  template, next template 0.7 and 99% nominal predictive intervals. The 99%
  simultaneous one-sided Clopper-Pearson/Bonferroni lower bounds are 98.322%,
  98.293% and 98.586%. The minimum exceeds the declared 98% gate.
- SciPy and the core evaluator classify all 12288 future samples identically.
  A negative control that omits the last residual covers 3709/4096 (90.552%)
  and fails the coverage gate.

Application execution policy is version 6; inference policy and capability
contract are version 3. The application suite has 200 tests with zero skips.
Seventeen `python -S` examples exercise all fourteen tools; nineteen browser
presets check the new interval display alongside replay, export and CSP.
CI requires the new campaign before a main-branch archive can be produced.

This validates a fixed synthetic prior-predictive population, not real detector
noise, arbitrary colored covariance, estimated correlation, multi-step paths,
full astrophysical parameter inference or universal scientific correctness.
External review and the broader roadmap gates remain recorded in
[ROADMAP.md](ROADMAP.md).

## Portable rejection responses

A Windows CI regression exposed immediate close of rejected POST requests while
body bytes could still arrive. Every connection now half-closes the response
before draining at most 1 MiB for at most 50 ms, then closes. Authentication
remains required before parsing or executing a body. Tests cover non-ASCII and
invalid tokens with large rejected bodies and explicitly exercise the drain
byte budget. This replaces the former overload-only drain path.
